#!/usr/bin/env python3
"""How complete was the dataset behind the 2026 preprint? Read-only inventory.

For every sample and depth it checks which pipeline outputs exist:

  assembled        subsample assembly FASTA with at least one A/C/G/T
  pileup           non-empty *_piledup.txt
  indexing MSA     *_gt_ref_msa.fasta (subsamples) / *_pwise_msa.fasta (real full depth)
                   with at least 3 sequences (2 for _pwise); call_bases.py needs it
  tronko prior     non-empty tronko_PP/<prefix>.PP.txt
  corrected prior  non-empty tronko_PP/corrected.<prefix>.PP.txt
  posterior calls  rows for the sample label in all three original concatenated
                   all_calls_pr_scaling{MLE,0.001,0.0}_precise.txt files

Data types: real, and simulated x each error rate (beta0.001, beta0.004, beta0.007).
A "sample" is a real run, or a simulated genome at one error rate. Each step's
completeness is the fraction of the depths considered that have it
(real: --sub-depths; simulated: --sim-depths). Samples with the same set of
fractions are grouped into one row. Real full depth is reported in a separate table.

Outputs (in --out):
  completeness_summary.md / .tsv  the grouped table(s)
  completeness_by_sample.tsv      per sample: fraction and missing depths per step
  completeness_by_unit.tsv        per sample x depth: every check, with the file used
"""

import argparse
import csv
import glob
import os
import re
import sys
from collections import Counter, defaultdict

STEPS = ["assembled", "tronko_prior", "corrected_prior", "pileup", "indexing_msa", "posterior_calls"]
STEP_TITLES = {"assembled": "assembled", "tronko_prior": "tronko prior",
               "corrected_prior": "corrected prior", "pileup": "pileup",
               "indexing_msa": "indexing MSA", "posterior_calls": "posterior calls"}
CONDITIONS = ["MLE", "0.001", "0.0"]
ERRORS = ["beta0.001", "beta0.004", "beta0.007"]


def nonempty(path):
    return os.path.isfile(path) and os.path.getsize(path) > 0


def fasta_has_bases(path):
    if not os.path.isfile(path):
        return False
    with open(path) as f:
        for line in f:
            if not line.startswith(">") and re.search(r"[ACGTacgt]", line):
                return True
    return False


def n_fasta_records(path):
    if not os.path.isfile(path):
        return 0
    with open(path) as f:
        return sum(1 for line in f if line.startswith(">"))


def read_id_list(path):
    ids = []
    with open(path) as f:
        for line in f:
            first = line.strip().split(",")[0].split("\t")[0]
            if first and first not in ("Run", "sample", "Accession ID") and not first.startswith("#"):
                ids.append(first)
    return list(dict.fromkeys(ids))


def concat_label_counts(root):
    """{condition: Counter(label -> rows)} from the original concatenated call files."""
    out = {}
    for c in CONDITIONS:
        p = os.path.join(root, f"all_calls_pr_scaling{c}_precise.txt")
        cnt = Counter()
        if os.path.exists(p):
            print(f"counting labels in {p}", file=sys.stderr)
            with open(p) as f:
                for line in f:
                    cnt[line.split(",", 1)[0]] += 1
        else:
            print(f"WARNING: {p} not found; posterior calls will count as missing", file=sys.stderr)
        out[c] = cnt
    return out


def calls_ok(label, counts):
    rows = {c: counts[c].get(label, 0) for c in CONDITIONS}
    return all(v > 0 for v in rows.values()), rows


def depth_token(d):
    """Regex matching a simulated depth like 0.5 as '0.5x' but not inside '10.5x' or '5x'
    matching '0.5x'."""
    return r"(?<![0-9.])" + re.escape(d) + r"x"


def find_sim_assembly(sample_dir, epi, err, d):
    """Simulated assembly FASTA for (genome, error, depth), matched by name tokens."""
    pat = re.compile(re.escape(epi) + r".*" + re.escape(err) + r"[._].*" + depth_token(d))
    cands = []
    for p in glob.glob(os.path.join(sample_dir, "*.fasta")):
        name = os.path.basename(p)
        if name.endswith(("_msa.fasta", "_gt_ref.fasta", "_pwise.fasta")):
            continue
        if pat.search(name):
            cands.append(p)
    if len(cands) == 1:
        return cands[0], ""
    return (None, "none matched") if not cands else (None, "ambiguous: " + ";".join(
        sorted(os.path.basename(c) for c in cands)))


def unit_record(dtype, sample, depth, sample_dir, prefix, label, assembly, msa, msa_min, counts, note=""):
    ok_calls, rows = calls_ok(label, counts)
    pp = os.path.join(sample_dir, "tronko_PP", prefix + ".PP.txt")
    cpp = os.path.join(sample_dir, "tronko_PP", "corrected." + prefix + ".PP.txt")
    pile = os.path.join(sample_dir, prefix + "_piledup.txt")
    return {
        "data_type": dtype, "sample": sample, "depth": depth, "label": label,
        "assembled": bool(assembly) and fasta_has_bases(assembly),
        "tronko_prior": nonempty(pp), "corrected_prior": nonempty(cpp),
        "pileup": nonempty(pile),
        "indexing_msa": n_fasta_records(msa) >= msa_min,
        "posterior_calls": ok_calls,
        **{f"rows_{c}": rows[c] for c in CONDITIONS},
        "assembly_file": os.path.basename(assembly) if assembly else "",
        "assembly_note": note,
        "sample_dir_exists": os.path.isdir(sample_dir),
    }


def real_units(real_root, samples, sub_depths, counts):
    units = []
    for s in samples:
        d = os.path.join(real_root, f"{s}_files")
        for dep in sub_depths:
            prefix = f"{s}_{dep}"
            units.append(unit_record("real", s, dep, d, prefix, prefix,
                                     os.path.join(d, prefix + ".fasta"),
                                     os.path.join(d, prefix + "_gt_ref_msa.fasta"), 3, counts))
        units.append(unit_record("real full depth", s, "full", d, s, s + "_full",
                                 os.path.join(d, s + ".fasta"),
                                 os.path.join(d, s + "_pwise_msa.fasta"), 2, counts))
    return units


def sim_units(sim_root, genomes, sim_depths, counts):
    units = []
    for g in genomes:
        d = os.path.join(sim_root, f"{g}_files")
        for e in ERRORS:
            for dep in sim_depths:
                prefix = f"{g}_err_{e}.simulated_{dep}x_cov"
                asm, note = find_sim_assembly(d, g, e, dep) if os.path.isdir(d) else (None, "no sample dir")
                units.append(unit_record(f"simulated {e}", f"{g}_err_{e}", f"{dep}x", d, prefix, prefix,
                                         asm, os.path.join(d, prefix + "_gt_ref_msa.fasta"), 3,
                                         counts, note))
    return units


def by_sample(units):
    groups = defaultdict(list)
    for u in units:
        groups[(u["data_type"], u["sample"])].append(u)
    rows = []
    for (dtype, sample), us in groups.items():
        r = {"data_type": dtype, "sample": sample, "n_depths": len(us)}
        for st in STEPS:
            have = [u for u in us if u[st]]
            r[st] = f"{len(have)}/{len(us)}"
            r[f"{st}_missing_depths"] = ",".join(u["depth"] for u in us if not u[st])
        rows.append(r)
    return rows


def frac_key(f):
    n, d = f.split("/")
    return int(n) / int(d)


def grouped(sample_rows):
    out = []
    for dtype in sorted({r["data_type"] for r in sample_rows}, key=lambda t: (t != "real", t)):
        cnt = Counter(tuple(r[st] for st in STEPS) for r in sample_rows if r["data_type"] == dtype)
        for combo, n in sorted(cnt.items(), key=lambda kv: [-frac_key(f) for f in kv[0]] + [-kv[1]]):
            out.append({"data_type": dtype, "n_samples": n, **dict(zip(STEPS, combo))})
    return out


def write_tsv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--real-root", required=True, help="dir with SRR*_files and the real all_calls_* files")
    ap.add_argument("--sim-root", required=True, help="dir with <genome>_files and the simulated all_calls_* files")
    ap.add_argument("--real-samples", help="file listing real run IDs (first column); default: SRR*_files dirs")
    ap.add_argument("--sim-genomes", help="file listing simulated genome IDs (first column); default: *_files dirs")
    ap.add_argument("--sub-depths", default="sub0.8,sub1,sub3,sub5,sub10,sub20")
    ap.add_argument("--sim-depths", default="0.2,0.5,0.8,1,2,3,4,5")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    def dirs(root, pat):
        return sorted(os.path.basename(p)[:-len("_files")] for p in glob.glob(os.path.join(root, pat)))
    real = read_id_list(a.real_samples) if a.real_samples else dirs(a.real_root, "SRR*_files")
    sim = read_id_list(a.sim_genomes) if a.sim_genomes else dirs(a.sim_root, "*_files")
    extra_real = sorted(set(dirs(a.real_root, "SRR*_files")) - set(real))
    extra_sim = sorted(set(dirs(a.sim_root, "*_files")) - set(sim))

    units = (real_units(a.real_root, real, a.sub_depths.split(","), concat_label_counts(a.real_root))
             + sim_units(a.sim_root, sim, a.sim_depths.split(","), concat_label_counts(a.sim_root)))
    write_tsv(os.path.join(a.out, "completeness_by_unit.tsv"), units)
    samples = by_sample(units)
    write_tsv(os.path.join(a.out, "completeness_by_sample.tsv"), samples)
    table = grouped(samples)
    write_tsv(os.path.join(a.out, "completeness_summary.tsv"), table)

    lines = ["# Completeness of the preprint dataset", "",
             f"Real: {len(real)} runs, subsample depths {a.sub_depths}. "
             f"Simulated: {len(sim)} genomes x {len(ERRORS)} error rates, depths {a.sim_depths} (x).",
             "Each cell: depths with the output / depths considered. Rows group samples with the same set.",
             ""]
    for part, title in ((lambda r: r["data_type"] != "real full depth", "Subsampled depths"),
                        (lambda r: r["data_type"] == "real full depth", "Real full depth (one depth per run)")):
        rows = [r for r in table if part(r)]
        lines += [f"## {title}", "",
                  "| data type | samples | " + " | ".join(STEP_TITLES[s] for s in STEPS) + " |",
                  "|---|---|" + "---|" * len(STEPS)]
        lines += [f"| {r['data_type']} | {r['n_samples']} | " + " | ".join(r[s] for s in STEPS) + " |"
                  for r in rows]
        lines.append("")
    asm_names = [u["assembly_file"] for u in units if u["data_type"].startswith("simulated") and u["assembly_file"]]
    notes = Counter(u["assembly_note"] for u in units if u["assembly_note"])
    lines += ["## Checks", "",
              f"- Simulated assembly files matched by name, examples: {', '.join(asm_names[:3]) or 'NONE'}",
              f"- Simulated assembly not matched: {dict(notes) or 'none'}",
              f"- Sample dirs on disk but not in the sample lists: real {extra_real or 'none'}, "
              f"simulated {extra_sim[:10] or 'none'}",
              f"- Sample dirs in the lists but missing on disk: real "
              f"{sorted({u['sample'] for u in units if u['data_type'] == 'real' and not u['sample_dir_exists']}) or 'none'}, "
              f"simulated {sorted({u['sample'].split('_err_')[0] for u in units if u['data_type'].startswith('simulated') and not u['sample_dir_exists']}) or 'none'}"]
    with open(os.path.join(a.out, "completeness_summary.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
