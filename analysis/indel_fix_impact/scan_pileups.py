#!/usr/bin/env python3
"""Scan pileups for positions where the indel-parsing fix changes the reads.

Read-only: nothing under the sample directories is written. For every
`*_piledup.txt` in each sample directory, every pileup line is parsed with the
old (preprint-2026) and the new (fixed) read-marker stripping, and positions
where they differ are recorded. Each such position is also classified by
whether call_bases.py actually writes a row for it (the same filters as
call_pileup/write_calls, using the pileup's indexing MSA).

Also measured, without changing anything:
  * lowercase `n` reads at written positions (the preprint-2026 code crashed on
    these, part-way through writing the MLE file; see README);
  * positions where every read is uninformative (`*`/N/n), where the gap rule
    reads `subsample_assembly[pos-1]`, and whether that differs from the
    subsample base in the reference-aligned MSA column;
  * whether the last reference position (skipped by `pos >= len(msa_dict_idx)`)
    is covered.

Outputs (in --out):
  pileup_summary.tsv   one row per pileup
  position_diffs.tsv   one row per position where old and new parsing differ,
                       or where a lowercase `n` read occurs
"""

import argparse
import csv
import glob
import os
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (CONDITIONS, call_file_name, iter_call_rows, load_call_bases,  # noqa: E402
                     old_strip, sample_label)

cb = load_call_bases()

UNINFORMATIVE = set("*Nn")

SUMMARY_FIELDS = [
    "dataset", "sample_dir", "pileup", "label", "prefix_base", "in_analysis", "msa_status",
    "n_positions", "n_written_positions",
    "diff_positions", "diff_written_positions",
    "reads_swallowed", "reads_swallowed_written",
    "swallowed_alt_bases_written", "swallowed_star_written",
    "quals_mispaired_written", "quals_mispaired_different_value_written",
    "old_not_subsequence_positions", "new_parser_errors",
    "lowercase_n_positions_written", "predicted_old_crash",
    "all_uninformative_written", "all_uninformative_gap_lookup_differs",
    "all_uninformative_gap_rule_affected", "last_ref_pos_covered",
] + [f"orig_rows_{c}" for c in CONDITIONS]

DIFF_FIELDS = [
    "label", "pos", "ref", "written", "n_reads_samtools", "n_reads_old", "n_reads_new",
    "swallowed", "quals_mispaired", "quals_mispaired_different_value", "lowercase_n", "bases",
]


def subsequence_map(old, new):
    """Indices in `new` matched greedily by each char of `old`, or None if
    `old` is not a subsequence of `new`."""
    out, j = [], 0
    for ch in old:
        while j < len(new) and new[j] != ch:
            j += 1
        if j == len(new):
            return None
        out.append(j)
        j += 1
    return out


def written_positions(pileup_dir, prefix, prefix_base):
    """Return (set of pileup positions call_bases would write, gap info), or
    (None, reason) if the indexing MSA cannot be read."""
    try:
        gt, ref, sub = cb.read_alignment(pileup_dir, prefix, prefix_base)
    except (OSError, IndexError) as e:
        return None, f"msa_unreadable: {type(e).__name__}"
    msa_dict_idx = [p for p, b in enumerate(ref) if b != "-"]
    starts = [(i + 1) for i, (g, r) in enumerate(zip(gt, ref)) if g != "-" and r != "-"]
    if not starts:
        return None, "msa_no_overlap"
    gt_start = starts[0]
    info = {"msa_dict_idx": msa_dict_idx, "gt": gt, "ref": ref, "sub": sub, "gt_start": gt_start}
    return info, "ok"


def is_written(pos, info):
    if info is None:
        return None
    idx = info["msa_dict_idx"]
    if pos < info["gt_start"] or pos >= len(idx):
        return False
    col = idx[pos - 1]
    if info["ref"][col] == "-" or info["gt"][col] == "-":
        return False
    return info["gt"][col] != "N"  # write_calls skips GT == N


def original_row_counts(sample_dir, prefix_base):
    """{condition: Counter(label -> rows)} from the original per-sample call files."""
    counts = {}
    for c in CONDITIONS:
        p = os.path.join(sample_dir, call_file_name(prefix_base, c))
        counts[c] = Counter(r[0] for r in iter_call_rows(p)) if os.path.exists(p) else None
    return counts


def scan_pileup(sample_dir, pileup, dataset, sub_depths, orig_cache):
    pileup_dir = sample_dir.rstrip("/") + "/"
    prefix, prefix_base = cb.parse_sample_names(pileup)
    label = sample_label(prefix, prefix_base)
    if dataset == "real":
        depth = "full" if prefix == prefix_base else prefix[len(prefix_base) + 1:]
        # full depth is always included: its calls (not ROC curves) are kept for later use
        in_analysis = depth == "full" or depth in sub_depths
    else:
        in_analysis = True
    info, msa_status = written_positions(pileup_dir, prefix, prefix_base)

    s = dict.fromkeys(SUMMARY_FIELDS, 0)
    s.update(dataset=dataset, sample_dir=sample_dir, pileup=pileup, label=label,
             prefix_base=prefix_base, in_analysis=in_analysis, msa_status=msa_status,
             predicted_old_crash=False, last_ref_pos_covered="NA" if info is None else False)
    if info is None:
        for k in ("n_written_positions", "diff_written_positions", "reads_swallowed_written",
                  "swallowed_alt_bases_written", "swallowed_star_written",
                  "quals_mispaired_written", "quals_mispaired_different_value_written",
                  "lowercase_n_positions_written", "all_uninformative_written",
                  "all_uninformative_gap_lookup_differs", "all_uninformative_gap_rule_affected"):
            s[k] = "NA"
        s["predicted_old_crash"] = "NA"
    diffs = []

    with open(os.path.join(sample_dir, pileup)) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            pos, ref_base, n_sam, bases, quals = int(fields[1]), fields[2], fields[3], fields[4], fields[5]
            s["n_positions"] += 1
            old = old_strip(bases)
            try:
                new = cb.strip_read_markers(bases)
            except ValueError:
                s["new_parser_errors"] += 1  # the fixed call_bases.py would stop here too
                continue
            written = is_written(pos, info)
            if written:
                s["n_written_positions"] += 1
            if info is not None and pos == len(info["msa_dict_idx"]) and len(new) > 0:
                s["last_ref_pos_covered"] = True
            n_lower = new.count("n")
            if written and n_lower:
                s["lowercase_n_positions_written"] += 1
                s["predicted_old_crash"] = True
            if written and new and all(ch in UNINFORMATIVE for ch in new):
                s["all_uninformative_written"] += 1
                col = info["msa_dict_idx"][pos - 1]
                looked_up, aligned = info["sub"][pos - 1], info["sub"][col]
                if looked_up != aligned:
                    s["all_uninformative_gap_lookup_differs"] += 1
                # the gap rule only checks for '-', so the output changes only if exactly one is a gap
                if (looked_up == "-") != (aligned == "-"):
                    s["all_uninformative_gap_rule_affected"] += 1

            if old == new and not n_lower:
                continue
            mispaired = mispaired_diff = 0
            swallowed = ""
            if old != new:
                s["diff_positions"] += 1
                swallowed_counts = Counter(new) - Counter(old)
                swallowed = "".join(sorted(swallowed_counts.elements()))
                s["reads_swallowed"] += len(new) - len(old)
                m = subsequence_map(old, new)
                if m is None:
                    s["old_not_subsequence_positions"] += 1
                else:
                    # old zips its shorter read string with the full quality string,
                    # so read i is scored with quality i instead of quality m[i]
                    mispaired = sum(1 for i, j in enumerate(m) if i != j)
                    mispaired_diff = sum(1 for i, j in enumerate(m)
                                         if i != j and quals[i] != quals[j])
                if written:
                    s["diff_written_positions"] += 1
                    s["reads_swallowed_written"] += len(new) - len(old)
                    s["swallowed_star_written"] += swallowed_counts.get("*", 0)
                    s["swallowed_alt_bases_written"] += sum(
                        v for k, v in swallowed_counts.items() if k.upper() in "ACGT")
                    s["quals_mispaired_written"] += mispaired
                    s["quals_mispaired_different_value_written"] += mispaired_diff
            diffs.append({
                "label": label, "pos": pos, "ref": ref_base,
                "written": "NA" if written is None else written,
                "n_reads_samtools": n_sam, "n_reads_old": len(old), "n_reads_new": len(new),
                "swallowed": swallowed, "quals_mispaired": mispaired,
                "quals_mispaired_different_value": mispaired_diff,
                "lowercase_n": n_lower, "bases": bases,
            })

    if prefix_base not in orig_cache:
        orig_cache[prefix_base] = original_row_counts(sample_dir, prefix_base)
    for c in CONDITIONS:
        cnt = orig_cache[prefix_base][c]
        s[f"orig_rows_{c}"] = "no_file" if cnt is None else cnt.get(label, 0)
    return s, diffs


def scan_sample_dir(args):
    sample_dir, dataset, sub_depths = args
    orig_cache = {}
    results = []
    for p in sorted(glob.glob(os.path.join(sample_dir, "*_piledup.txt"))):
        name = os.path.basename(p)
        if "_rep" in name:  # sub20 replicate study: not part of the analysis
            continue
        results.append(scan_pileup(sample_dir, name, dataset, sub_depths, orig_cache))
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--real-dirs", nargs="*", default=[], help="real-data sample dirs (SRR*_files)")
    ap.add_argument("--sim-dirs", nargs="*", default=[], help="simulated sample dirs (*_files)")
    ap.add_argument("--sub-depths", default="sub0.8,sub1,sub3,sub5,sub10,sub20",
                    help="real-data subsample depths in the analysis (default: %(default)s); "
                         "full depth is always included")
    ap.add_argument("--out", required=True, help="output dir for the scan tables")
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    depths = set(a.sub_depths.split(","))
    tasks = [(d, "real", depths) for d in a.real_dirs] + [(d, "sim", depths) for d in a.sim_dirs]
    if not tasks:
        ap.error("no sample dirs given")

    summary_path = os.path.join(a.out, "pileup_summary.tsv")
    diffs_path = os.path.join(a.out, "position_diffs.tsv")
    n_done = 0
    with open(summary_path, "w", newline="") as fs, open(diffs_path, "w", newline="") as fd, \
            ProcessPoolExecutor(max_workers=a.jobs) as ex:
        ws = csv.DictWriter(fs, SUMMARY_FIELDS, delimiter="\t")
        wd = csv.DictWriter(fd, DIFF_FIELDS, delimiter="\t")
        ws.writeheader()
        wd.writeheader()
        for results in ex.map(scan_sample_dir, tasks):
            for s, diffs in results:
                ws.writerow(s)
                wd.writerows(diffs)
            n_done += 1
            if n_done % 20 == 0 or n_done == len(tasks):
                print(f"scanned {n_done}/{len(tasks)} sample dirs", file=sys.stderr)
    print(f"wrote {summary_path} and {diffs_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
