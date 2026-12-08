#!/usr/bin/env python3
"""Compare original calls with re-called ones, and build revised concatenated files.

Three versions of every re-called pileup's rows:
  original            the per-sample call files already on the cluster (preprint results)
  preprint2026_rerun  tag preprint-2026 re-run by recall.py: should reproduce `original`;
                      it checks that the code on the tag is what produced the preprint
  revised             the fixed code

The fix's effect is reported as original -> revised. Rows are matched on
(sample label, pos) within each prior-scaling condition.

Outputs, in <out>/compare/:
  per_pileup.tsv      one row per (pileup, condition): row counts in the three
                      versions, rerun-vs-original check, and original->revised changes
  rows_changed.tsv    every (condition, label, pos) whose row differs original -> revised
  summary.md          totals by dataset and depth (how many pileups/samples affected)

With --real-concat-dir / --sim-concat-dir (dirs holding the original
all_calls_pr_scaling<c>_precise.txt), also writes
  <out>/revised_concat/<dataset>/all_calls_pr_scaling<c>_precise__REVISED.txt
= the original concatenated file with the re-called labels' rows replaced by the
revised rows (labels whose revised run failed keep their original rows).
The original concatenated files are only read.
"""

import argparse
import csv
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import CALL_COLUMNS, CONDITIONS, call_file_name, iter_call_rows  # noqa: E402

CALL_FIELDS = ["PR", "LL", "PP"]
VAL_FIELDS = ["PR_val", "LL_val", "PP_val"]
REL_TOL, ABS_TOL = 1e-9, 1e-12
SUFFIX = {"preprint2026_rerun": "PREPRINT2026_RERUN", "revised": "REVISED"}


def fnum(x):
    try:
        return float(x)
    except ValueError:
        return math.nan


def same_val(a, b):
    a, b = fnum(a), fnum(b)
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    return math.isclose(a, b, rel_tol=REL_TOL, abs_tol=ABS_TOL)


def rows_equal(r1, r2):
    return r1[:8] == r2[:8] and all(same_val(x, y) for x, y in zip(r1[8:], r2[8:]))


def load_rows(path, labels):
    """{label: {pos: row}} for the given labels; None if the file is missing."""
    if not os.path.exists(path):
        return None
    out = {lab: {} for lab in labels}
    for r in iter_call_rows(path):
        if r[0] in out:
            out[r[0]][int(r[1])] = r
    return out


def correct(call, gt):
    return call == gt


def depth_of(label, dataset):
    if dataset == "real":
        return "full" if label.endswith("_full") else label.rsplit("_", 1)[1]
    return label.rsplit("_", 2)[1] if "simulated_" in label else "NA"  # e.g. 5x


def error_rate_of(label, dataset):
    if dataset != "sim":
        return ""
    return label.split("_err_", 1)[1].split(".simulated", 1)[0] if "_err_" in label else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="impact-analysis output root (with recalls/)")
    ap.add_argument("--scan-dir", required=True)
    ap.add_argument("--real-concat-dir", help="dir with the original real all_calls_pr_scaling<c>_precise.txt")
    ap.add_argument("--sim-concat-dir", help="dir with the original simulated all_calls_pr_scaling<c>_precise.txt")
    a = ap.parse_args()

    out = Path(a.out).resolve()
    cmp_dir = out / "compare"
    cmp_dir.mkdir(exist_ok=True)

    scan = {}
    with open(os.path.join(a.scan_dir, "pileup_summary.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            scan[(r["sample_dir"], r["pileup"])] = r

    runs = defaultdict(dict)  # (sample_dir, pileup) -> {version: exit_code}
    with open(out / "recalls" / "runs.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            runs[(r["sample_dir"], r["pileup"])][r["version"]] = int(r["exit_code"])

    by_dir = defaultdict(list)
    for (d, p), codes in runs.items():
        s = scan[(d, p)]
        by_dir[d].append((p, s["label"], s["prefix_base"], s["dataset"], codes))

    per_pileup_f = open(cmp_dir / "per_pileup.tsv", "w", newline="")
    changed_f = open(cmp_dir / "rows_changed.tsv", "w", newline="")
    pp_fields = ["dataset", "error_rate", "depth", "label", "prefix_base", "condition",
                 "exit_rerun", "exit_revised", "rows_original", "rows_rerun", "rows_revised",
                 "rerun_matches_original", "rows_only_original", "rows_only_revised",
                 "rows_changed", "n_reads_changed",
                 "PR_call_changed", "LL_call_changed", "PP_call_changed",
                 "LL_correct_to_wrong", "LL_wrong_to_correct",
                 "PP_correct_to_wrong", "PP_wrong_to_correct",
                 "max_abs_dLL_val", "max_abs_dPP_val"]
    wp = csv.DictWriter(per_pileup_f, pp_fields, delimiter="\t")
    wp.writeheader()
    wc = csv.writer(changed_f, delimiter="\t")
    wc.writerow(["condition", "dataset", "label", "pos", "change"]
                + [f"{c}_original" for c in CALL_COLUMNS[2:]] + [f"{c}_revised" for c in CALL_COLUMNS[2:]])

    revised_labels = {"real": set(), "sim": set()}
    pp_rows = []
    for d, items in sorted(by_dir.items()):
        sample = os.path.basename(d.rstrip("/"))
        for pb in sorted({it[2] for it in items}):
            its = [it for it in items if it[2] == pb]
            labels = [it[1] for it in its]
            for c in CONDITIONS:
                fn = call_file_name(pb, c)
                orig = load_rows(os.path.join(d, fn), labels)
                vers = {}
                for v, suf in SUFFIX.items():
                    vers[v] = load_rows(str(out / "recalls" / v / sample / fn.replace(
                        "_precise.txt", f"_precise__{suf}.txt")), labels)
                for p, lab, _pb, dataset, codes in its:
                    o = orig[lab] if orig else {}
                    rr = vers["preprint2026_rerun"][lab] if vers["preprint2026_rerun"] else {}
                    rv = vers["revised"][lab] if vers["revised"] else {}
                    if codes.get("revised") == 0:
                        revised_labels[dataset].add(lab)
                    rec = dict.fromkeys(pp_fields, 0)
                    rec.update(dataset=dataset, error_rate=error_rate_of(lab, dataset),
                               depth=depth_of(lab, dataset), label=lab, prefix_base=pb, condition=c,
                               exit_rerun=codes.get("preprint2026_rerun"), exit_revised=codes.get("revised"),
                               rows_original=len(o), rows_rerun=len(rr), rows_revised=len(rv),
                               max_abs_dLL_val=0.0, max_abs_dPP_val=0.0)
                    rec["rerun_matches_original"] = (set(o) == set(rr)
                                                     and all(rows_equal(o[k], rr[k]) for k in o))
                    for pos in sorted(set(o) | set(rv)):
                        ro, rn = o.get(pos), rv.get(pos)
                        if ro is None or rn is None:
                            rec["rows_only_original" if rn is None else "rows_only_revised"] += 1
                            change = "only_original" if rn is None else "only_revised"
                        elif rows_equal(ro, rn):
                            continue
                        else:
                            changes = []
                            rec["rows_changed"] += 1
                            if ro[2] != rn[2]:
                                rec["n_reads_changed"] += 1
                                changes.append("n_reads")
                            gt = ro[3]
                            for fld in CALL_FIELDS:
                                i = CALL_COLUMNS.index(fld)
                                if ro[i] != rn[i]:
                                    rec[f"{fld}_call_changed"] += 1
                                    changes.append(f"{fld}_call")
                                    if fld in ("LL", "PP"):
                                        if correct(ro[i], gt) and not correct(rn[i], gt):
                                            rec[f"{fld}_correct_to_wrong"] += 1
                                        elif correct(rn[i], gt) and not correct(ro[i], gt):
                                            rec[f"{fld}_wrong_to_correct"] += 1
                            for fld, key in (("LL_val", "max_abs_dLL_val"), ("PP_val", "max_abs_dPP_val")):
                                i = CALL_COLUMNS.index(fld)
                                if not same_val(ro[i], rn[i]):
                                    changes.append(fld)
                                    dv = abs(fnum(ro[i]) - fnum(rn[i]))
                                    if not math.isnan(dv):
                                        rec[key] = max(rec[key], dv)
                            change = "+".join(changes) or "other"
                        blank = [""] * (len(CALL_COLUMNS) - 2)
                        wc.writerow([c, dataset, lab, pos, change]
                                    + (ro[2:] if ro else blank) + (rn[2:] if rn else blank))
                    wp.writerow(rec)
                    pp_rows.append(rec)
    per_pileup_f.close()
    changed_f.close()

    write_summary(cmp_dir / "summary.md", pp_rows, scan)

    for dataset, cdir in (("real", a.real_concat_dir), ("sim", a.sim_concat_dir)):
        if cdir:
            build_revised_concat(dataset, cdir, out, revised_labels[dataset], by_dir)
    print(f"wrote {cmp_dir}", file=sys.stderr)


def write_summary(path, pp_rows, scan):
    in_analysis = [s for s in scan.values() if s["in_analysis"] == "True"]
    lines = ["# Indel-fix impact: original (preprint) -> revised calls", ""]
    lines.append("Pileups scanned (in analysis): "
                 + ", ".join(f"{ds} {sum(1 for s in in_analysis if s['dataset'] == ds)}"
                             for ds in ("real", "sim")))
    for ds in ("real", "sim"):
        ss = [s for s in in_analysis if s["dataset"] == ds]
        if not ss:
            continue
        raw = [s for s in ss if s["diff_positions"] not in ("0", "NA")]
        wr = [s for s in ss if s["diff_written_positions"] not in ("0", "NA")]
        crash = [s for s in ss if s["predicted_old_crash"] == "True"]
        lines += ["", f"## {ds}", "",
                  f"- pileups with any position parsed differently: {len(raw)} of {len(ss)} "
                  f"({len({s['prefix_base'] for s in raw})} samples)",
                  f"- ... at positions that get a call row: {len(wr)} pileups "
                  f"({len({s['prefix_base'] for s in wr})} samples), "
                  f"{sum(int(s['diff_written_positions']) for s in wr)} positions, "
                  f"{sum(int(s['swallowed_alt_bases_written']) for s in wr)} non-reference reads and "
                  f"{sum(int(s['swallowed_star_written']) for s in wr)} '*' reads wrongly removed by the old "
                  f"parser (reads matching the reference were never removed); "
                  f"{sum(int(s['quals_mispaired_written']) for s in wr)} reads scored with a shifted quality "
                  f"({sum(int(s['quals_mispaired_different_value_written']) for s in wr)} with a different value)",
                  f"- pileups with a lowercase n read at a called position (old code crashed): {len(crash)}",
                  f"- pileups where the old parser was not a subsequence of the new one (unexpected): "
                  f"{sum(1 for s in ss if s['old_not_subsequence_positions'] not in ('0', 'NA'))}",
                  f"- new-parser errors: {sum(int(s['new_parser_errors']) for s in ss)}",
                  f"- written positions with only uninformative reads: "
                  f"{sum(int(s['all_uninformative_written']) for s in ss if s['all_uninformative_written'] != 'NA')}"
                  f" (gap-rule lookup reads a different MSA column at "
                  f"{sum(int(s['all_uninformative_gap_lookup_differs']) for s in ss if s['all_uninformative_gap_lookup_differs'] != 'NA')})",
                  f"- pileups covering the last reference position (skipped by call_bases): "
                  f"{sum(1 for s in ss if s['last_ref_pos_covered'] == 'True')}"]
        for c in CONDITIONS:
            rr = [r for r in pp_rows if r["dataset"] == ds and r["condition"] == c]
            if not rr:
                continue
            lines += ["", f"### {ds}, pr_scaling={c}", "",
                      "| depth | pileups re-called | rerun != original | rows changed | n_reads changed | "
                      "LL calls changed | PP calls changed | PP correct->wrong | PP wrong->correct | "
                      "rows only original | rows only revised |",
                      "|---|---|---|---|---|---|---|---|---|---|---|"]
            depths = sorted({r["depth"] for r in rr}, key=lambda x: (x == "full", x))
            for dep in depths + ["all"]:
                sub = rr if dep == "all" else [r for r in rr if r["depth"] == dep]
                tot = lambda k: sum(r[k] for r in sub)  # noqa: E731
                lines.append(f"| {dep} | {len(sub)} | {sum(1 for r in sub if not r['rerun_matches_original'])} | "
                             f"{tot('rows_changed')} | {tot('n_reads_changed')} | {tot('LL_call_changed')} | "
                             f"{tot('PP_call_changed')} | {tot('PP_correct_to_wrong')} | "
                             f"{tot('PP_wrong_to_correct')} | {tot('rows_only_original')} | "
                             f"{tot('rows_only_revised')} |")
            call_changed = {r["prefix_base"] for r in rr if r["LL_call_changed"] or r["PP_call_changed"]}
            lines.append(f"\nSamples with at least one LL or PP call change: {len(call_changed)}")
    Path(path).write_text("\n".join(lines) + "\n")


def build_revised_concat(dataset, cdir, out, labels, by_dir):
    dest = out / "revised_concat" / dataset
    dest.mkdir(parents=True, exist_ok=True)
    for c in CONDITIONS:
        src = os.path.join(cdir, f"all_calls_pr_scaling{c}_precise.txt")
        dst = dest / f"all_calls_pr_scaling{c}_precise__REVISED.txt"
        if not os.path.exists(src):
            print(f"skip {dataset} {c}: {src} not found", file=sys.stderr)
            continue
        if os.path.realpath(src) == os.path.realpath(dst):
            sys.exit("refusing to overwrite an original file")
        kept = dropped = added = 0
        with open(src) as fi, open(dst, "x") as fo:
            for line in fi:
                if line.startswith("sample,"):
                    if kept == 0 and dropped == 0:
                        fo.write(line)
                    continue
                if line.split(",", 1)[0] in labels:
                    dropped += 1
                    continue
                fo.write(line)
                kept += 1
            for d, items in sorted(by_dir.items()):
                sample = os.path.basename(d.rstrip("/"))
                for pb in sorted({it[2] for it in items if it[3] == dataset}):
                    p = out / "recalls" / "revised" / sample / call_file_name(pb, c).replace(
                        "_precise.txt", "_precise__REVISED.txt")
                    if not p.exists():
                        continue
                    for r in iter_call_rows(p):
                        if r[0] in labels:
                            fo.write(",".join(r) + "\n")
                            added += 1
        print(f"{dst}: kept {kept}, replaced {dropped} original rows with {added} revised rows",
              file=sys.stderr)


if __name__ == "__main__":
    main()
