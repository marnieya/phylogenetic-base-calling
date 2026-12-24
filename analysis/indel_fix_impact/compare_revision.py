#!/usr/bin/env python3
"""Compare the preprint's concatenated call files with the 2026 revision's re-calls.

The revision re-called every preprint unit with the refactored phylobc (repo branch repo-layout,
paper/revision_reruns/run.sh: `call real_current sim_custom`, then `concat`), which includes the
indel-parsing fix measured by the rest of this folder, error_estimate restricted to positions with a
prior (the 16 real full-depth and 14 simulated units without corrected priors in the preprint), and the
custom-simulation units re-assembled or placed for the revision.

  compare_revision.py --old-real DIR --new-real DIR [--old-sim DIR --new-sim DIR] --out OUT

Each DIR holds all_calls_pr_scaling<c>_precise.txt for c in MLE, 0.001, 0.0 (old: the preprint's
files, only read; new: <reruns>/real_current, <reruns>/sim_custom). Rows are matched on (label, pos)
within each condition. Writes to OUT:
  labels.tsv          per dataset and label: in the preprint / in the revision, rows in each (MLE)
  summary_by_depth.tsv per dataset, condition, depth (and error rate): rows in both, identical rows,
                      rows whose n_reads / GT / SA / PP call / any value changed, PP and SA calls that
                      went correct -> wrong and wrong -> correct, rows only in one version
  call_changes.tsv    every row present in both whose PP call, SA call or GT changed
  summary.md          the totals
  same_labels/<dataset>/all_calls_pr_scaling<c>_precise.txt
                      the revision's rows for the labels the preprint has, for summarize_metrics.py:
                      preprint vs same_labels measures the changes for the same units; the full revision
                      files also include the units the preprint lacked
A call is correct when it equals GT (as in compare_calls.py). Values are compared with the same
tolerance as compare_calls.py.
"""

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import CONDITIONS, iter_call_rows  # noqa: E402
from compare_calls import depth_of, error_rate_of, rows_equal  # noqa: E402

COLS = {"n_reads": 2, "GT": 3, "SA": 4, "PR": 5, "LL": 6, "PP": 7, "PP_val": 10}


def call_file(d, c):
    return os.path.join(d, f"all_calls_pr_scaling{c}_precise.txt")


def load(path):
    rows = {}
    for r in iter_call_rows(path):
        rows[(r[0], int(r[1]))] = tuple(r)
    return rows


def compare(dataset, old_dir, new_dir, labels, summary, changes, out):
    for c in CONDITIONS:
        po, pn = call_file(old_dir, c), call_file(new_dir, c)
        if not (os.path.exists(po) and os.path.exists(pn)):
            print(f"{dataset} {c}: missing {po if not os.path.exists(po) else pn}", file=sys.stderr)
            continue
        print(f"{dataset} {c}: reading {po}", file=sys.stderr)
        old = load(po)
        print(f"{dataset} {c}: comparing with {pn}", file=sys.stderr)
        seen = set()
        n_old_lab, n_new_lab = Counter(), Counter()
        for (lab, pos), r in old.items():
            n_old_lab[lab] += 1
        for rn in iter_call_rows(pn):
            lab, pos = rn[0], int(rn[1])
            n_new_lab[lab] += 1
            key = (dataset, c, depth_of(lab, dataset), error_rate_of(lab, dataset))
            s = summary[key]
            ro = old.get((lab, pos))
            if ro is None:
                s["rows_new_only"] += 1
                continue
            seen.add((lab, pos))
            s["rows_both"] += 1
            if rows_equal(list(ro), rn):
                s["rows_identical"] += 1
                continue
            s["rows_any_change"] += 1
            for name in ("n_reads", "GT", "SA", "PP"):
                if ro[COLS[name]] != rn[COLS[name]]:
                    s[f"{name}_changed"] += 1
            gt_o, gt_n = ro[COLS["GT"]], rn[COLS["GT"]]
            for name in ("PP", "SA"):
                co, cn = ro[COLS[name]] == gt_o, rn[COLS[name]] == gt_n
                if co and not cn:
                    s[f"{name}_correct_to_wrong"] += 1
                elif cn and not co:
                    s[f"{name}_wrong_to_correct"] += 1
            if any(ro[COLS[n]] != rn[COLS[n]] for n in ("PP", "SA", "GT")):
                changes.append([dataset, c, lab, pos, ro[COLS["n_reads"]], rn[COLS["n_reads"]], gt_o, gt_n,
                                ro[COLS["SA"]], rn[COLS["SA"]], ro[COLS["PP"]], rn[COLS["PP"]],
                                ro[COLS["PP_val"]], rn[COLS["PP_val"]]])
        old_labels = {lab for lab, _ in old}
        sd = out / "same_labels" / dataset
        sd.mkdir(parents=True, exist_ok=True)
        with open(pn) as fin, open(sd / f"all_calls_pr_scaling{c}_precise.txt", "w") as fout:
            for line in fin:
                if line.startswith("sample,") or line.split(",", 1)[0] in old_labels:
                    fout.write(line)
        for (lab, pos) in old.keys() - seen:
            summary[(dataset, c, depth_of(lab, dataset), error_rate_of(lab, dataset))]["rows_old_only"] += 1
        if c == "MLE":
            for lab in set(n_old_lab) | set(n_new_lab):
                labels.append([dataset, lab, depth_of(lab, dataset), error_rate_of(lab, dataset),
                               int(lab in n_old_lab), int(lab in n_new_lab), n_old_lab[lab], n_new_lab[lab]])
        del old


FIELDS = ["rows_both", "rows_identical", "rows_any_change", "n_reads_changed", "GT_changed", "SA_changed",
          "PP_changed", "PP_correct_to_wrong", "PP_wrong_to_correct", "SA_correct_to_wrong", "SA_wrong_to_correct",
          "rows_old_only", "rows_new_only"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old-real", required=True)
    ap.add_argument("--new-real", required=True)
    ap.add_argument("--old-sim")
    ap.add_argument("--new-sim")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    labels, changes = [], []
    summary = defaultdict(Counter)
    compare("real", a.old_real, a.new_real, labels, summary, changes, out)
    if a.old_sim and a.new_sim:
        compare("sim", a.old_sim, a.new_sim, labels, summary, changes, out)

    with open(out / "labels.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["dataset", "label", "depth", "error_rate", "in_preprint", "in_revision", "rows_preprint_MLE",
                    "rows_revision_MLE"])
        w.writerows(sorted(labels))
    with open(out / "summary_by_depth.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["dataset", "condition", "depth", "error_rate"] + FIELDS)
        for key in sorted(summary):
            w.writerow(list(key) + [summary[key][k] for k in FIELDS])
    with open(out / "call_changes.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["dataset", "condition", "label", "pos", "n_reads_preprint", "n_reads_revision", "GT_preprint",
                    "GT_revision", "SA_preprint", "SA_revision", "PP_preprint", "PP_revision", "PP_val_preprint",
                    "PP_val_revision"])
        w.writerows(changes)

    lines = ["# Preprint calls vs revision re-calls", ""]
    for ds in ("real", "sim"):
        lab = [l for l in labels if l[0] == ds]
        if not lab:
            continue
        both = sum(1 for l in lab if l[4] and l[5])
        lines += [f"## {ds}", "", f"- labels: {len(lab)} ({both} in both, {sum(1 for l in lab if l[4] and not l[5])} "
                  f"only in the preprint, {sum(1 for l in lab if l[5] and not l[4])} only in the revision)"]
        for c in CONDITIONS:
            tot = Counter()
            for key, s in summary.items():
                if key[0] == ds and key[1] == c:
                    tot.update(s)
            lines.append(f"- {c}: " + ", ".join(f"{k} {tot[k]}" for k in FIELDS))
        lines.append("")
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
