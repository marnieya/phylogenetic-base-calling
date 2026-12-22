#!/usr/bin/env python3
"""Candidate supplement: how far each sample is from the reference vs how much PP gains over SA.

x: the sample's divergence from the reference, i.e. the sites where its full-depth consensus (the ground
   truth) differs from Wuhan-Hu-1, counted over the full-depth call file's sites.
y: accuracy (correct / called) of PP at the recommended threshold 1 - 1e-5 minus that of SA at the paper's
   setting (Illumina: viral-ngs min_coverage 3; ONT: ARTIC minimum depth 3), per subsample.
One panel per dataset (Illumina, ONT); one line per subsample depth, joining the samples in order of
divergence. Subsamples whose SA assembly has no called base have no SA accuracy and are left out.

Reads the MLE call files of real_current and real_ont (full-depth rows), the reference FASTA and
scoring_units.tsv (paper/scoring_table.py). Writes divergence_vs_accuracy.csv, divergence_by_sample.csv and
divergence_vs_accuracy.pdf, and prints the divergence per dataset.

usage: python divergence_supplement.py --root $OUT --ref $REF_FASTA --scoring scoring_units.tsv --out <folder>
"""
import argparse
import csv
import os
import statistics as stats
import sys
from collections import defaultdict

DATASETS = [  # (scoring_units dataset, call folder, label, SA at the paper's setting)
    ("real", "real_current", "Short reads (Illumina)", "SA min_coverage 3"),
    ("ont", "real_ont", "Long reads (ONT)", "SA ARTIC minimum depth 3"),
]
PP_REC = "PP threshold 1-1e-5"
DEPTHS = ["0.8", "1", "3", "5", "10", "20"]
CALLS = "all_calls_pr_scalingMLE_precise.txt"


def read_fasta(path):
    with open(path) as fh:
        return "".join(line.strip().upper() for line in fh if not line.startswith(">"))


def divergence(call_file, ref):
    """{run: (sites differing from the reference, sites)} from the full-depth rows (labels <run>_full, or a
    bare <run>; subsample rows <run>_sub<depth> are skipped)."""
    out = defaultdict(lambda: [0, 0])
    with open(call_file) as fh:
        for r in csv.DictReader(fh):
            if "_sub" in r["sample"] or r["GT"] not in ("A", "C", "G", "T"):
                continue
            pos = int(r["pos"])
            if pos > len(ref):
                continue
            run = r["sample"][:-len("_full")] if r["sample"].endswith("_full") else r["sample"]
            d = out[run]
            d[1] += 1
            d[0] += r["GT"] != ref[pos - 1]
    return {k: tuple(v) for k, v in out.items()}


def accuracy_differences(scoring_file, ds, sa_method):
    """[(run, depth, SA accuracy, PP accuracy)] for the subsamples where both have calls."""
    by = defaultdict(dict)
    with open(scoring_file) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["dataset"] != ds or r["method"] not in (sa_method, PP_REC) or r["status"] != "ok":
                continue
            if r["A_over_C"] in ("", "nan"):
                continue
            by[(r["prefix"], r["depth"])][r["method"]] = float(r["A_over_C"])
    rows = []
    for (prefix, depth), m in by.items():
        if sa_method in m and PP_REC in m:
            rows.append((prefix.partition("_sub")[0], depth, m[sa_method], m[PP_REC]))
    return rows


def build(root, ref_fasta, scoring_file):
    ref = read_fasta(ref_fasta)
    points, samples = [], []
    for ds, folder, label, sa_method in DATASETS:
        div = divergence(os.path.join(root, folder, CALLS), ref)
        for run, (n_diff, n_sites) in sorted(div.items()):
            samples.append([ds, run, n_diff, n_sites])
        diffs = accuracy_differences(scoring_file, ds, sa_method)
        unmatched = sorted({run for run, *_ in diffs if run not in div})
        for run, depth, sa, pp in diffs:
            if run in div:
                points.append([ds, run, depth, div[run][0], sa, pp, pp - sa])
        if unmatched:   # say so rather than leave a panel silently empty
            print(f"{label}: {len(unmatched)} runs with scores but no full-depth rows, e.g. {unmatched[:3]}",
                  file=sys.stderr)
    return points, samples


def draw(points, filename):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import cm

    fig, axes = plt.subplots(1, len(DATASETS), figsize=(3.6 * len(DATASETS) + 1.4, 3.2), squeeze=False)
    colors = {d: cm.viridis(i / (len(DEPTHS) - 1)) for i, d in enumerate(DEPTHS)}
    for ax, (ds, _, label, _) in zip(axes[0], DATASETS):
        for d in DEPTHS:
            pts = sorted((p[3], p[6]) for p in points if p[0] == ds and p[2] == d)
            if not pts:
                continue
            ax.plot([x for x, _ in pts], [y for _, y in pts], color=colors[d], linewidth=0.9, marker="o",
                    markersize=2.5, label=f"{d}x")
        ax.axhline(0, color="0.4", linewidth=0.6, linestyle=":")
        ax.set_title(label, fontsize=10)
        ax.set_xlabel("Sites where the sample differs from the reference", fontsize=9)
        ax.ticklabel_format(axis="y", useOffset=False, style="plain")
        ax.tick_params(labelsize=8)
        ax.grid(alpha=0.25, linewidth=0.5)
    axes[0][0].set_ylabel("Accuracy, PP at 1-1e-5 minus SA", fontsize=9)
    handles, labels = axes[0][0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0, 0.88, 1))
    fig.legend(handles, labels, loc="center left", bbox_to_anchor=(0.885, 0.5), fontsize=8, frameon=False,
               title="Mean depth", title_fontsize=8)
    fig.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {filename}", file=sys.stderr)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True, help="run.sh OUT")
    ap.add_argument("--ref", required=True, help="reference FASTA (REF_FASTA)")
    ap.add_argument("--scoring", required=True, help="scoring_units.tsv from scoring_table.py")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    points, samples = build(a.root, a.ref, a.scoring)
    with open(os.path.join(a.out, "divergence_by_sample.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["dataset", "run", "sites_differing_from_reference", "full_depth_sites"])
        w.writerows(samples)
    with open(os.path.join(a.out, "divergence_vs_accuracy.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["dataset", "run", "depth", "sites_differing_from_reference", "sa_accuracy",
                    "pp_accuracy_1-1e-5", "pp_minus_sa"])
        w.writerows(points)
    for ds, _, label, _ in DATASETS:
        v = [s[2] for s in samples if s[0] == ds]
        if v:
            print(f"{label}: {len(v)} samples; sites differing from the reference: median {stats.median(v):g}, "
                  f"range {min(v)}-{max(v)}", file=sys.stderr)
    draw(points, os.path.join(a.out, "divergence_vs_accuracy.pdf"))


if __name__ == "__main__":
    main()
