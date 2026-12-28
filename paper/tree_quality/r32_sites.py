#!/usr/bin/env python3
"""How well the mutations that distinguish a sample from its nearest reference-era sequence are recovered.

The third part of R3.2. Takes the positions r32-nearest found and the calls that already exist, and reports,
per sample, accuracy and call rate at those positions and over all positions, for SA and for PP at a chosen
threshold.

Calls are compared exactly as the paper's figures compare them (paper/compare_nucleotides.py: IUPAC-aware,
and a position where either side is N or a gap counts as not called). PP_val in the "_precise" call files is
log10(probability), so the threshold is applied in log10 space, as plot_common.py does.
"""

import argparse
import csv
import math
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from compare_nucleotides import compare_nucleotides  # noqa: E402


def log10_threshold(t):
    """log10(t) for t = 1 - delta, without losing the precision of a t very close to 1."""
    if t <= 0:
        return -math.inf
    delta = 1.0 - t
    if delta <= 0:
        return 0.0
    return math.log1p(-delta) / math.log(10)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sites", required=True, help="distinguishing_sites.tsv from r32-nearest")
    p.add_argument("--calls", required=True, nargs="+", help="all_calls_*_precise.txt")
    p.add_argument("--subsample", default="sub5", help="which depth to score (e.g. sub5, or full)")
    p.add_argument("--threshold-delta", type=float, default=1e-5,
                   help="PP threshold as 1 - delta; the paper's recommended threshold is 1e-5")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    threshold = 1.0 - args.threshold_delta
    log_t = log10_threshold(threshold)

    sites = defaultdict(set)
    with open(args.sites, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            sites[row["sample"]].add(int(row["position"]))
    if not sites:
        sys.exit(f"no positions in {args.sites}")

    # per run: [acc, called, n] for SA and PP, at the distinguishing sites and everywhere
    zero = lambda: {"SA": [0.0, 0, 0], "PP": [0.0, 0, 0]}        # noqa: E731
    at_sites = defaultdict(zero)
    overall = defaultdict(zero)
    seen_positions = defaultdict(set)
    rows_read = skipped = 0

    for path in args.calls:
        with open(path, newline="") as fh:
            reader = csv.reader(fh)
            header = next(reader)
            col = {name: i for i, name in enumerate(header)}
            for row in reader:
                try:
                    sample = row[col["sample"]]
                    pos = int(row[col["pos"]])
                    gt = row[col["GT"]]
                    sa = row[col["SA"]]
                    pp = row[col["PP"]]
                    pp_val = float(row[col["PP_val"]])
                except (ValueError, IndexError, KeyError):
                    skipped += 1
                    continue
                rows_read += 1

                parts = sample.split("_", 1)
                run, subsample = (parts[0], parts[1]) if len(parts) == 2 else (parts[0], "full")
                if subsample != args.subsample or run not in sites:
                    continue

                pp_called = pp if pp_val >= log_t else "N"
                scores = {"SA": compare_nucleotides(sa, gt), "PP": compare_nucleotides(pp_called, gt)}

                for bucket in (overall[run], at_sites[run] if pos in sites[run] else None):
                    if bucket is None:
                        continue
                    for method, (acc, called) in scores.items():
                        bucket[method][0] += acc
                        bucket[method][1] += called
                        bucket[method][2] += 1
                if pos in sites[run]:
                    seen_positions[run].add(pos)

    def metrics(bucket):
        acc, called, n = bucket
        return (acc / called if called else float("nan"), called / n if n else float("nan"))

    out_rows = []
    for run in sorted(sites):
        d, o = at_sites.get(run), overall.get(run)
        if d is None:
            out_rows.append([run, len(sites[run]), 0] + ["NA"] * 8)
            continue
        sa_acc, sa_cr = metrics(d["SA"])
        pp_acc, pp_cr = metrics(d["PP"])
        osa_acc, osa_cr = metrics(o["SA"])
        opp_acc, opp_cr = metrics(o["PP"])
        out_rows.append([
            run, len(sites[run]), len(seen_positions[run]),
            f"{sa_acc:.4f}", f"{sa_cr:.4f}", f"{pp_acc:.4f}", f"{pp_cr:.4f}",
            f"{osa_acc:.4f}", f"{osa_cr:.4f}", f"{opp_acc:.4f}", f"{opp_cr:.4f}",
        ])

    out_path = os.path.join(args.out, f"r32_sites_{args.subsample}.tsv")
    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "distinguishing_sites", "sites_with_calls",
                    "sa_accuracy_sites", "sa_call_rate_sites", "pp_accuracy_sites", "pp_call_rate_sites",
                    "sa_accuracy_all", "sa_call_rate_all", "pp_accuracy_all", "pp_call_rate_all"])
        w.writerows(out_rows)

    scored = [r for r in out_rows if r[3] != "NA"]
    report = os.path.join(args.out, f"r32_sites_{args.subsample}_report.txt")
    with open(report, "w") as rep:
        rep.write(f"subsample\t{args.subsample}\nPP threshold\t1 - {args.threshold_delta:g}\n")
        rep.write(f"call rows read\t{rows_read}\nrows skipped\t{skipped}\n")
        rep.write(f"samples with distinguishing sites\t{len(sites)}\nsamples scored\t{len(scored)}\n")
        covered = sum(int(r[2]) for r in scored)
        asked = sum(int(r[1]) for r in scored)
        rep.write(f"distinguishing sites with calls\t{covered} of {asked}\n")
        if scored:
            def col_mean(i):
                vals = [float(r[i]) for r in scored if r[i] != "NA" and r[i] == r[i]]
                return sum(vals) / len(vals) if vals else float("nan")
            rep.write("\nmean over samples (at the distinguishing sites, then over all sites)\n")
            rep.write(f"  SA accuracy\t{col_mean(3):.4f}\t{col_mean(7):.4f}\n")
            rep.write(f"  SA call rate\t{col_mean(4):.4f}\t{col_mean(8):.4f}\n")
            rep.write(f"  PP accuracy\t{col_mean(5):.4f}\t{col_mean(9):.4f}\n")
            rep.write(f"  PP call rate\t{col_mean(6):.4f}\t{col_mean(10):.4f}\n")
    print(open(report).read())
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main()
