#!/usr/bin/env python3
"""Turn the benchmark TSVs into one cost table per stage, tool and N.

Columns: stage, tool, n, runs, wall_s (median), wall_s_min, wall_s_max, cpu_s (median),
max_rss_mb (median), s_per_1k_seqs (median wall divided by N, scaled), failures.

Numbers from this table go into the response to R2.4 and R3.10, alongside the
production (Bridges-2) numbers for the full database, which are measured separately.
"""

import argparse
import csv
import statistics as st
from collections import defaultdict


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def read(path):
    rows = []
    if not path:
        return rows
    try:
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
                rows.append(r)
    except FileNotFoundError:
        pass
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--align", required=True)
    p.add_argument("--tree")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    cells = defaultdict(list)
    for r in read(args.align) + read(args.tree):
        cells[(r["stage"], r["tool"], int(r["n"]))].append(r)

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            ["stage", "tool", "n", "runs", "wall_s", "wall_s_min", "wall_s_max",
             "cpu_s", "max_rss_mb", "s_per_1k_seqs", "failures"]
        )
        for (stage, tool, n), rows in sorted(cells.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
            ok = [r for r in rows if r.get("exit") == "0"]
            fails = len(rows) - len(ok)
            if not ok:
                w.writerow([stage, tool, n, 0, "NA", "NA", "NA", "NA", "NA", "NA", fails])
                continue
            walls = [num(r["wall_s"]) for r in ok if num(r["wall_s"]) is not None]
            cpus = [
                (num(r["user_s"]) or 0) + (num(r["sys_s"]) or 0)
                for r in ok
                if num(r["user_s"]) is not None
            ]
            rss = [num(r["max_rss_kb"]) for r in ok if num(r["max_rss_kb"]) is not None]
            med_wall = st.median(walls) if walls else None
            w.writerow([
                stage, tool, n, len(ok),
                f"{med_wall:.1f}" if med_wall is not None else "NA",
                f"{min(walls):.1f}" if walls else "NA",
                f"{max(walls):.1f}" if walls else "NA",
                f"{st.median(cpus):.1f}" if cpus else "NA",
                f"{st.median(rss) / 1024:.0f}" if rss else "NA",
                f"{med_wall / n * 1000:.1f}" if med_wall is not None else "NA",
                fails,
            ])


if __name__ == "__main__":
    main()
