#!/usr/bin/env python3
"""
Per-sample depth distribution: mean and median depth, and the percentage of
sites with 0, 1, 2, 3 or >= 4 reads (depth_categories.py).

From pileups (the reads the PP calls use; runs on the server, standard library
plus numpy):
  python summarize_depth_categories.py --pileups <dir>/*_files/*_sub*_piledup.txt \
      --out <dir>/depth_categories_pileup.tsv
  One row per pileup; sample = the file name without _piledup.txt.

From aggregated depth tables (needs the plotting environment): the pileup
tables from aggregate_depth.py, or the preprint's all_coverage_plots_*.txt
(bedtools genomecov: every aligned read, both mates where a pair overlaps):
  python summarize_depth_categories.py --real all_depth_pileup_real.txt \
      --sim all_depth_pileup_sim.txt --out-dir <dir>
  -> depth_categories_real.tsv (Run, depth, ...), depth_categories_sim.tsv
     (sample_id, error_rate, depth, ...)
"""

import argparse
import csv
import os
import re

import depth_categories as dc

SUB_RE = re.compile(r"^(?P<run>.+)_sub(?P<depth>[0-9.]+)$")
SIM_RE = re.compile(r"^(?P<run>.+)_err_(?P<error_rate>.+)\.simulated_(?P<depth>[0-9.]+)x_cov$")


def parse_label(sample):
    """(run or genome, error_rate or '', depth label) from a sample label."""
    m = SIM_RE.match(sample)
    if m:
        return m["run"], m["error_rate"], m["depth"] + "x"
    m = SUB_RE.match(sample)
    if m:
        return m["run"], "", m["depth"] + "x"
    return sample, "", "full"


def _write(out_path, cols, rows):
    tmp = out_path + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([f"{r[c]:.4f}" if isinstance(r[c], float) else r[c] for c in cols])
    os.replace(tmp, out_path)
    print(f"wrote {out_path}: {len(rows)} rows")


def summary_cols(top):
    return ["n_sites", "mean_depth", "median_depth"] + [f"pct_depth_{n}" for n in dc.depth_category_names(top)]


def summarize_pileups(paths, out_path, top, genome_length):
    rows = []
    for path in sorted(paths):
        sample = os.path.basename(path)
        sample = sample[:-len("_piledup.txt")] if sample.endswith("_piledup.txt") else os.path.splitext(sample)[0]
        run, error_rate, depth = parse_label(sample)
        counts, n_col4 = dc.pileup_depth_counts(path, genome_length)
        row = {"sample": sample, "run": run, "error_rate": error_rate, "depth": depth}
        row.update(dc.summarize_counts(counts, top))
        row["lines_col4_differs"] = n_col4
        rows.append(row)
    _write(out_path, ["sample", "run", "error_rate", "depth"] + summary_cols(top) + ["lines_col4_differs"], rows)


def summarize_table(in_path, out_path, top):
    import coverage_data  # needs the plotting environment (plot_common)
    id_cols, _, rows = coverage_data.summarize_depth_categories(in_path, top=top)
    _write(out_path, id_cols + ["depth"] + summary_cols(top), rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pileups", nargs="+", metavar="PILEUP", help="mpileup files (<sample>_piledup.txt)")
    p.add_argument("--out", help="output TSV for --pileups")
    p.add_argument("--genome-length", type=int, default=dc.GENOME_LENGTH)
    p.add_argument("--real", help="aggregated real table (all_depth_pileup_real.txt)")
    p.add_argument("--sim", help="aggregated sim table (all_depth_pileup_sim.txt)")
    p.add_argument("--out-dir", help="output folder for --real/--sim")
    p.add_argument("--top", type=int, default=dc.DEPTH_CATEGORY_TOP,
                   help="last category is '>= TOP reads' (default %(default)s)")
    a = p.parse_args()
    if not (a.pileups or a.real or a.sim):
        p.error("give --pileups, or --real and/or --sim")
    if a.pileups:
        if not a.out:
            p.error("--pileups needs --out")
        summarize_pileups(a.pileups, a.out, a.top, a.genome_length)
    if a.real or a.sim:
        if not a.out_dir:
            p.error("--real/--sim need --out-dir")
        os.makedirs(a.out_dir, exist_ok=True)
        if a.real:
            summarize_table(a.real, os.path.join(a.out_dir, "depth_categories_real.tsv"), a.top)
        if a.sim:
            summarize_table(a.sim, os.path.join(a.out_dir, "depth_categories_sim.tsv"), a.top)


if __name__ == "__main__":
    main()
