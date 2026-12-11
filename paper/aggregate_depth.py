#!/usr/bin/env python3
"""
Per-position depth tables for the coverage figures, from the samtools
pileups: the reads the PP calls use (depth_categories.pileup_depths). Replaces
aggregate_coverage.sh, which pasted viral-ngs' coverage_plot.txt files
(bedtools genomecov: every aligned read, both mates where a pair overlaps).

  python aggregate_depth.py {real|sim|all} <dir> [--out-dir DIR]

<dir> holds the per-Run / per-sample <id>_files/ folders:
  real: SRR*_files/<SRR>_sub<D>_piledup.txt, and <SRR>_piledup.txt for 'full'
  sim:  EPI_ISL*_files/<id>_err_<E>.simulated_<D>x_cov_piledup.txt

Writes, in --out-dir (default <dir>):
  all_depth_pileup_real.txt  Run, pos, avg_depth_<D>x ... avg_depth_full
  all_depth_pileup_sim.txt   sample_id, error_rate, pos, avg_depth_<D>x ...
the column layout of the old coverage tables, so coverage_data.py reads both.
One row per position 1..GENOME_LENGTH; a Run or (sample, error rate) missing
any of the depths is skipped, with a message.
"""

import argparse
import glob
import os
import sys

import depth_categories as dc

REAL_DEPTHS = ["20", "15", "10", "5", "4", "3", "2", "1", "0.8", "0.5", "0.2", "full"]
SIM_DEPTHS = ["5", "4", "3", "2", "1", "0.8", "0.5", "0.2"]
SIM_ERROR_RATES = ["beta0.001", "beta0.004", "beta0.007"]

REAL_OUT = "all_depth_pileup_real.txt"
SIM_OUT = "all_depth_pileup_sim.txt"


def depth_col(d):
    return "avg_depth_full" if d == "full" else f"avg_depth_{d}x"


def real_pileup(run_dir, run, d):
    name = f"{run}_piledup.txt" if d == "full" else f"{run}_sub{d}_piledup.txt"
    return os.path.join(run_dir, name)


def sim_pileup(sample_dir, sample_id, error_rate, d):
    return os.path.join(sample_dir, f"{sample_id}_err_{error_rate}.simulated_{d}x_cov_piledup.txt")


def _write_rows(out, ids, files, genome_length):
    """One line per position: the id fields, pos, then one depth per file.
    Returns the number of pileup lines whose column 4 differs from the count."""
    columns, n_col4 = [], 0
    for f in files:
        depths, n = dc.pileup_depths(f, genome_length)
        columns.append(depths)
        n_col4 += n
    prefix = "\t".join(ids)
    for i in range(genome_length):
        out.write(f"{prefix}\t{i + 1}\t" + "\t".join(str(c[i]) for c in columns) + "\n")
    return n_col4


def _aggregate(groups, id_header, depths, out_path, genome_length, what):
    """groups: [(id fields, [pileup per depth])] -> table at out_path."""
    tmp = out_path + ".tmp"
    n_written = n_skipped = n_col4 = 0
    with open(tmp, "w") as out:
        out.write("\t".join(id_header + ["pos"] + [depth_col(d) for d in depths]) + "\n")
        for ids, files in groups:
            missing = [f for f in files if not os.path.isfile(f)]
            if missing:
                print(f"{what}: missing {missing[0]}"
                      + (f" (and {len(missing) - 1} more)" if len(missing) > 1 else "")
                      + f", skipping {' '.join(ids)}", file=sys.stderr)
                n_skipped += 1
                continue
            n_col4 += _write_rows(out, ids, files, genome_length)
            n_written += 1
    os.replace(tmp, out_path)
    print(f"wrote {out_path}: {n_written} written, {n_skipped} skipped for missing pileups, "
          f"{n_col4} pileup lines whose column 4 differs from the counted reads")


def aggregate_real(reads_dir, out_path, depths=REAL_DEPTHS, genome_length=dc.GENOME_LENGTH):
    groups = []
    for run_dir in sorted(glob.glob(os.path.join(reads_dir, "SRR*_files"))):
        if not os.path.isdir(run_dir):
            continue
        run = os.path.basename(run_dir)[:-len("_files")]
        groups.append(([run], [real_pileup(run_dir, run, d) for d in depths]))
    _aggregate(groups, ["Run"], depths, out_path, genome_length, "aggregate_real")


def aggregate_sim(reads_dir, out_path, depths=SIM_DEPTHS, error_rates=SIM_ERROR_RATES,
                  genome_length=dc.GENOME_LENGTH):
    groups = []
    for sample_dir in sorted(glob.glob(os.path.join(reads_dir, "EPI_ISL*_files"))):
        if not os.path.isdir(sample_dir):
            continue
        sample_id = os.path.basename(sample_dir)[:-len("_files")]
        for e in error_rates:
            groups.append(([sample_id, e], [sim_pileup(sample_dir, sample_id, e, d) for d in depths]))
    _aggregate(groups, ["sample_id", "error_rate"], depths, out_path, genome_length, "aggregate_sim")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=["real", "sim", "all"])
    p.add_argument("dir", help="folder holding the <id>_files/ folders")
    p.add_argument("--out-dir", help="where to write the tables (default: dir)")
    p.add_argument("--real-depths", nargs="+", default=REAL_DEPTHS, metavar="D",
                   help="subsample labels, and 'full' (default: %(default)s)")
    p.add_argument("--sim-depths", nargs="+", default=SIM_DEPTHS, metavar="D")
    p.add_argument("--error-rates", nargs="+", default=SIM_ERROR_RATES, metavar="E")
    p.add_argument("--genome-length", type=int, default=dc.GENOME_LENGTH)
    a = p.parse_args()
    out_dir = a.out_dir or a.dir
    os.makedirs(out_dir, exist_ok=True)
    if a.mode in ("real", "all"):
        aggregate_real(a.dir, os.path.join(out_dir, REAL_OUT), a.real_depths, a.genome_length)
    if a.mode in ("sim", "all"):
        aggregate_sim(a.dir, os.path.join(out_dir, SIM_OUT), a.sim_depths, a.error_rates, a.genome_length)


if __name__ == "__main__":
    main()
