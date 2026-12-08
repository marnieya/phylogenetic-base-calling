#!/usr/bin/env python3
"""Recompute the paper's accuracy/call-rate summary CSVs from a set of call files,
and diff two such sets.

  summarize_metrics.py run  --real-dir D [--sim-dir D] --suffix S --metadata-dir M --out O
  summarize_metrics.py diff ORIGINAL_DIR REVISED_DIR

`run` reads <dir>/all_calls_pr_scaling<c>_precise<suffix>.txt for c in MLE, 0.001, 0.0
(suffix "" for the original files, "__REVISED" for revised_concat/) and writes, with the
same functions that make the preprint figures (scripts/roc_real_data.py,
roc_sim_data.py, plot_main_figures.py), but no plots:
  pp_sa_crossover_callrate.csv / _tidy.csv   (real)
  pp_sa_crossover_accuracy.csv / _tidy.csv   (real)
  sa_pp_1v5_coords.csv                       (real)
  sim_pp_sa_crossover.csv, sim_sa_pp_1v5_coords.csv  (sim, with --sim-dir)
--metadata-dir must hold position_masks_metadata.csv and position_regions_metadata.csv.

`diff` compares same-named CSVs cell by cell and writes <REVISED_DIR>/diff_vs_original.tsv.
"""

import argparse
import csv
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))

CONDS = {"pr_scaling=0.0": "0.0", "pr_scaling=0.001": "0.001", "pr_scaling=MLE": "MLE"}


def run(a):
    import roc_real_data as real
    import roc_sim_data as sim
    import plot_main_figures as pmf

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    name = "all_calls_pr_scaling{c}_precise" + a.suffix + ".txt"

    pos_filter = real.load_filter_metadata(os.path.join(a.metadata_dir, "position_masks_metadata.csv"))
    pos_gene, _ = real.load_gene_metadata(os.path.join(a.metadata_dir, "position_regions_metadata.csv"))
    mean_stats, mean_thr_stats = {}, {}
    for cond, c in CONDS.items():
        path = os.path.join(a.real_dir, name.format(c=c))
        print(f"reading {path}", file=sys.stderr)
        s, ts, *_ = real.read_one_condition(cond, path, pos_filter, pos_gene)
        ms, mts = real.aggregate_stats({cond: s}, {cond: ts})
        mean_stats.update(ms)
        mean_thr_stats.update(mts)
    xc = real.find_pp_sa_crossover(mean_stats, mean_thr_stats)
    real.write_crossover_csv(xc, filename=str(out / "pp_sa_crossover_callrate.csv"))
    real.write_crossover_csv_tidy(xc, filename=str(out / "pp_sa_crossover_callrate_tidy.csv"))
    xa = real.find_pp_sa_crossover_accuracy(mean_stats, mean_thr_stats)
    real.write_crossover_csv(xa, filename=str(out / "pp_sa_crossover_accuracy.csv"))
    real.write_crossover_csv_tidy(xa, filename=str(out / "pp_sa_crossover_accuracy_tidy.csv"))
    pmf.write_sa_pp_1v5_coords_csv(mean_stats, mean_thr_stats, filename=str(out / "sa_pp_1v5_coords.csv"))

    if a.sim_dir:
        stats, thr = {}, {}
        for cond, c in CONDS.items():
            path = os.path.join(a.sim_dir, name.format(c=c))
            print(f"reading {path}", file=sys.stderr)
            stats[cond], thr[cond] = sim.read_one_condition(cond, path)
        sms, smts = sim.aggregate_stats(stats, thr)
        sim.write_crossover_csv(sim.find_pp_sa_crossover(sms, smts),
                                filename=str(out / "sim_pp_sa_crossover.csv"))
        pmf.write_sim_sa_pp_1v5_coords_csv(sms, smts, filename=str(out / "sim_sa_pp_1v5_coords.csv"))


def _num(x):
    try:
        return float(x)
    except ValueError:
        return None


def diff(a):
    orig, rev = Path(a.original), Path(a.revised)
    rows = []
    for f in sorted(rev.glob("*.csv")):
        o = orig / f.name
        if not o.exists():
            rows.append([f.name, "", "", "missing in original", "", ""])
            continue
        ro, rr = list(csv.reader(open(o))), list(csv.reader(open(f)))
        if len(ro) != len(rr):
            rows.append([f.name, "", "", f"row count {len(ro)} -> {len(rr)}", "", ""])
        header = rr[0] if rr else []
        for i, (lo, lr) in enumerate(zip(ro, rr)):
            for j, (x, y) in enumerate(zip(lo, lr)):
                if x == y:
                    continue
                nx, ny = _num(x), _num(y)
                if nx is not None and ny is not None and math.isclose(nx, ny, rel_tol=1e-12, abs_tol=0):
                    continue
                delta = "" if nx is None or ny is None else repr(ny - nx)
                rows.append([f.name, i, header[j] if j < len(header) else j, x, y, delta])
    dst = rev / "diff_vs_original.tsv"
    with open(dst, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["file", "row", "column", "original", "revised", "delta"])
        w.writerows(rows)
    print(f"{len(rows)} differing cells -> {dst}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("run")
    r.add_argument("--real-dir", required=True)
    r.add_argument("--sim-dir")
    r.add_argument("--suffix", default="")
    r.add_argument("--metadata-dir", required=True)
    r.add_argument("--out", required=True)
    d = sp.add_parser("diff")
    d.add_argument("original")
    d.add_argument("revised")
    a = ap.parse_args()
    run(a) if a.cmd == "run" else diff(a)


if __name__ == "__main__":
    main()
