import csv
import math
import os
import pickle
import random
import statistics
import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import gaussian_kde
from compare_nucleotides import compare_nucleotides

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

CONDITIONS = {
    "pr_scaling=0.0":   "all_calls_pr_scaling0.0_precise.txt",
    "pr_scaling=0.001": "all_calls_pr_scaling0.001_precise.txt",
    "pr_scaling=MLE":   "all_calls_pr_scalingMLE_precise.txt",
}

METHODS = ["SA", "PR", "LL", "PP"]

SUBSAMPLE_ORDER = ["sub0.8", "sub1", "sub3", "sub5", "sub10", "sub20", "full"]

# TEMP (2026-08-18): only plot depths 0.8/1/3/5 for now. To revert: delete this
# constant, restore each `plot_subsamples = PLOT_SUBSAMPLES_TEMP` line to what its
# trailing comment says it used to be, and restore PLOT_NROWS, PLOT_NCOLS to (2, 3).
PLOT_SUBSAMPLES_TEMP = ["sub0.8", "sub1", "sub3", "sub5"]

FILTER_VALUES = ["PASS", "mask", "caution"]

# Expressed as linear probabilities (used for display/labeling via _fmt_threshold).
# PP_val in the call files is log10(probability) as of the "_precise" file format
# (see THRESHOLDS_LOG10 below) — comparisons against PP_val must use that list, not
# this one, since deltas below ~1e-15 cannot be represented as distinct linear floats.
# Geometric grid in delta = 1-t: 1x/5x steps per decade from delta=1e-15 (the
# float64/log10 precision floor noted above) down through delta=1e-1, plus t=0.0
# kept as an explicit sentinel ("always passes" - see find_pp_sa_crossover /
# _log10_threshold). Density falls off naturally toward t=0 since only one decade
# of delta separates t=0.9 from t=0.0, vs. ten decades between t=0.999999999999999
# and t=0.99999.
THRESHOLDS = []
for _n in range(15, 0, -1):
    THRESHOLDS.append(1 - 1 * 10 ** (-_n))
    THRESHOLDS.append(1 - 5 * 10 ** (-_n))
THRESHOLDS.append(0.0)
N_THRESHOLDS = len(THRESHOLDS)


def _log10_threshold(t):
    """Precise log10(t) for a threshold expressed as t = 1 - delta, where delta may
    be far smaller than float64 can resolve near 1.0 (log1p avoids the cancellation
    that a plain math.log10(t) would suffer for t this close to 1). t == 0.0 (the
    "always passes" sentinel) maps to -inf."""
    if t <= 0.0:
        return float("-inf")
    return math.log1p(t - 1.0) / math.log(10.0)


# Log10-space equivalents of THRESHOLDS, for comparison against PP_val (which is
# already log10(probability) in the "_precise" call files). Computed via log1p so
# the extra precision the log10 storage format provides isn't thrown away by
# round-tripping through a linear float first.
THRESHOLDS_LOG10 = [_log10_threshold(t) for t in THRESHOLDS]

GENOME_LENGTH = 29903  # denominator for call_rate over all positions

SAMPLE_METADATA_PATH = "sample_sequencing_metadata.csv"  # columns: Run, CenterName, primer_scheme
FILTER_METADATA_PATH = "position_masks_metadata.csv"     # columns: pos, FILTER
GENE_METADATA_PATH   = "position_regions_metadata.csv"   # columns: pos, gene_region, gene_region_length

PLOT_NROWS, PLOT_NCOLS = 1, 4  # TEMP: was 2, 3 (restricted to 4 depths, now 1x4 strip); layout for the non-full subsamples (Plot 1)

# Subset of conditions used in plots 2 and 3 (pr_scaling=0.0 excluded)
CONDITIONS_23 = {k: v for k, v in CONDITIONS.items() if k != "pr_scaling=0.0"}

LINESTYLES  = ["-", "--", "-.", ":"]          # cycle for category values in stratified plots
CAT_MARKERS = ["o", "s", "^", "D", "v", "p"] # cycle for SA markers in stratified plots

STRUCTURAL_GENES = {"Envelope", "Membrane", "Nucleocapsid", "Spike"}
GENE_REGION_TYPES = ["structural protein genes", "nonstructural genes"]

# Condition subset for plot1c (MLE only)
CONDITIONS_1C = {"pr_scaling=MLE": CONDITIONS["pr_scaling=MLE"]}

# Replicate data (sub20 only). Same 11-column format as the main CONDITIONS files
# and living in their own subdirectory, but prefixed "all_prob_calls_" rather than
# "all_calls_". A pr_scaling=0.001 replicate file also exists there, but is
# intentionally not read/used for now. Replicates are embedded in the `sample`
# field (e.g. "SRR30176165_sub20_rep3"). See read_replicate_data().
REPLICATE_DIR = "sub20_only"
REPLICATE_CONDITIONS = {
    k: v.replace("all_calls_", "all_prob_calls_")
    for k, v in CONDITIONS.items() if k in ("pr_scaling=0.0", "pr_scaling=MLE")
}
REPLICATE_SUBSAMPLE = "sub20"

_DIFF_HIST_N_BINS = 20  # bins for gene_acc_diff_hist x-axis

CACHE_PATH = "plot_roc_cache.pkl"  # delete or use --rebuild to force a full re-read

# Separate cache for replicate data (read_replicate_data reads different files —
# sub20_only/ — from everything cached under CACHE_PATH), so iterating on the
# replicate plot doesn't require re-reading the large main condition files.
REPLICATE_CACHE_PATH = "plot_roc_replicate_cache.pkl"  # delete or use --rebuild-replicates to force re-read


# ---------------------------------------------------------------------------
# Metadata loading
# ---------------------------------------------------------------------------

def load_sample_metadata(path):
    """
    Returns {Run: {"CenterName": str, "primer_scheme": str, ...}}
    """
    metadata = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            metadata[row["Run"]] = dict(row)
    return metadata


def load_filter_metadata(path):
    """
    Returns {pos (int): filter_value (str)}.
    Positions absent from this dict are implicitly "PASS".
    """
    pos_filter = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            pos_filter[int(row["pos"])] = row["FILTER"]
    return pos_filter


def load_gene_metadata(path):
    """
    Returns
    -------
    pos_gene : {pos (int): gene_region (str)}
    gene_lengths : {gene_region (str): gene_region_length (int)}
        Constant denominators for call_rate in gene-region-stratified plots.
    """
    pos_gene = {}
    gene_lengths = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            pos_gene[int(row["pos"])] = row["gene_region"]
            gene_lengths[row["gene_region"]] = int(row["gene_region_length"])
    return pos_gene, gene_lengths


def compute_filter_lengths(pos_filter):
    """
    Derive constant position counts per FILTER value from the metadata dict.
    Used as denominators for call_rate in filter-stratified plots.

    Returns {filter_value: n_positions}
    """
    n_mask    = sum(1 for v in pos_filter.values() if v == "mask")
    n_caution = sum(1 for v in pos_filter.values() if v == "caution")
    return {
        "PASS":    GENOME_LENGTH - n_mask - n_caution,
        "mask":    n_mask,
        "caution": n_caution,
    }


# ---------------------------------------------------------------------------
# Accumulator helpers
# ---------------------------------------------------------------------------

def _new_method_acc():
    return [0.0, 0.0, 0]


def _new_threshold_acc():
    return [[0.0, 0.0, 0] for _ in range(N_THRESHOLDS)]


def _add_score(bucket, acc, cr):
    bucket[0] += acc
    bucket[1] += cr
    bucket[2] += 1


def _hist_counts(values, n_bins, vmin=0.0, vmax=1.0):
    """Count values into n_bins equal-width bins spanning (vmin, vmax]. Values ≤ vmin excluded."""
    counts = [0] * n_bins
    width = (vmax - vmin) / n_bins
    for v in values:
        if v <= vmin or v > vmax:
            continue
        i = int((v - vmin) / width)
        counts[min(i, n_bins - 1)] += 1
    return counts


# ---------------------------------------------------------------------------
# Main read loop
# ---------------------------------------------------------------------------

def read_one_condition(condition, filepath, pos_filter, pos_gene):
    """
    Read one call file, accumulating summary statistics for that condition.

    For condition == "pr_scaling=MLE", also populates nreads_stats and
    nreads_thr_stats (both None for all other conditions).

    Returns
    -------
    s, ts, fs, fts, gs, gts  — per-condition accumulators (keyed by Run):
        s   : [Run][subsample][method]       -> [acc_sum, cr_sum, n]
        ts  : [Run][subsample][t_idx]        -> [acc_sum, cr_sum, n]
        fs  : [Run][subsample][filt][method] -> [acc_sum, cr_sum, n]
        fts : [Run][subsample][filt][t_idx]  -> [acc_sum, cr_sum, n]
        gs  : [Run][subsample][gene][method] -> [acc_sum, cr_sum, n]
        gts : [Run][subsample][gene][t_idx]  -> [acc_sum, cr_sum, n]
    nreads_stats          : [subsample][n_reads_cat][method][Run] -> [acc_sum, cr_sum, n]
                            (None unless condition == "pr_scaling=MLE")
    nreads_thr_stats      : [subsample][n_reads_cat][t_idx][Run]  -> [acc_sum, cr_sum, n]
                            (None unless condition == "pr_scaling=MLE")
    gene_nreads_stats     : [subsample][gene_region][n_reads_cat][method][Run] -> [acc_sum, cr_sum, n]
                            (None unless condition == "pr_scaling=MLE")
    gene_nreads_thr_stats : [subsample][gene_region][n_reads_cat][t_idx][Run]  -> [acc_sum, cr_sum, n]
                            (None unless condition == "pr_scaling=MLE")
    """
    s   = {}; ts  = {}
    fs  = {}; fts = {}
    gs  = {}; gts = {}

    is_mle = (condition == "pr_scaling=MLE")
    nreads_stats          = {} if is_mle else None
    nreads_thr_stats      = {} if is_mle else None
    gene_nreads_stats     = {} if is_mle else None
    gene_nreads_thr_stats = {} if is_mle else None

    print(f"Reading {filepath} ...")

    with open(filepath, newline="") as f:
        reader = csv.reader(f)
        next(reader)  # skip header

        skipped = 0
        for row in reader:
            if len(row) != 11 or any(f == "" for f in row):  # TODO: remove once file corruption is resolved
                skipped += 1
                continue
            try:  # TODO: remove once file corruption is resolved
                sample   = row[0]
                pos      = int(float(row[1]))
                n_reads  = int(float(row[2]))
                gt       = row[3]
                sa       = row[4]
                pr       = row[5]
                ll       = row[6]
                pp       = row[7]
                # pr_val = float(row[8])
                # ll_val = float(row[9])
                pp_val   = float(row[10])
            except ValueError:
                skipped += 1
                continue

            parts = sample.split("_", 1)
            if len(parts) == 2:
                run, subsample = parts
            else:
                run, subsample = parts[0], "full"

            filt_val = pos_filter.get(pos, "PASS")
            gene_val = pos_gene.get(pos)

            if run not in s:
                s[run]   = {}; ts[run]  = {}
                fs[run]  = {}; fts[run] = {}
                gs[run]  = {}; gts[run] = {}
            if subsample not in s[run]:
                s[run][subsample]   = {m: _new_method_acc() for m in METHODS}
                ts[run][subsample]  = _new_threshold_acc()
                fs[run][subsample]  = {}
                fts[run][subsample] = {}
                gs[run][subsample]  = {}
                gts[run][subsample] = {}

            method_scores = {
                "SA": compare_nucleotides(sa, gt),
                "PR": compare_nucleotides(pr, gt),
                "LL": compare_nucleotides(ll, gt),
                "PP": compare_nucleotides(pp, gt),
            }

            for method in METHODS:
                acc, cr = method_scores[method]
                _add_score(s[run][subsample][method], acc, cr)

            pp_acc, pp_cr = method_scores["PP"]
            for t_idx in range(N_THRESHOLDS):
                if pp_val > THRESHOLDS_LOG10[t_idx]:
                    # thresholds descending: all subsequent also satisfied
                    _add_score(ts[run][subsample][t_idx], pp_acc, pp_cr)

            if filt_val not in fs[run][subsample]:
                fs[run][subsample][filt_val]  = {m: _new_method_acc() for m in METHODS}
                fts[run][subsample][filt_val] = _new_threshold_acc()
            for method in METHODS:
                acc, cr = method_scores[method]
                _add_score(fs[run][subsample][filt_val][method], acc, cr)
            for t_idx in range(N_THRESHOLDS):
                if pp_val > THRESHOLDS_LOG10[t_idx]:
                    _add_score(fts[run][subsample][filt_val][t_idx], pp_acc, pp_cr)

            if gene_val is not None:
                if gene_val not in gs[run][subsample]:
                    gs[run][subsample][gene_val]  = {m: _new_method_acc() for m in METHODS}
                    gts[run][subsample][gene_val] = _new_threshold_acc()
                for method in METHODS:
                    acc, cr = method_scores[method]
                    _add_score(gs[run][subsample][gene_val][method], acc, cr)
                for t_idx in range(N_THRESHOLDS):
                    if pp_val > THRESHOLDS_LOG10[t_idx]:
                        _add_score(gts[run][subsample][gene_val][t_idx], pp_acc, pp_cr)

            # n_reads accumulators (MLE only, sub0.8–sub20 only, n_reads>0, no per-run averaging)
            if is_mle and subsample != "full" and n_reads > 0:
                nr_cat = f"n_{n_reads}"
                if subsample not in nreads_stats:
                    nreads_stats[subsample]          = {}
                    nreads_thr_stats[subsample]      = {}
                    gene_nreads_stats[subsample]     = {}
                    gene_nreads_thr_stats[subsample] = {}
                if nr_cat not in nreads_stats[subsample]:
                    nreads_stats[subsample][nr_cat]     = {m: {} for m in METHODS}
                    nreads_thr_stats[subsample][nr_cat] = [{} for _ in range(N_THRESHOLDS)]
                for method in METHODS:
                    acc, cr = method_scores[method]
                    if run not in nreads_stats[subsample][nr_cat][method]:
                        nreads_stats[subsample][nr_cat][method][run] = _new_method_acc()
                    _add_score(nreads_stats[subsample][nr_cat][method][run], acc, cr)
                for t_idx in range(N_THRESHOLDS):
                    if pp_val > THRESHOLDS_LOG10[t_idx]:
                        if run not in nreads_thr_stats[subsample][nr_cat][t_idx]:
                            nreads_thr_stats[subsample][nr_cat][t_idx][run] = _new_method_acc()
                        _add_score(nreads_thr_stats[subsample][nr_cat][t_idx][run], pp_acc, pp_cr)

                # gene × n_reads accumulators
                if gene_val is not None:
                    if gene_val not in gene_nreads_stats[subsample]:
                        gene_nreads_stats[subsample][gene_val]     = {}
                        gene_nreads_thr_stats[subsample][gene_val] = {}
                    if nr_cat not in gene_nreads_stats[subsample][gene_val]:
                        gene_nreads_stats[subsample][gene_val][nr_cat]     = {m: {} for m in METHODS}
                        gene_nreads_thr_stats[subsample][gene_val][nr_cat] = [{} for _ in range(N_THRESHOLDS)]
                    for method in METHODS:
                        acc, cr = method_scores[method]
                        if run not in gene_nreads_stats[subsample][gene_val][nr_cat][method]:
                            gene_nreads_stats[subsample][gene_val][nr_cat][method][run] = _new_method_acc()
                        _add_score(gene_nreads_stats[subsample][gene_val][nr_cat][method][run], acc, cr)
                    for t_idx in range(N_THRESHOLDS):
                        if pp_val > THRESHOLDS_LOG10[t_idx]:
                            if run not in gene_nreads_thr_stats[subsample][gene_val][nr_cat][t_idx]:
                                gene_nreads_thr_stats[subsample][gene_val][nr_cat][t_idx][run] = _new_method_acc()
                            _add_score(gene_nreads_thr_stats[subsample][gene_val][nr_cat][t_idx][run], pp_acc, pp_cr)

    if skipped:
        print(f"  WARNING: skipped {skipped} malformed rows in {filepath}")

    return s, ts, fs, fts, gs, gts, nreads_stats, nreads_thr_stats, gene_nreads_stats, gene_nreads_thr_stats


# ---------------------------------------------------------------------------
# Per-position diff read (for gene_acc_diff_hist)
# ---------------------------------------------------------------------------

def read_mle_per_position_diffs(filepath, pos_gene, mle_mode_t_idx):
    """
    Second pass over the MLE file. For each (pos, run) pair, accumulates per-subsample
    accuracy and call-rate differences (PP_thresh − SA). Only positions with a known gene
    region are kept.

    Returns
    -------
    pos_run_diffs : {pos: {"gene": str, "runs": {run: [(acc_diff, cr_diff), ...]}}}
        One (acc_diff, cr_diff) tuple per subsample observation.
    """
    threshold = THRESHOLDS_LOG10[mle_mode_t_idx]
    pos_run_diffs = {}

    print(f"Reading {filepath} for per-position diffs (t_idx={mle_mode_t_idx}) ...")

    with open(filepath, newline="") as f:
        reader = csv.reader(f)
        next(reader)

        skipped = 0
        for row in reader:
            if len(row) != 11 or any(field == "" for field in row):  # TODO: remove once file corruption is resolved
                skipped += 1
                continue
            try:  # TODO: remove once file corruption is resolved
                sample = row[0]
                pos    = int(float(row[1]))
                gt     = row[3]
                sa     = row[4]
                pp     = row[7]
                pp_val = float(row[10])
            except ValueError:
                skipped += 1
                continue

            gene_val = pos_gene.get(pos)
            if gene_val is None:
                continue

            run = sample.split("_", 1)[0]

            sa_acc, sa_cr = compare_nucleotides(sa, gt)
            pp_acc, pp_cr = compare_nucleotides(pp, gt)
            pp_thresh_acc = pp_acc if pp_val > threshold else 0.0
            pp_thresh_cr  = pp_cr  if pp_val > threshold else 0.0
            acc_diff = pp_thresh_acc - sa_acc
            cr_diff  = pp_thresh_cr  - sa_cr

            if pos not in pos_run_diffs:
                pos_run_diffs[pos] = {"gene": gene_val, "runs": {}}
            pos_run_diffs[pos]["runs"].setdefault(run, []).append((acc_diff, cr_diff))

    if skipped:
        print(f"  WARNING: skipped {skipped} malformed rows in {filepath}")

    return pos_run_diffs


# ---------------------------------------------------------------------------
# Replicate data read (sub20-only replicate call files)
# ---------------------------------------------------------------------------

def read_replicate_data(pos_gene):
    """
    Reads the sub20-only replicate call files (one per condition in
    REPLICATE_CONDITIONS, living in REPLICATE_DIR, same 11-column format and
    filename as the corresponding main condition file). Replicates are embedded
    in the `sample` field, e.g. "SRR30176165_sub20_rep3" -> run="SRR30176165",
    subsample="sub20", replicate="rep3" (split on "_": first part = run, last
    part = replicate). Rows are restricted to subsample == REPLICATE_SUBSAMPLE
    and n_reads > 0.

    Returns
    -------
    gene_rep_stats     : [condition][gene][n_reads_cat]["SA"|"PP"][(run, replicate)] -> [acc_sum, cr_sum, n]
    gene_rep_thr_stats : [condition][gene][n_reads_cat][t_idx][(run, replicate)]      -> [acc_sum, cr_sum, n]
        Conditions with no file present in REPLICATE_DIR are simply absent from
        both dicts.
    """
    gene_rep_stats     = {}
    gene_rep_thr_stats = {}

    for condition, basename in REPLICATE_CONDITIONS.items():
        filepath = os.path.join(REPLICATE_DIR, basename)
        if not os.path.exists(filepath):
            print(f"read_replicate_data: {filepath} not found, skipping {condition}.")
            continue

        gs  = gene_rep_stats[condition]     = {}
        gts = gene_rep_thr_stats[condition] = {}
        print(f"Reading {filepath} for replicate data ...")

        with open(filepath, newline="") as f:
            reader = csv.reader(f)
            next(reader)  # skip header

            skipped = 0
            for row in reader:
                if len(row) != 11 or any(field == "" for field in row):  # TODO: remove once file corruption is resolved
                    skipped += 1
                    continue
                try:  # TODO: remove once file corruption is resolved
                    sample  = row[0]
                    pos     = int(float(row[1]))
                    n_reads = int(float(row[2]))
                    gt      = row[3]
                    sa      = row[4]
                    pp      = row[7]
                    pp_val  = float(row[10])
                except ValueError:
                    skipped += 1
                    continue

                parts = sample.split("_")
                if len(parts) < 3:
                    skipped += 1
                    continue
                run, subsample, replicate = parts[0], parts[1], parts[-1]
                if subsample != REPLICATE_SUBSAMPLE or n_reads <= 0:
                    continue

                gene_val = pos_gene.get(pos)
                if gene_val is None:
                    continue

                nr_cat  = f"n_{n_reads}"
                rep_key = (run, replicate)

                sa_acc, sa_cr = compare_nucleotides(sa, gt)
                pp_acc, pp_cr = compare_nucleotides(pp, gt)

                if gene_val not in gs:
                    gs[gene_val]  = {}
                    gts[gene_val] = {}
                if nr_cat not in gs[gene_val]:
                    gs[gene_val][nr_cat]  = {"SA": {}, "PP": {}}
                    gts[gene_val][nr_cat] = [{} for _ in range(N_THRESHOLDS)]

                bucket = gs[gene_val][nr_cat]
                if rep_key not in bucket["SA"]:
                    bucket["SA"][rep_key] = _new_method_acc()
                _add_score(bucket["SA"][rep_key], sa_acc, sa_cr)
                if rep_key not in bucket["PP"]:
                    bucket["PP"][rep_key] = _new_method_acc()
                _add_score(bucket["PP"][rep_key], pp_acc, pp_cr)

                thr_list = gts[gene_val][nr_cat]
                for t_idx in range(N_THRESHOLDS):
                    if pp_val > THRESHOLDS_LOG10[t_idx]:
                        if rep_key not in thr_list[t_idx]:
                            thr_list[t_idx][rep_key] = _new_method_acc()
                        _add_score(thr_list[t_idx][rep_key], pp_acc, pp_cr)

        if skipped:
            print(f"  WARNING: skipped {skipped} malformed rows in {filepath}")

    return gene_rep_stats, gene_rep_thr_stats


# ---------------------------------------------------------------------------
# Aggregation helpers
# ---------------------------------------------------------------------------

def _safe_mean(values):
    return sum(values) / len(values) if values else float("nan")


def _agg_methods(stats_cond, run_subset, subsample, denom):
    """
    Compute per-method (mean_acc, mean_cr) averaged over run_subset for one subsample.
    call_rate = cr_sum / denom  (constant denominator).
    Returns {method: (mean_acc, mean_cr)}.
    """
    result = {}
    for method in METHODS:
        run_accs, run_crs = [], []
        for run in run_subset:
            if run not in stats_cond or subsample not in stats_cond[run]:
                continue
            acc_sum, cr_sum, n = stats_cond[run][subsample][method]
            if n > 0:
                run_accs.append(acc_sum / cr_sum if cr_sum > 0 else float("nan"))
                run_crs.append(cr_sum / denom)
        result[method] = (_safe_mean(run_accs), _safe_mean(run_crs))
    return result


def _agg_thresholds(threshold_stats_cond, run_subset, subsample, denom):
    """
    Compute per-threshold (mean_acc, mean_cr) averaged over run_subset for one subsample.
    call_rate = n_passing / denom  (constant denominator).
    Returns {t_idx: (mean_acc, mean_cr)}.
    """
    result = {}
    for t_idx in range(N_THRESHOLDS):
        run_accs, run_crs = [], []
        for run in run_subset:
            if run not in threshold_stats_cond or subsample not in threshold_stats_cond[run]:
                continue
            acc_sum, cr_sum, n_passing = threshold_stats_cond[run][subsample][t_idx]
            run_crs.append(n_passing / denom)
            if n_passing > 0:
                run_accs.append(acc_sum / n_passing)
        result[t_idx] = (_safe_mean(run_accs), _safe_mean(run_crs))
    return result


def _aggregate_for_run_subset(stats_cond, threshold_stats_cond, run_subset, denom=GENOME_LENGTH):
    """
    Aggregate base and threshold stats for a given run subset and single condition.

    Returns
    -------
    mean_s  : {subsample: {method: (mean_acc, mean_cr)}}
    mean_ts : {subsample: {t_idx:  (mean_acc, mean_cr)}}
    """
    mean_s  = {}
    mean_ts = {}
    for subsample in SUBSAMPLE_ORDER:
        mean_s[subsample]  = _agg_methods(stats_cond, run_subset, subsample, denom)
        mean_ts[subsample] = _agg_thresholds(threshold_stats_cond, run_subset, subsample, denom)
    return mean_s, mean_ts


# ---------------------------------------------------------------------------
# Aggregation: all runs
# ---------------------------------------------------------------------------

def aggregate_stats(stats, threshold_stats):
    """
    [condition][subsample][method]  -> (mean_acc, mean_cr)
    [condition][subsample][t_idx]   -> (mean_acc, mean_cr)
    """
    mean_stats     = {}
    mean_thr_stats = {}
    for condition in stats:
        all_runs = set(stats[condition].keys())
        mean_stats[condition], mean_thr_stats[condition] = _aggregate_for_run_subset(
            stats[condition], threshold_stats[condition], all_runs
        )
    return mean_stats, mean_thr_stats


def aggregate_filter_stats(filter_stats, filter_thr_stats, filter_lengths):
    """
    [condition][subsample][filter_value][method]  -> (mean_acc, mean_cr)
    [condition][subsample][filter_value][t_idx]   -> (mean_acc, mean_cr)
    call_rate denominator = filter_lengths[filter_value].
    """
    mean_fs  = {c: {s: {} for s in SUBSAMPLE_ORDER} for c in filter_stats}
    mean_fts = {c: {s: {} for s in SUBSAMPLE_ORDER} for c in filter_stats}

    for condition in filter_stats:
        for subsample in SUBSAMPLE_ORDER:
            for filt_val in FILTER_VALUES:
                denom = filter_lengths.get(filt_val, 1)

                for method in METHODS:
                    run_accs, run_crs = [], []
                    for run, sub_dict in filter_stats[condition].items():
                        if subsample not in sub_dict or filt_val not in sub_dict[subsample]:
                            continue
                        acc_sum, cr_sum, n = sub_dict[subsample][filt_val][method]
                        if n > 0:
                            run_accs.append(acc_sum / cr_sum if cr_sum > 0 else float("nan"))
                            run_crs.append(cr_sum / denom)
                    mean_fs[condition][subsample][filt_val] = mean_fs[condition][subsample].get(filt_val, {})
                    mean_fs[condition][subsample][filt_val][method] = (
                        _safe_mean(run_accs), _safe_mean(run_crs)
                    )

                for t_idx in range(N_THRESHOLDS):
                    run_accs, run_crs = [], []
                    for run, sub_dict in filter_thr_stats[condition].items():
                        if subsample not in sub_dict or filt_val not in sub_dict[subsample]:
                            continue
                        acc_sum, cr_sum, n_passing = sub_dict[subsample][filt_val][t_idx]
                        run_crs.append(n_passing / denom)
                        if n_passing > 0:
                            run_accs.append(acc_sum / n_passing)
                    mean_fts[condition][subsample][filt_val] = mean_fts[condition][subsample].get(filt_val, {})
                    mean_fts[condition][subsample][filt_val][t_idx] = (
                        _safe_mean(run_accs), _safe_mean(run_crs)
                    )

    return mean_fs, mean_fts


def aggregate_gene_stats(gene_stats, gene_thr_stats, gene_lengths):
    """
    [condition][subsample][gene_region][method]  -> (mean_acc, mean_cr)
    [condition][subsample][gene_region][t_idx]   -> (mean_acc, mean_cr)
    call_rate denominator = gene_lengths[gene_region].
    Also returns sorted list of all gene region labels found in the data.
    """
    all_genes = sorted({
        gene
        for condition in gene_stats
        for run_dict in gene_stats[condition].values()
        for sub_dict in run_dict.values()
        for gene in sub_dict.keys()
    })

    mean_gs  = {c: {s: {} for s in SUBSAMPLE_ORDER} for c in gene_stats}
    mean_gts = {c: {s: {} for s in SUBSAMPLE_ORDER} for c in gene_stats}

    for condition in gene_stats:
        for subsample in SUBSAMPLE_ORDER:
            for gene in all_genes:
                denom = gene_lengths.get(gene, 1)

                for method in METHODS:
                    run_accs, run_crs = [], []
                    for run, sub_dict in gene_stats[condition].items():
                        if subsample not in sub_dict or gene not in sub_dict[subsample]:
                            continue
                        acc_sum, cr_sum, n = sub_dict[subsample][gene][method]
                        if n > 0:
                            run_accs.append(acc_sum / cr_sum if cr_sum > 0 else float("nan"))
                            run_crs.append(cr_sum / denom)
                    mean_gs[condition][subsample][gene] = mean_gs[condition][subsample].get(gene, {})
                    mean_gs[condition][subsample][gene][method] = (
                        _safe_mean(run_accs), _safe_mean(run_crs)
                    )

                for t_idx in range(N_THRESHOLDS):
                    run_accs, run_crs = [], []
                    for run, sub_dict in gene_thr_stats[condition].items():
                        if subsample not in sub_dict or gene not in sub_dict[subsample]:
                            continue
                        acc_sum, cr_sum, n_passing = sub_dict[subsample][gene][t_idx]
                        run_crs.append(n_passing / denom)
                        if n_passing > 0:
                            run_accs.append(acc_sum / n_passing)
                    mean_gts[condition][subsample][gene] = mean_gts[condition][subsample].get(gene, {})
                    mean_gts[condition][subsample][gene][t_idx] = (
                        _safe_mean(run_accs), _safe_mean(run_crs)
                    )

    return mean_gs, mean_gts, all_genes


# ---------------------------------------------------------------------------
# Shared figure-drawing helper (3 cols × 2 rows, one panel per subsample)
# ---------------------------------------------------------------------------

_THRESHOLD_POINT_STRIDE = 4  # overlay one diamond every this many threshold indices


def _fmt_threshold(t):
    """Format a threshold value for diamond labels (same convention as plot_roc_simulated.py).
    delta < 0.001 → '1-Xe-Y' notation; otherwise plain '{t:g}'."""
    delta = 1.0 - t
    if delta < 0.001:
        s = f"{delta:.2e}"
        coeff, exp = s.split("e")
        coeff = coeff.rstrip("0").rstrip(".")
        return f"1-{coeff}e{int(exp)}"
    return f"{t:g}"


def _fmt_subsample(s):
    """Format a subsample key for panel titles: 'sub1' → 'mean depth = 1x'."""
    return f"mean depth = {s[3:]}x"


def _lerp_to_black(color, fraction):
    """Interpolate an RGB color toward black. fraction=0 → color, fraction=1 → black."""
    r, g, b = color[:3]
    t = 1.0 - fraction
    return (r * t, g * t, b * t)


def _make_figure(mean_s, mean_ts, title, filename,
                 show_sa=True,
                 show_pr_ll=False,
                 pr_ll_condition=None,
                 show_threshold_points=False,
                 threshold_point_stride=_THRESHOLD_POINT_STRIDE,
                 show_curve_line=True,
                 subsample_crossover=None,
                 conditions=None,
                 fmt_panel_titles=False,
                 w_pad=None,
                 xlim=None,
                 share_ylim=False):
    """
    Draw and save a 3-col × 2-row accuracy vs call-rate figure.

    Parameters
    ----------
    mean_s              : {condition: {subsample: {method: (mean_acc, mean_cr)}}}
    mean_ts             : {condition: {subsample: {t_idx:  (mean_acc, mean_cr)}}}
    show_sa             : plot SA as a single condition-independent black point.
    show_pr_ll          : plot PR (square) and LL (triangle) as single points. PR/LL do
                          not vary across pr_scaling conditions, so these are drawn once
                          per panel (not once per PP condition).
    pr_ll_condition     : which condition's PR/LL values to read (coloured black,
                          condition-independent reference points). Defaults to the first
                          of the active `conditions` if not set.
    show_threshold_points : overlay diamond markers on each PP curve at every
                          threshold_point_stride-th threshold, filled with a gradient
                          from condition color (high threshold) to black (low threshold).
    threshold_point_stride : stride for show_threshold_points (default: module constant
                          _THRESHOLD_POINT_STRIDE). Pass 1 to mark every threshold.
    show_curve_line      : draw the connecting line through the PP curve points. If False,
                          only the show_threshold_points markers appear (no line), and a
                          proxy legend entry (flat condition color) is added in its place.
    subsample_crossover : {subsample: (t_idx, thr_val)} — if provided, overrides
                          show_threshold_points to place a single labeled diamond per
                          panel at the subsample-specific crossover threshold.
    conditions          : dict of conditions to plot (default: all CONDITIONS). Colors
                          are always assigned by position in the full CONDITIONS dict so
                          they stay consistent across plots.
    """
    lw  = 1.5
    sc  = 60
    dia = 40
    lfs = 8
    lms = 6
    active_conditions = conditions if conditions is not None else CONDITIONS
    plot_subsamples = PLOT_SUBSAMPLES_TEMP  # TEMP: was [s for s in SUBSAMPLE_ORDER if s != "full"]
    # Assign colors by position in the full CONDITIONS dict for cross-plot consistency
    all_condition_colors = {
        cond: col for cond, col in zip(CONDITIONS.keys(), cm.tab10.colors[:len(CONDITIONS)])
    }
    condition_colors = {c: all_condition_colors[c] for c in active_conditions}
    first_cond = next(iter(active_conditions))

    fig, axes = plt.subplots(
        PLOT_NROWS, PLOT_NCOLS,
        figsize=(4.6 * PLOT_NCOLS, 4 * PLOT_NROWS),
        sharey=False,
    )
    axes_flat = axes.flatten()

    for ax, subsample in zip(axes_flat, plot_subsamples):
        # SA: single condition-independent point
        if show_sa:
            sa_acc, sa_cr = mean_s[first_cond][subsample].get("SA", (float("nan"), float("nan")))
            ax.scatter(sa_cr, sa_acc, color="black", marker="o", s=sc, zorder=5, label="SA")

        for condition, color in condition_colors.items():
            # PP threshold curve
            curve_cr, curve_acc = [], []
            for t_idx in range(N_THRESHOLDS):
                acc, cr = mean_ts[condition][subsample].get(t_idx, (float("nan"), float("nan")))
                curve_cr.append(cr)
                curve_acc.append(acc)
            if show_curve_line:
                ax.plot(curve_cr, curve_acc, color=color, linewidth=lw, label=f"PP ({condition})")
            else:
                # No connecting line — proxy legend entry in the condition's flat color.
                ax.scatter(float("nan"), float("nan"), color=color, marker="D", s=dia,
                           label=f"PP ({condition})")

            # Threshold overlay points (diamonds, gradient condition color → black)
            if subsample_crossover is not None:
                crossover_entry = subsample_crossover.get(subsample)
                if crossover_entry is not None:
                    t_idx, thr_val = crossover_entry
                    acc, cr = mean_ts[condition][subsample].get(t_idx, (float("nan"), float("nan")))
                    ax.scatter(cr, acc, color=color, marker="D", s=dia * 1.5, zorder=6)
                    if acc == acc and cr == cr:
                        ax.annotate(
                            _fmt_threshold(thr_val),
                            xy=(cr, acc),
                            xytext=(-4, -8),
                            textcoords="offset points",
                            fontsize=lfs,
                            color=color,
                            ha="right",
                            va="top",
                        )
            elif show_threshold_points:
                for t_idx in range(0, N_THRESHOLDS, threshold_point_stride):
                    acc, cr = mean_ts[condition][subsample].get(t_idx, (float("nan"), float("nan")))
                    fraction = 1 - t_idx / (N_THRESHOLDS - 1)
                    pt_color = _lerp_to_black(color, fraction)
                    ax.scatter(cr, acc, color=pt_color, marker="D", s=dia, zorder=6)

        # Proxy legend entries for threshold diamonds (added once per panel; deduped by label)
        if subsample_crossover is not None:
            ax.scatter(float("nan"), float("nan"), color=(0.6, 0.6, 0.6), marker="D",
                       s=dia * 1.5, label="PP crossover threshold")
        elif show_threshold_points:
            ax.scatter(float("nan"), float("nan"), color=(0.6, 0.6, 0.6), marker="D", s=dia,
                       label="PP threshold (low, condition color)")
            ax.scatter(float("nan"), float("nan"), color="black", marker="D", s=dia,
                       label="PP threshold (high, black)")

        # PR and LL single points — do not vary across pr_scaling conditions, so
        # drawn once per panel from one representative condition.
        if show_pr_ll:
            pr_ll_cond = pr_ll_condition if pr_ll_condition is not None else first_cond
            pr_acc, pr_cr = mean_s[pr_ll_cond][subsample].get("PR", (float("nan"), float("nan")))
            ll_acc, ll_cr = mean_s[pr_ll_cond][subsample].get("LL", (float("nan"), float("nan")))
            ax.scatter(pr_cr, pr_acc, color="black", marker="s", s=int(sc * 0.83), zorder=5,
                       label="PR")
            ax.scatter(ll_cr, ll_acc, color="black", marker="^", s=int(sc * 0.83), zorder=5,
                       label="LL")

        ax.set_title(_fmt_subsample(subsample) if fmt_panel_titles else subsample,
                     fontsize=lfs + 1)
        ax.set_xlabel("Mean call rate", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)
        ax.ticklabel_format(useOffset=False)
        # ax.grid(True, linestyle="--", alpha=0.4)

    # y-label on left column only (axes is 1-D when PLOT_NROWS == 1)
    for row_ax in (axes[:, 0] if axes.ndim == 2 else [axes_flat[0]]):
        row_ax.set_ylabel("Mean accuracy", fontsize=lfs)

    n_active = len(plot_subsamples)
    if xlim is not None:
        for ax in axes_flat[:n_active]:
            ax.set_xlim(*xlim)
    if share_ylim:
        all_ylims = [axes_flat[i].get_ylim() for i in range(n_active)]
        global_ymin = min(y[0] for y in all_ylims)
        global_ymax = max(y[1] for y in all_ylims)
        for ax in axes_flat[:n_active]:
            ax.set_ylim(global_ymin, global_ymax)

    handles, labels = axes_flat[-1].get_legend_handles_labels()
    by_label = dict(zip(labels, handles))

    # fig.suptitle(title, y=1.02)
    tl_kwargs = {"w_pad": w_pad} if w_pad is not None else {}
    fig.tight_layout(**tl_kwargs)
    fig.subplots_adjust(right=0.78)
    fig.legend(by_label.values(), by_label.keys(),
               loc="center left", bbox_to_anchor=(0.79, 0.5), fontsize=lfs)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Plot 1 — All positions, all runs
# ---------------------------------------------------------------------------

def all_curves(mean_stats, mean_thr_stats):
    """PP curves excluding pr_scaling=0.001 + PR/LL from pr_scaling=0.0 (black) + SA."""
    conditions = {k: v for k, v in CONDITIONS.items() if k != "pr_scaling=0.001"}
    _make_figure(
        mean_stats, mean_thr_stats,
        title="Accuracy vs call rate by subsample level (PP threshold sweep)",
        filename="all_curves.pdf",
        show_pr_ll=True,
        pr_ll_condition="pr_scaling=0.0",
        conditions=conditions,
    )


def pp_conditions(mean_stats, mean_thr_stats):
    """PP threshold curves, one panel per subsample. Conditions: pr_scaling=0.0 and MLE only.
    pr_scaling=MLE: labeled diamonds at most stringent, 0.99999, 0.0.
    pr_scaling=0.0: single labeled diamond at most stringent threshold only."""
    lw  = 1.5
    sc  = 60
    lfs = 8
    lms = 6
    # pr_scaling=0.001 excluded
    active_conditions = {k: v for k, v in CONDITIONS.items() if k != "pr_scaling=0.001"}
    all_condition_colors = {
        cond: col for cond, col in zip(CONDITIONS.keys(), cm.tab10.colors[:len(CONDITIONS)])
    }
    condition_colors = {c: all_condition_colors[c] for c in active_conditions}

    plot_subsamples = PLOT_SUBSAMPLES_TEMP  # TEMP: was [s for s in SUBSAMPLE_ORDER if s != "full"]

    # Threshold indices per condition.
    # pr_scaling=MLE: most stringent (0), 0.99999, 0.0 (least stringent).
    # pr_scaling=0.0: most stringent only (0).
    _mle_99999_idx = THRESHOLDS.index(0.99999)
    _mle_least_idx = N_THRESHOLDS - 1
    thr_indices_by_cond = {
        "pr_scaling=MLE": [0, _mle_99999_idx, _mle_least_idx],
        "pr_scaling=0.0": [0],
    }
    # Per-index annotation offset (xo, yo, ha, va) for pr_scaling=MLE
    _mle_offsets = {
        0:               ( 4, -8, "left",  "top"),    # most stringent: down-right
        _mle_99999_idx:  (-4, -8, "right", "top"),    # 0.99999: down-left
        _mle_least_idx:  ( 4, -8, "left",  "top"),    # least stringent: down-right
    }

    fig, axes = plt.subplots(
        PLOT_NROWS, PLOT_NCOLS,
        figsize=(4.6 * PLOT_NCOLS, 4 * PLOT_NROWS),
        sharey=False,
    )
    axes_flat = axes.flatten()

    for ax, subsample in zip(axes_flat, plot_subsamples):
        for condition, color in condition_colors.items():
            curve_cr, curve_acc = [], []
            for t_idx in range(N_THRESHOLDS):
                acc, cr = mean_thr_stats[condition][subsample].get(
                    t_idx, (float("nan"), float("nan"))
                )
                curve_cr.append(cr)
                curve_acc.append(acc)
            ax.plot(curve_cr, curve_acc, color=color, linewidth=lw)

            for ti in thr_indices_by_cond.get(condition, []):
                m_acc, m_cr = mean_thr_stats[condition][subsample].get(
                    ti, (float("nan"), float("nan"))
                )
                ax.scatter([m_cr], [m_acc], color=color, marker="D", s=sc, zorder=6)
                if m_acc == m_acc and m_cr == m_cr:
                    if condition == "pr_scaling=MLE":
                        xo, yo, ha, va = _mle_offsets[ti]
                    else:
                        # pr_scaling=0.0, index 0: move left
                        xo, yo, ha, va = -4, 4, "right", "bottom"
                    ax.annotate(
                        _fmt_threshold(THRESHOLDS[ti]),
                        xy=(m_cr, m_acc),
                        xytext=(xo, yo),
                        textcoords="offset points",
                        fontsize=lfs,
                        color=color,
                        ha=ha,
                        va=va,
                    )

        ax.set_title(_fmt_subsample(subsample), fontsize=lfs + 1)
        ax.set_xlabel("Mean call rate", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)
        ax.ticklabel_format(useOffset=False)

    for row_ax in (axes[:, 0] if axes.ndim == 2 else [axes_flat[0]]):
        row_ax.set_ylabel("Mean accuracy", fontsize=lfs)

    # Shared x limits: 0 to 1 with a little space
    for ax in axes_flat:
        ax.set_xlim(0, 1.05)

    # Shared y limits: auto from data, uniform across all panels
    all_ylims = [ax.get_ylim() for ax in axes_flat]
    global_ymin = min(y[0] for y in all_ylims)
    global_ymax = max(y[1] for y in all_ylims)
    for ax in axes_flat:
        ax.set_ylim(global_ymin, global_ymax)

    legend_handles = [
        Line2D([0], [0], color=condition_colors[c], linewidth=lw, label=f"PP {c}")
        for c in active_conditions
    ]
    legend_handles.append(
        Line2D([0], [0], marker="D", color="w", markerfacecolor="gray",
               markersize=lms, label="PP threshold")
    )

    filename = "pp_conditions.pdf"
    # fig.suptitle(...)
    fig.tight_layout(w_pad=2.0)
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


_SA_PP_MARKERS = ["o", "s"]      # SA marker shape by position within each panel's subsample pair
_SA_PP_LINESTYLES = ["-", "--"]  # PP line style by position within each panel's subsample pair
_PP_MARKER = "D"                 # PP threshold points always diamonds, matching _make_figure's convention

# Per-panel width (inches) implied by sa_pp's original sizing: total width
# 4.6*PLOT_NCOLS*0.8 spread over 2 panel-columns at wspace=0.64 works out to
# ~5.58in/panel via matplotlib's axes_width = total/(ncols + (ncols-1)*wspace).
# _draw_sa_pp_figure derives fig_width from this same constant so every member
# of the sa_pp family keeps identically-sized panels regardless of panel count.
_SA_PP_PANEL_WIDTH = (4.6 * PLOT_NCOLS * 0.8) / (2 + 0.64)


# Fixed real-world (inch) size for the sa_pp-family gradient bars, so they
# render identically small regardless of the enclosing figure's own size —
# this is what lets sa_pp_1v5.pdf (4in tall) and sim_sa_pp_1v5.pdf (~9.5in
# tall, two stacked error_rate blocks) end up with matching gradient bars
# despite their very different overall figure heights.
_GRADIENT_BAR_WIDTH_IN  = 0.22
_GRADIENT_BAR_HEIGHT_IN = 0.55
_GRADIENT_BAR_GAP_IN    = 0.25


def _draw_pp_gradient_bars(make_axes, condition_colors, x0, y_top, bar_w, bar_h, gap, lfs):
    """Draw one vertical gradient colorbar-style strip per condition, stacked
    downward from y_top: top = condition color (least stringent PP
    threshold, i.e. threshold=0), bottom = black (most stringent, i.e.
    threshold=THRESHOLDS[0]) — the same color-to-black gradient already used
    for the PP threshold points themselves, so each condition's bar
    auto-matches its curve/point color rather than needing a hand-labeled
    "low"/"high" proxy legend entry. Tick labels give the actual threshold
    values via _fmt_threshold, not a "least/most stringent" description.
    `make_axes(rect)` creates each bar's Axes — pass fig.add_axes for a
    figure-level placement (rect in figure fractions) or ax.inset_axes for a
    placement anchored to one panel (rect in axes fractions) — so this one
    drawing routine serves both the shared-legend and per-panel-legend cases
    in _draw_sa_pp_figure. bar_w/bar_h/gap are already-converted fractions
    (see _place_pp_gradient_bars, which computes them from the fixed inch
    sizes above)."""
    top_label = f"threshold = {_fmt_threshold(THRESHOLDS[-1])}"
    bottom_label = f"threshold = {_fmt_threshold(THRESHOLDS[0])}"
    y = y_top
    for condition, color in condition_colors.items():
        cax = make_axes([x0, y - bar_h, bar_w, bar_h])
        cmap = LinearSegmentedColormap.from_list(f"{condition}_pp_grad", [color, "black"])
        gradient = np.linspace(0, 1, 256).reshape(-1, 1)
        cax.imshow(gradient, aspect="auto", cmap=cmap, origin="upper")
        cax.set_xticks([])
        cax.yaxis.tick_right()
        cax.set_yticks([0, 255])
        cax.set_yticklabels([top_label, bottom_label], fontsize=max(lfs - 3, 5))
        cax.set_title(condition, fontsize=max(lfs - 2, 6), pad=3)
        y -= bar_h + gap
    return y


def _place_pp_gradient_bars(fig, legend, condition_colors, lfs, panel_axes, ref_ax=None):
    """Draw the sa_pp-family gradient bars (see _draw_pp_gradient_bars),
    horizontally left-aligned to `legend`'s left edge, vertically centered on
    the midpoint of the topmost panel as a whole. `panel_axes` is the
    sequence of Axes making up that one panel — for sa_pp/sa_pp_1v5 that's
    (ax_top, ax_bottom), the two halves of the broken y-axis, whose *union*
    bounding box is what "the panel" means (centering on ax_top alone would
    land the gradient a full half-panel too high, at the midpoint of just the
    top half); for sim_sa_pp_1v5, which has no break, it's a single-element
    sequence containing that one unbroken axis. Rather than positioned
    relative to the legend's own height, which made the offset hard to
    predict since it moved whenever the legend's entry count changed. Bar
    size is fixed in real inches (_GRADIENT_BAR_*_IN) and converted to the
    target's own fraction units using its actual rendered size, so the bars
    come out the same absolute size whether anchored to the whole figure
    (ref_ax=None) or to one panel Axes (ref_ax=that panel) — and the same
    absolute size across sa_pp_1v5.pdf and sim_sa_pp_1v5.pdf despite their
    different overall figure heights."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend_bbox_px = legend.get_window_extent(renderer)
    panel_bboxes_px = [ax.get_window_extent(renderer) for ax in panel_axes]
    panel_y0_px = min(b.y0 for b in panel_bboxes_px)
    panel_y1_px = max(b.y1 for b in panel_bboxes_px)
    panel_y_center_px = (panel_y0_px + panel_y1_px) / 2

    if ref_ax is None:
        fig_bbox_px = fig.get_window_extent(renderer)
        ref_w_in = fig_bbox_px.width / fig.dpi
        ref_h_in = fig_bbox_px.height / fig.dpi
        legend_bbox = legend_bbox_px.transformed(fig.transFigure.inverted())
        y_center = fig.transFigure.inverted().transform((0, panel_y_center_px))[1]
        make_axes = fig.add_axes
    else:
        ax_bbox_px = ref_ax.get_window_extent(renderer)
        ref_w_in = ax_bbox_px.width / fig.dpi
        ref_h_in = ax_bbox_px.height / fig.dpi
        legend_bbox = legend_bbox_px.transformed(ref_ax.transAxes.inverted())
        y_center = ref_ax.transAxes.inverted().transform((0, panel_y_center_px))[1]
        make_axes = ref_ax.inset_axes

    bar_w = _GRADIENT_BAR_WIDTH_IN / ref_w_in
    bar_h = _GRADIENT_BAR_HEIGHT_IN / ref_h_in
    gap = _GRADIENT_BAR_GAP_IN / ref_h_in

    n_bars = len(condition_colors)
    block_height = n_bars * bar_h + (n_bars - 1) * gap
    y_top = y_center + block_height / 2

    _draw_pp_gradient_bars(make_axes, condition_colors,
                            x0=legend_bbox.x0, y_top=y_top,
                            bar_w=bar_w, bar_h=bar_h, gap=gap, lfs=lfs)


def _find_ylim_break(values, pad_frac=0.08, min_gap_frac=0.15, break_buffer_frac=0.2):
    """Find the largest gap in a list of y-values and return
    ((bottom_lo, bottom_hi), (top_lo, top_hi)) for a broken y-axis, or None if
    no gap is large enough (>= min_gap_frac of the full value range) to be worth
    breaking on."""
    vals = sorted(v for v in values if v == v)  # drop NaN
    if len(vals) < 2:
        return None
    total_range = vals[-1] - vals[0]
    if total_range <= 0:
        return None
    gap, idx = max((vals[i + 1] - vals[i], i) for i in range(len(vals) - 1))
    if gap / total_range < min_gap_frac:
        return None
    low_max, high_min = vals[idx], vals[idx + 1]
    bottom_pad = max((low_max - vals[0]) * pad_frac, gap * 0.05)
    top_pad = max((vals[-1] - high_min) * pad_frac, gap * 0.05)
    break_buffer = gap * break_buffer_frac
    return ((vals[0] - bottom_pad, low_max + break_buffer),
            (high_min - break_buffer, vals[-1] + top_pad))


def _find_ylim_by_group(bottom_values, top_values, pad_frac=0.03, break_buffer_frac=0.08):
    """Like _find_ylim_break, but the bottom/top split is given directly (e.g. by
    condition/method identity) rather than auto-detected from the largest gap —
    guarantees every bottom_values point lands in the bottom half and every
    top_values point lands in the top half, regardless of how close the two
    groups' ranges get. Returns None if the groups overlap (bottom's max >=
    top's min), since no clean break exists between them."""
    bottom_vals = sorted(v for v in bottom_values if v == v)
    top_vals = sorted(v for v in top_values if v == v)
    if not bottom_vals or not top_vals:
        return None
    bottom_min, bottom_max = bottom_vals[0], bottom_vals[-1]
    top_min, top_max = top_vals[0], top_vals[-1]
    if bottom_max >= top_min:
        return None
    gap = top_min - bottom_max
    bottom_pad = max((bottom_max - bottom_min) * pad_frac, gap * 0.05)
    top_pad = max((top_max - top_min) * pad_frac, gap * 0.05)
    break_buffer = gap * break_buffer_frac
    return ((bottom_min - bottom_pad, bottom_max + break_buffer),
            (top_min - break_buffer, top_max + top_pad))


def _draw_sa_pp_figure(mean_stats, mean_thr_stats, panel_groups, filename, wspace=0.64):
    """Shared drawing routine for the sa_pp family (sa_pp, sa_pp_1v5): SA + PP
    curves excluding pr_scaling=0.001, no PR/LL. One broken-y-axis panel per
    subsample group in panel_groups (each group holds 1+ subsamples sharing
    that panel). All panels share one identity-based break (SA +
    PP(pr_scaling=MLE) always top, PP(pr_scaling=0.0) always bottom — see
    _find_ylim_by_group) rather than an auto-detected gap, so the grouping is
    guaranteed even where one panel's clusters sit closer together than
    another's. Equal top/bottom height.
    Every threshold plotted as a point, gradient condition color (least
    stringent) → black (most stringent), threaded together by a connecting
    line in the condition's base color (plain line, not gradient — the
    gradient lives on the points) — the line makes the curve shape legible at
    a glance, while the diamonds still mark each individual threshold's exact
    position. SA gets its own color (tab10 index 1, otherwise unused here
    since pr_scaling=0.001 is excluded). The legend's PP entries are a
    zero-length line+diamond proxy in the condition's color (so the swatch
    shows both the line and the marker at once), and SA's legend entry is its
    circle (or circle/square by subsample position, with matching solid/dashed
    PP line style, in the multi-subsample case below). Rather than a
    hand-labeled "PP threshold (low/high)" proxy legend entry, each condition
    gets its own vertical gradient colorbar-style strip (_draw_pp_gradient_bars,
    placed via _place_pp_gradient_bars), left-aligned under the SA/PP legend
    but vertically centered on the topmost panel's midpoint rather than tied
    to the legend's own height, labeled with the actual threshold values (via
    _fmt_threshold) rather than "least/most stringent" text, and colored to
    match that condition's points (top = condition color/threshold=0, bottom =
    black/most stringent threshold).
    Figure width is panel count × _SA_PP_PANEL_WIDTH (plus wspace gaps), so
    panels stay the same absolute size regardless of how many are drawn.

    Two legend/marker modes, chosen automatically from panel_groups:
    - Multi-subsample panels (e.g. sa_pp's sub0.8+sub1, sub3+sub5): SA marker
      shape and PP line style distinguish the subsamples sharing a panel by
      position (circle/solid = first, square/dashed = second, cycling via
      _SA_PP_MARKERS/_SA_PP_LINESTYLES) — needed because both subsamples'
      SA points and PP curves would otherwise be visually identical within
      that panel (PP diamonds stay gradient-colored regardless of subsample).
      Each panel gets its own legend plus its own gradient bars, since the
      shape/style-to-subsample mapping isn't the same across panels
      (subsample sets need not match).
    - One-subsample-per-panel (e.g. sa_pp_1v5's sub1 | sub5): no
      subsample-distinguishing marker/style is needed since each panel only
      has one subsample to show, so all panels use the same fixed
      marker/style and produce identical legend entries — one shared
      figure-level legend (and one shared set of gradient bars below it) is
      used instead of a duplicate per panel, which is also what lets these
      figures be narrower than the multi-subsample case."""
    conditions = {k: v for k, v in CONDITIONS.items() if k != "pr_scaling=0.001"}
    all_condition_colors = {
        cond: col for cond, col in zip(CONDITIONS.keys(), cm.tab10.colors[:len(CONDITIONS)])
    }
    condition_colors = {c: all_condition_colors[c] for c in conditions}
    first_cond = next(iter(conditions))
    sa_color = cm.tab10.colors[1]  # unused by any plotted condition here

    sc, dia, lfs = 30, 20, 8
    n_panels = len(panel_groups)
    one_subsample_per_panel = all(len(group) == 1 for group in panel_groups)
    plot_subsamples = sorted(
        {s for group in panel_groups for s in group},
        key=SUBSAMPLE_ORDER.index,
    )

    # Precompute per-subsample data once, and a single break shared across every
    # panel (rather than one break per panel), so all panels share the same y-axis.
    # The break is identity-based, not gap-based: pr_scaling=0.0 always goes in
    # the bottom half, SA + pr_scaling=MLE always go in the top half — a
    # data-driven largest-gap split can't guarantee that (e.g. if one panel's
    # pr_scaling=0.0 values happen to sit close to the SA/MLE cluster, the
    # single largest gap in the combined data may fall somewhere else entirely).
    sa_by_subsample = {}
    curves_by_subsample = {}
    bottom_group_values = []  # pr_scaling=0.0
    top_group_values = []     # SA + pr_scaling=MLE
    for subsample in plot_subsamples:
        sa_acc, sa_cr = mean_stats[first_cond][subsample].get("SA", (float("nan"), float("nan")))
        sa_by_subsample[subsample] = (sa_cr, sa_acc)
        if sa_acc == sa_acc:
            top_group_values.append(sa_acc)
        subsample_curves = []
        for condition, color in condition_colors.items():
            curve_cr, curve_acc = [], []
            group_values = bottom_group_values if condition == "pr_scaling=0.0" else top_group_values
            for t_idx in range(N_THRESHOLDS):
                acc, cr = mean_thr_stats[condition][subsample].get(
                    t_idx, (float("nan"), float("nan"))
                )
                curve_cr.append(cr)
                curve_acc.append(acc)
                if acc == acc:
                    group_values.append(acc)
            subsample_curves.append((condition, color, curve_cr, curve_acc))
        curves_by_subsample[subsample] = subsample_curves

    ylims = _find_ylim_by_group(bottom_group_values, top_group_values,
                                 pad_frac=0.03, break_buffer_frac=0.08)
    if ylims is None:
        # pr_scaling=0.0 and SA/MLE overlap somewhere — fall back to a plain
        # largest-gap split, then to one shared range if even that finds nothing.
        all_values = bottom_group_values + top_group_values
        ylims = _find_ylim_break(all_values, pad_frac=0.03, break_buffer_frac=0.08)
    if ylims is None:
        all_values = bottom_group_values + top_group_values
        lo, hi = min(all_values), max(all_values)
        pad = (hi - lo) * 0.03 or 0.01
        bottom_ylim = top_ylim = (lo - pad, hi + pad)
    else:
        bottom_ylim, top_ylim = ylims

    # fig_width scales with n_panels so every sa_pp-family figure keeps the
    # same ~5.58in per-panel width (see _SA_PP_PANEL_WIDTH derivation above).
    fig_width = _SA_PP_PANEL_WIDTH * (n_panels + (n_panels - 1) * wspace)
    fig = plt.figure(figsize=(fig_width, 4 * PLOT_NROWS))
    gs = fig.add_gridspec(2, n_panels, height_ratios=[1, 1], hspace=0.08, wspace=wspace)

    for col, subsamples in enumerate(panel_groups):
        ax_top = fig.add_subplot(gs[0, col])
        ax_bottom = fig.add_subplot(gs[1, col], sharex=ax_top)

        for ax in (ax_top, ax_bottom):
            for si, subsample in enumerate(subsamples):
                if one_subsample_per_panel:
                    sa_marker = _SA_PP_MARKERS[0]
                    linestyle = _SA_PP_LINESTYLES[0]
                    sa_label = "SA"
                else:
                    sa_marker = _SA_PP_MARKERS[si % len(_SA_PP_MARKERS)]
                    linestyle = _SA_PP_LINESTYLES[si % len(_SA_PP_LINESTYLES)]
                    sa_label = f"SA ({subsample})"

                sa_cr, sa_acc = sa_by_subsample[subsample]
                ax.scatter(sa_cr, sa_acc, marker=sa_marker, color=sa_color, s=sc, zorder=5,
                           label=sa_label)

                for condition, color, curve_cr, curve_acc in curves_by_subsample[subsample]:
                    pp_label = f"PP ({condition})" if one_subsample_per_panel else f"PP ({condition}, {subsample})"
                    ax.plot(curve_cr, curve_acc, color=color, linewidth=1.5,
                            linestyle=linestyle, zorder=4)
                    ax.plot([], [], color=color, linewidth=1.5, linestyle=linestyle,
                            marker=_PP_MARKER, markersize=6, label=pp_label)
                    for t_idx, (cr, acc) in enumerate(zip(curve_cr, curve_acc)):
                        fraction = 1 - t_idx / (N_THRESHOLDS - 1)
                        pt_color = _lerp_to_black(color, fraction)
                        ax.scatter(cr, acc, color=pt_color, marker=_PP_MARKER, s=dia, zorder=6)

        ax_top.set_ylim(*top_ylim)
        ax_bottom.set_ylim(*bottom_ylim)
        ax_top.set_xlim(0, 1.05)
        ax_bottom.set_xlim(0, 1.05)
        ax_top.ticklabel_format(useOffset=False)
        ax_bottom.ticklabel_format(useOffset=False)

        # Keep the boundary spines visible (bottom of top axis, top of bottom
        # axis) so each half is framed right up to the break, making the
        # discontinuity and each cluster's extent more visually explicit.
        ax_top.tick_params(labelbottom=False, bottom=False, labelsize=lfs - 1)
        ax_bottom.tick_params(labelsize=lfs - 1)

        # Diagonal break marks at the shared boundary
        d = 0.5
        break_kwargs = dict(marker=[(-1, -d), (1, d)], markersize=12, linestyle="none",
                             color="k", mec="k", mew=1, clip_on=False)
        ax_top.plot([0, 1], [0, 0], transform=ax_top.transAxes, **break_kwargs)
        ax_bottom.plot([0, 1], [1, 1], transform=ax_bottom.transAxes, **break_kwargs)

        panel_title = ", ".join(f"{s[3:]}x" for s in subsamples)
        ax_top.set_title(f"mean depth = {panel_title}", fontsize=lfs + 1)
        ax_bottom.set_xlabel("Mean call rate", fontsize=lfs)
        if col == 0:
            ax_bottom.set_ylabel("Mean accuracy", fontsize=lfs)

        if not one_subsample_per_panel:
            # Per-panel legend — subsample labels differ across panels, so a
            # single figure-wide legend can't unambiguously describe marker
            # meaning. Gradient bars are left-aligned under this legend but
            # vertically centered on this column's whole panel (ax_top +
            # ax_bottom together, not just ax_top — see _place_pp_gradient_bars).
            handles, labels = ax_bottom.get_legend_handles_labels()
            by_label = dict(zip(labels, handles))
            legend = ax_bottom.legend(by_label.values(), by_label.keys(), fontsize=lfs - 1,
                                       loc="upper left", bbox_to_anchor=(1.02, 1.0))
            _place_pp_gradient_bars(fig, legend, condition_colors, lfs,
                                     panel_axes=(ax_top, ax_bottom), ref_ax=ax_bottom)

    if one_subsample_per_panel:
        # Every panel produces identical labels here, so pull handles from
        # whichever panel was drawn last and share one legend across all of them.
        handles, labels = ax_bottom.get_legend_handles_labels()
        by_label = dict(zip(labels, handles))
        fig.tight_layout()
        fig.subplots_adjust(right=0.68)
        legend = fig.legend(by_label.values(), by_label.keys(), fontsize=lfs - 1,
                             loc="upper left", bbox_to_anchor=(0.70, 0.95))
        # Gradient bars are left-aligned under this legend but vertically
        # centered on the topmost panel as a whole (ax_top + ax_bottom
        # together, not just ax_top — see _place_pp_gradient_bars); ax_top/
        # ax_bottom here are whichever column was drawn last, but all
        # columns share the same row heights so any of them gives the same
        # vertical center.
        _place_pp_gradient_bars(fig, legend, condition_colors, lfs,
                                 panel_axes=(ax_top, ax_bottom))
    else:
        fig.tight_layout()
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


def sa_pp(mean_stats, mean_thr_stats):
    """SA + PP curves, 2 panels each combining a pair of subsamples from
    PLOT_SUBSAMPLES_TEMP (sub0.8+sub1, sub3+sub5). See _draw_sa_pp_figure for
    the full visual-encoding description. Output: sa_pp.pdf"""
    panel_groups = [PLOT_SUBSAMPLES_TEMP[i:i + 2] for i in range(0, len(PLOT_SUBSAMPLES_TEMP), 2)]
    _draw_sa_pp_figure(mean_stats, mean_thr_stats, panel_groups, "sa_pp.pdf")


def sa_pp_1v5(mean_stats, mean_thr_stats):
    """SA + PP curves, sub1 (left panel) vs sub5 (right panel), one subsample
    per panel — unlike sa_pp's 2-subsamples-per-panel layout, this needs no
    marker/linestyle to disambiguate subsamples sharing a panel, so every
    panel's legend is identical and _draw_sa_pp_figure shares just one across
    the whole figure. wspace is also much smaller than sa_pp's, since that extra
    gap existed only to keep sa_pp's per-panel legends from overlapping the
    next panel — with one shared legend there's nothing to make room for.
    See _draw_sa_pp_figure for the full visual-encoding description.
    Output: sa_pp_1v5.pdf"""
    _draw_sa_pp_figure(mean_stats, mean_thr_stats, [["sub1"], ["sub5"]], "sa_pp_1v5.pdf",
                        wspace=0.3)


def sa_pp_mle_only(mean_stats, mean_thr_stats, crossover=None):
    """pr_scaling=MLE with SA, no PR/LL.
    If crossover is supplied, a single diamond marks the subsample-specific
    crossover threshold on the PP curve instead of the stride-based overlay."""
    sub_crossover = None
    if crossover is not None and "pr_scaling=MLE" in crossover:
        sub_crossover = {
            sub: (t_idx, thr_val)
            for sub, (thr_val, t_idx) in crossover["pr_scaling=MLE"].items()
            if t_idx is not None
        }
    _make_figure(
        mean_stats, mean_thr_stats,
        title="Accuracy vs call rate by subsample level (pr_scaling=MLE)",
        filename="sa_pp_mle_only.pdf",
        show_sa=True,
        subsample_crossover=sub_crossover,
        conditions=CONDITIONS_1C,
        fmt_panel_titles=True,
        w_pad=2.0,
        xlim=(0, 1.05),
        share_ylim=True,
    )


def sa_pp_split(mean_stats, mean_thr_stats, crossover=None):
    """
    Merged figure: pp_conditions (top row) + sa_pp_mle_only (bottom row), each a
    1-row × N-subsample strip with its own legend. Drawing logic copied from
    those two functions (kept intact, unused, above) rather than shared, so each
    stays independently correct if this merged version changes.

    NOTE: pr_scaling=0.0 PR/LL reference points are not currently shown in the
    bottom row, matching sa_pp_mle_only.pdf's current behavior (same underlying
    `_make_figure` quirk — the crossover-diamond path never reaches the PR/LL
    drawing block).

    Output: sa_pp_split.pdf
    """
    lw  = 1.5
    sc  = 60
    dia = 40
    lfs = 8
    lms = 6

    plot_subsamples = PLOT_SUBSAMPLES_TEMP
    n_cols = len(plot_subsamples)

    all_condition_colors = {
        cond: col for cond, col in zip(CONDITIONS.keys(), cm.tab10.colors[:len(CONDITIONS)])
    }

    fig, axes = plt.subplots(
        2, n_cols,
        figsize=(4.6 * n_cols, 4 * 2),
        sharey=False,
    )

    # --- Top row: pp_conditions ---
    top_conditions = {k: v for k, v in CONDITIONS.items() if k != "pr_scaling=0.001"}
    top_colors = {c: all_condition_colors[c] for c in top_conditions}

    _mle_99999_idx = THRESHOLDS.index(0.99999)
    _mle_least_idx = N_THRESHOLDS - 1
    thr_indices_by_cond = {
        "pr_scaling=MLE": [0, _mle_99999_idx, _mle_least_idx],
        "pr_scaling=0.0": [0],
    }
    _mle_offsets = {
        0:               ( 4, -8, "left",  "top"),
        _mle_99999_idx:  (-4, -8, "right", "top"),
        _mle_least_idx:  ( 4, -8, "left",  "top"),
    }

    for ax, subsample in zip(axes[0], plot_subsamples):
        for condition, color in top_colors.items():
            curve_cr, curve_acc = [], []
            for t_idx in range(N_THRESHOLDS):
                acc, cr = mean_thr_stats[condition][subsample].get(
                    t_idx, (float("nan"), float("nan"))
                )
                curve_cr.append(cr)
                curve_acc.append(acc)
            ax.plot(curve_cr, curve_acc, color=color, linewidth=lw)

            for ti in thr_indices_by_cond.get(condition, []):
                m_acc, m_cr = mean_thr_stats[condition][subsample].get(
                    ti, (float("nan"), float("nan"))
                )
                ax.scatter([m_cr], [m_acc], color=color, marker="D", s=sc, zorder=6)
                if m_acc == m_acc and m_cr == m_cr:
                    if condition == "pr_scaling=MLE":
                        xo, yo, ha, va = _mle_offsets[ti]
                    else:
                        xo, yo, ha, va = -4, 4, "right", "bottom"
                    ax.annotate(
                        _fmt_threshold(THRESHOLDS[ti]),
                        xy=(m_cr, m_acc),
                        xytext=(xo, yo),
                        textcoords="offset points",
                        fontsize=lfs,
                        color=color,
                        ha=ha,
                        va=va,
                    )

        ax.set_title(_fmt_subsample(subsample), fontsize=lfs + 1)
        ax.set_xlabel("Mean call rate", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)
        ax.ticklabel_format(useOffset=False)

    axes[0, 0].set_ylabel("Mean accuracy", fontsize=lfs)

    for ax in axes[0]:
        ax.set_xlim(0, 1.05)
    top_ylims = [ax.get_ylim() for ax in axes[0]]
    top_ymin = min(y[0] for y in top_ylims)
    top_ymax = max(y[1] for y in top_ylims)
    for ax in axes[0]:
        ax.set_ylim(top_ymin, top_ymax)

    top_legend_handles = [
        Line2D([0], [0], color=top_colors[c], linewidth=lw, label=f"PP {c}")
        for c in top_conditions
    ]
    top_legend_handles.append(
        Line2D([0], [0], marker="D", color="w", markerfacecolor="gray",
               markersize=lms, label="PP threshold")
    )

    # --- Bottom row: sa_pp_mle_only ---
    bottom_conditions = CONDITIONS_1C
    bottom_colors = {c: all_condition_colors[c] for c in bottom_conditions}
    bottom_first_cond = next(iter(bottom_conditions))

    sub_crossover = None
    if crossover is not None and "pr_scaling=MLE" in crossover:
        sub_crossover = {
            sub: (t_idx, thr_val)
            for sub, (thr_val, t_idx) in crossover["pr_scaling=MLE"].items()
            if t_idx is not None
        }

    for ax, subsample in zip(axes[1], plot_subsamples):
        sa_acc, sa_cr = mean_stats[bottom_first_cond][subsample].get(
            "SA", (float("nan"), float("nan"))
        )
        ax.scatter(sa_cr, sa_acc, color="black", marker="o", s=sc, zorder=5, label="SA")

        for condition, color in bottom_colors.items():
            curve_cr, curve_acc = [], []
            for t_idx in range(N_THRESHOLDS):
                acc, cr = mean_thr_stats[condition][subsample].get(
                    t_idx, (float("nan"), float("nan"))
                )
                curve_cr.append(cr)
                curve_acc.append(acc)
            ax.plot(curve_cr, curve_acc, color=color, linewidth=lw, label=f"PP ({condition})")

            if sub_crossover is not None:
                crossover_entry = sub_crossover.get(subsample)
                if crossover_entry is not None:
                    t_idx, thr_val = crossover_entry
                    acc, cr = mean_thr_stats[condition][subsample].get(
                        t_idx, (float("nan"), float("nan"))
                    )
                    ax.scatter(cr, acc, color=color, marker="D", s=dia * 1.5, zorder=6)
                    if acc == acc and cr == cr:
                        ax.annotate(
                            _fmt_threshold(thr_val),
                            xy=(cr, acc),
                            xytext=(-4, -8),
                            textcoords="offset points",
                            fontsize=lfs,
                            color=color,
                            ha="right",
                            va="top",
                        )

        if sub_crossover is not None:
            ax.scatter(float("nan"), float("nan"), color=(0.6, 0.6, 0.6), marker="D",
                       s=dia * 1.5, label="PP crossover threshold")

        ax.set_title(_fmt_subsample(subsample), fontsize=lfs + 1)
        ax.set_xlabel("Mean call rate", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)
        ax.ticklabel_format(useOffset=False)

    axes[1, 0].set_ylabel("Mean accuracy", fontsize=lfs)

    for ax in axes[1]:
        ax.set_xlim(0, 1.05)
    bottom_ylims = [ax.get_ylim() for ax in axes[1]]
    bottom_ymin = min(y[0] for y in bottom_ylims)
    bottom_ymax = max(y[1] for y in bottom_ylims)
    for ax in axes[1]:
        ax.set_ylim(bottom_ymin, bottom_ymax)

    bottom_handles, bottom_labels = axes[1, -1].get_legend_handles_labels()
    bottom_by_label = dict(zip(bottom_labels, bottom_handles))

    # --- Layout & legends (one per row) ---
    fig.tight_layout(w_pad=2.0, h_pad=3.0)
    fig.subplots_adjust(right=0.82)
    fig.legend(top_legend_handles, [h.get_label() for h in top_legend_handles],
               loc="center left", bbox_to_anchor=(0.83, 0.75), fontsize=lfs)
    fig.legend(bottom_by_label.values(), bottom_by_label.keys(),
               loc="center left", bbox_to_anchor=(0.83, 0.25), fontsize=lfs)
    plt.savefig("sa_pp_split.pdf", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Plot 2 — Stratification by sample metadata (CenterName, primer_scheme)
# ---------------------------------------------------------------------------

def _draw_sample_metadata_figure(stats, threshold_stats, run_metadata,
                                  plot_subsamples, filename):
    """
    Shared drawing routine for the sample_metadata family (sample_metadata,
    sample_metadata_1v5). Combines CenterName and primer_scheme
    stratification on one figure. Only pr_scaling=MLE. Color = CenterName,
    linestyle = primer_scheme (solid/dashed, cycling via LINESTYLES) on the
    connecting PP line — every threshold is also plotted as its own diamond
    point along that line (not just a single crossover diamond), color-coded
    the same as its center, at alpha=0.5 (unlike the sa_pp family, where the
    gradient gives each diamond its own meaning; here color is already
    carrying CenterName, so the diamonds are just there to mark the curve's
    thresholds, and full opacity made the SA points hard to pick out among
    them). SA keeps its own marker shape per primer_scheme (scheme_mrk, via
    CAT_MARKERS). One panel per subsample in plot_subsamples,
    arranged in a single row (panel width fixed at 4.6in regardless of panel
    count, so members of this family keep the same per-panel size). Every
    panel shares the same y-axis (accuracy) range, computed from every point
    plotted across all panels with a 5% pad, and the same x-axis (call rate)
    range fixed at (0, 1.05) — so differences between panels (e.g. sub1 vs
    sub5) are directly comparable rather than each panel auto-scaling to its
    own data.
    """
    lw  = 1.5
    sc  = 60
    dia = 40
    lfs = 8
    lms = 6
    condition = "pr_scaling=MLE"
    n_subs = len(plot_subsamples)

    # Group runs by (CenterName, primer_scheme)
    groups = {}
    for run, meta in run_metadata.items():
        key = (meta["CenterName"], meta["primer_scheme"])
        groups.setdefault(key, set()).add(run)

    center_names   = sorted({k[0] for k in groups})
    primer_schemes = sorted({k[1] for k in groups})

    center_colors = {
        c: cm.tab10.colors[i % len(cm.tab10.colors)]
        for i, c in enumerate(center_names)
    }
    scheme_ls  = {s: LINESTYLES[i  % len(LINESTYLES)]  for i, s in enumerate(primer_schemes)}
    scheme_mrk = {s: CAT_MARKERS[i % len(CAT_MARKERS)] for i, s in enumerate(primer_schemes)}

    # Aggregate stats per group for MLE condition only
    group_ms  = {}
    group_mts = {}
    for key, run_set in groups.items():
        ms, mts = _aggregate_for_run_subset(
            stats[condition], threshold_stats[condition], run_set
        )
        group_ms[key]  = ms
        group_mts[key] = mts

    fig, axes = plt.subplots(
        1, n_subs,
        figsize=(4.6 * n_subs, 4),
        sharey=False,
    )
    axes_flat = axes.flatten() if hasattr(axes, "flatten") else [axes]

    all_acc_values = []
    for ax, subsample in zip(axes_flat, plot_subsamples):
        for (center, scheme) in groups:
            color = center_colors[center]
            ls    = scheme_ls[scheme]
            mrk   = scheme_mrk[scheme]

            sa_acc, sa_cr = group_ms[(center, scheme)][subsample].get(
                "SA", (float("nan"), float("nan"))
            )
            ax.scatter(sa_cr, sa_acc, color=color, marker=mrk, s=sc, zorder=5)
            if sa_acc == sa_acc:
                all_acc_values.append(sa_acc)

            curve_cr, curve_acc = [], []
            for t_idx in range(N_THRESHOLDS):
                acc, cr = group_mts[(center, scheme)][subsample].get(
                    t_idx, (float("nan"), float("nan"))
                )
                curve_cr.append(cr)
                curve_acc.append(acc)
                if acc == acc:
                    all_acc_values.append(acc)
            ax.plot(curve_cr, curve_acc, color=color, linestyle=ls, linewidth=lw, zorder=4)
            for cr, acc in zip(curve_cr, curve_acc):
                ax.scatter(cr, acc, color=color, marker=_PP_MARKER, s=dia, alpha=0.5, zorder=6)

        ax.set_title(_fmt_subsample(subsample), fontsize=lfs + 1)
        ax.set_xlabel("Mean call rate", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)
        ax.ticklabel_format(useOffset=False)
        # ax.grid(True, linestyle="--", alpha=0.4)

    if all_acc_values:
        lo, hi = min(all_acc_values), max(all_acc_values)
        pad = (hi - lo) * 0.05 or 0.01
        ylim = (lo - pad, hi + pad)
        for ax in axes_flat:
            ax.set_ylim(*ylim)
            ax.set_xlim(0, 1.05)

    axes_flat[0].set_ylabel("Mean accuracy", fontsize=lfs)

    legend_handles = []
    for center in center_names:
        legend_handles.append(
            Line2D([0], [0], color=center_colors[center], linewidth=lw, label=center)
        )
    for scheme in primer_schemes:
        legend_handles.append(
            Line2D([0], [0], color="black", linestyle=scheme_ls[scheme],
                   marker=scheme_mrk[scheme], linewidth=lw, markersize=lms, label=scheme)
        )
    legend_handles.append(
        Line2D([0], [0], marker="o", color="w", markerfacecolor="gray",
               markersize=lms, label="SA (shape by primer_scheme)")
    )
    legend_handles.append(
        Line2D([0], [0], color="gray", linestyle="-", marker=_PP_MARKER,
               markersize=lms, label="PP (all thresholds)")
    )

    # fig.suptitle(
    #     "Accuracy vs call rate by CenterName and primer_scheme (pr_scaling=MLE)", y=1.02
    # )
    fig.tight_layout(w_pad=3.0)
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


def sample_metadata(stats, threshold_stats, run_metadata):
    """
    Single figure combining CenterName and primer_scheme stratification.
    Only pr_scaling=MLE. Color = CenterName, linestyle = primer_scheme.
    Layout: 1 row, one panel per subsample in PLOT_SUBSAMPLES_TEMP (sub0.8-sub5).
    Output: sample_metadata.pdf
    """
    _draw_sample_metadata_figure(stats, threshold_stats, run_metadata,
                                  PLOT_SUBSAMPLES_TEMP, "sample_metadata.pdf")


def sample_metadata_1v5(stats, threshold_stats, run_metadata):
    """
    sample_metadata, narrowed to sub1 (left panel) and sub5 (right panel) only
    -- analogue of sa_pp_1v5's panel selection. Same per-panel size as
    sample_metadata.pdf (see _draw_sample_metadata_figure), just fewer panels.
    Output: sample_metadata_1v5.pdf
    """
    _draw_sample_metadata_figure(stats, threshold_stats, run_metadata,
                                  ["sub1", "sub5"], "sample_metadata_1v5.pdf")


# ---------------------------------------------------------------------------
# Plot 3 — Stratification by FILTER value
# ---------------------------------------------------------------------------

def _draw_quality_flag_figure(mean_filter_stats, mean_filter_thr_stats,
                               plot_subsamples, filename):
    """
    Shared drawing routine for the quality_flag family (quality_flag,
    quality_flag_1v5). All quality_flag values on one compact figure; color =
    quality_flag value. Only pr_scaling=MLE. Every threshold is plotted as
    its own diamond point in that quality_flag value's color at alpha=0.5
    (unlike the sa_pp family, where the gradient gives each diamond its own
    meaning; here color is already carrying quality_flag, so the diamonds
    are just there to mark the curve's thresholds, and full opacity made the
    SA points hard to pick out among them), threaded together by a
    connecting line in the same color. One panel per subsample in
    plot_subsamples, arranged in a single row (panel width fixed at 4.6in
    regardless of panel count, so members of this family keep the same
    per-panel size). Every panel shares the same y-axis (accuracy) range,
    computed from every point plotted across all panels with a 5% pad, and
    the same x-axis (call rate) range fixed at (0, 1.05) — so differences
    between panels (e.g. sub1 vs sub5) are directly comparable rather than
    each panel auto-scaling to its own data.
    """
    lw  = 1.5
    sc  = 60
    dia = 40
    lfs = 8
    lms = 6
    condition   = "pr_scaling=MLE"
    n_subs      = len(plot_subsamples)
    flag_colors = {v: cm.tab10.colors[i] for i, v in enumerate(FILTER_VALUES)}
    ms_mle  = mean_filter_stats[condition]
    mts_mle = mean_filter_thr_stats[condition]

    fig, axes = plt.subplots(
        1, n_subs,
        figsize=(4.6 * n_subs, 4),
        sharey=False,
    )
    axes_flat = axes.flatten() if hasattr(axes, "flatten") else [axes]

    all_acc_values = []
    for ax, subsample in zip(axes_flat, plot_subsamples):
        for filt_val in FILTER_VALUES:
            color = flag_colors[filt_val]

            sa_acc, sa_cr = ms_mle[subsample][filt_val].get(
                "SA", (float("nan"), float("nan"))
            )
            ax.scatter(sa_cr, sa_acc, color=color, marker="o", s=sc, zorder=5)
            if sa_acc == sa_acc:
                all_acc_values.append(sa_acc)

            curve_cr, curve_acc = [], []
            for t_idx in range(N_THRESHOLDS):
                acc, cr = mts_mle[subsample][filt_val].get(
                    t_idx, (float("nan"), float("nan"))
                )
                curve_cr.append(cr)
                curve_acc.append(acc)
                if acc == acc:
                    all_acc_values.append(acc)
            ax.plot(curve_cr, curve_acc, color=color, linewidth=lw, zorder=4)
            for cr, acc in zip(curve_cr, curve_acc):
                ax.scatter(cr, acc, color=color, marker=_PP_MARKER, s=dia, alpha=0.5, zorder=6)

        ax.set_title(_fmt_subsample(subsample), fontsize=lfs + 1)
        ax.set_xlabel("Mean call rate", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)
        ax.ticklabel_format(useOffset=False)
        # ax.grid(True, linestyle="--", alpha=0.4)

    if all_acc_values:
        lo, hi = min(all_acc_values), max(all_acc_values)
        pad = (hi - lo) * 0.05 or 0.01
        ylim = (lo - pad, hi + pad)
        for ax in axes_flat:
            ax.set_ylim(*ylim)
            ax.set_xlim(0, 1.05)

    axes_flat[0].set_ylabel("Mean accuracy", fontsize=lfs)

    legend_handles = [
        Line2D([0], [0], color=flag_colors[v], linewidth=lw, label=v)
        for v in FILTER_VALUES
    ]
    legend_handles.append(
        Line2D([0], [0], marker="o", color="w", markerfacecolor="gray",
               markersize=lms, label="SA")
    )
    legend_handles.append(
        Line2D([0], [0], color="gray", linestyle="-", marker=_PP_MARKER,
               markersize=lms, label="PP (all thresholds)")
    )

    # fig.suptitle("Accuracy vs call rate stratified by quality_flag (pr_scaling=MLE)", y=1.02)
    fig.tight_layout(w_pad=3.0)
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


def quality_flag(mean_filter_stats, mean_filter_thr_stats):
    """
    All quality_flag values on one compact figure; color = quality_flag value.
    Only pr_scaling=MLE. One panel per subsample in PLOT_SUBSAMPLES_TEMP
    (sub0.8-sub5). Output: quality_flag.pdf
    """
    _draw_quality_flag_figure(mean_filter_stats, mean_filter_thr_stats,
                               PLOT_SUBSAMPLES_TEMP, "quality_flag.pdf")


def quality_flag_1v5(mean_filter_stats, mean_filter_thr_stats):
    """
    quality_flag, narrowed to sub1 (left panel) and sub5 (right panel) only --
    analogue of sa_pp_1v5's panel selection. Same per-panel size as
    quality_flag.pdf (see _draw_quality_flag_figure), just fewer panels.
    Output: quality_flag_1v5.pdf
    """
    _draw_quality_flag_figure(mean_filter_stats, mean_filter_thr_stats,
                               ["sub1", "sub5"], "quality_flag_1v5.pdf")


# ---------------------------------------------------------------------------
# Plot 3 — Stratification by gene region
# ---------------------------------------------------------------------------

def _draw_gene_region_figure(mean_gene_stats, mean_gene_thr_stats, all_genes,
                              plot_subsamples, filename):
    """
    Shared drawing routine for the gene_region family (gene_region,
    gene_region_1v5). Rows are grouped by gene_region_type (structural /
    nonstructural) but the grouping is not labeled on the figure (dropped to
    eliminate the left-margin gap it required). Columns = plot_subsamples,
    one panel per subsample, panel width fixed at 4.6in regardless of panel
    count, so members of this family keep the same per-panel size. SA + PP on
    same panel. Color = gene region. Only pr_scaling=MLE. "other" (positions
    outside any named gene) is excluded from all_genes here — it's
    uninformative for a gene-by-gene comparison. Every threshold is
    plotted as its own diamond point in that gene's color at alpha=0.5
    (unlike the sa_pp family, where the gradient gives each diamond its own
    meaning; here color is already carrying gene region, so the diamonds are
    just there to mark the curve's thresholds, and full opacity made the SA
    points hard to pick out among them), threaded together by a connecting
    line in the same color. Panels within a row share that row's y-axis
    (accuracy) range, computed from every point plotted across that row's
    columns with a 5% pad, and a fixed x-axis (call rate) range of (0, 1.05)
    — so differences between panels (e.g. sub1 vs sub5) are directly
    comparable within a row. The two rows (structural / nonstructural genes)
    keep independent y-ranges rather than sharing one across the whole
    figure, since those two gene groups can sit at quite different accuracy
    levels and forcing them onto one scale would squash whichever row has
    the smaller range.
    """
    lw  = 1.5
    sc  = 60
    dia = 40
    lfs = 8
    lms = 5
    condition = "pr_scaling=MLE"
    n_subs    = len(plot_subsamples)

    # cat_colors stays keyed off the full all_genes (below) so a gene's color
    # never shifts regardless of whether "other" is excluded from plotting —
    # only the iteration/legend lists are filtered.
    plot_genes = [g for g in all_genes if g != "other"]

    gene_to_type = {
        gene: ("structural protein genes" if gene in STRUCTURAL_GENES else "nonstructural genes")
        for gene in plot_genes
    }
    genes_by_type = {t: [g for g in plot_genes if gene_to_type[g] == t] for t in GENE_REGION_TYPES}

    cmap = cm.tab20 if len(all_genes) > 10 else cm.tab10
    cat_colors = {g: cmap.colors[i % len(cmap.colors)] for i, g in enumerate(all_genes)}

    n_types = len(GENE_REGION_TYPES)
    fig, axes = plt.subplots(
        n_types, n_subs,
        figsize=(4.6 * n_subs, 4 * n_types + 1.5),
        sharey=False,
    )

    for row, gene_type in enumerate(GENE_REGION_TYPES):
        row_acc_values = []
        row_axes = []
        for col, subsample in enumerate(plot_subsamples):
            ax = axes[row, col]
            row_axes.append(ax)
            ms  = mean_gene_stats[condition][subsample]
            mts = mean_gene_thr_stats[condition][subsample]

            for gene in genes_by_type[gene_type]:
                if gene not in ms:
                    continue
                color = cat_colors[gene]

                sa_acc, sa_cr = ms[gene].get("SA", (float("nan"), float("nan")))
                ax.scatter(sa_cr, sa_acc, color=color, marker="o", s=sc, zorder=5)
                if sa_acc == sa_acc:
                    row_acc_values.append(sa_acc)

                curve_cr, curve_acc = [], []
                for t_idx in range(N_THRESHOLDS):
                    acc, cr = mts[gene].get(t_idx, (float("nan"), float("nan")))
                    curve_cr.append(cr)
                    curve_acc.append(acc)
                    if acc == acc:
                        row_acc_values.append(acc)
                ax.plot(curve_cr, curve_acc, color=color, linewidth=lw, zorder=4)
                for cr, acc in zip(curve_cr, curve_acc):
                    ax.scatter(cr, acc, color=color, marker=_PP_MARKER, s=dia, alpha=0.5, zorder=6)

            if row == 0:
                ax.set_title(_fmt_subsample(subsample), fontsize=lfs + 1)
            ax.set_xlabel("Mean call rate", fontsize=lfs)
            ax.tick_params(labelsize=lfs - 1)
            ax.ticklabel_format(useOffset=False)
            # ax.grid(True, linestyle="--", alpha=0.4)

        if row_acc_values:
            lo, hi = min(row_acc_values), max(row_acc_values)
            pad = (hi - lo) * 0.05 or 0.01
            ylim = (lo - pad, hi + pad)
            for ax in row_axes:
                ax.set_ylim(*ylim)
                ax.set_xlim(0, 1.05)

        axes[row, 0].set_ylabel("Mean accuracy", fontsize=lfs)

    legend_handles = [
        Line2D([0], [0], color=cat_colors[g], linewidth=lw, marker="o",
               markersize=lms, linestyle="-", label=g)
        for g in plot_genes
    ]
    legend_handles.append(
        Line2D([0], [0], marker="o", color="w", markerfacecolor="gray",
               markersize=lms, label="SA")
    )
    legend_handles.append(
        Line2D([0], [0], color="gray", linestyle="-", marker=_PP_MARKER,
               markersize=lms, label="PP (all thresholds)")
    )
    # fig.suptitle("Accuracy vs call rate by gene region (pr_scaling=MLE)", y=1.02)
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.2)
    fig.legend(handles=legend_handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.15), fontsize=lfs, ncol=4)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


def gene_region(mean_gene_stats, mean_gene_thr_stats, all_genes):
    """
    2-row x 4-column figure. Columns = sub0.8, sub1, sub3, sub5 (PLOT_SUBSAMPLES_TEMP).
    Only pr_scaling=MLE. Output: gene_region.pdf
    """
    _draw_gene_region_figure(mean_gene_stats, mean_gene_thr_stats, all_genes,
                              PLOT_SUBSAMPLES_TEMP, "gene_region.pdf")


def gene_region_1v5(mean_gene_stats, mean_gene_thr_stats, all_genes):
    """
    gene_region, narrowed to sub1 (left column) and sub5 (right column) only --
    analogue of sa_pp_1v5's panel selection. Same per-panel size as
    gene_region.pdf (see _draw_gene_region_figure), just fewer columns.
    Output: gene_region_1v5.pdf
    """
    _draw_gene_region_figure(mean_gene_stats, mean_gene_thr_stats, all_genes,
                              ["sub1", "sub5"], "gene_region_1v5.pdf")


# ---------------------------------------------------------------------------
# Crossover analysis
# ---------------------------------------------------------------------------

def find_pp_sa_crossover(mean_stats, mean_thr_stats):
    """
    For each (condition, subsample) in the supplied mean_stats, find the most
    stringent PP threshold whose call rate still meets or exceeds SA's call
    rate (not accuracy).

    Scans threshold indices from N_THRESHOLDS-1 (least stringent, threshold
    0.0, call rate 1.0) toward 0 (most stringent, ~1-1e-15) -- i.e. toward
    higher thresholds, since call rate falls as the threshold gets stricter.
    The scan keeps going as long as call rate is still >= SA's call rate; as
    soon as a threshold's call rate dips below SA's, the scan stops and steps
    one threshold back (looser) to the last index that was still >= SA's call
    rate, guaranteeing the result is never below SA's call rate (it can land
    exactly on it, but need not). If call rate never dips below SA's even at
    the strictest threshold (t_idx=0), that index is returned directly.

    Returns crossover[condition][subsample] = (threshold_value, threshold_idx),
    or (None, None) if no call rate data is available at any threshold.
    """
    crossover = {}
    for condition in mean_stats:
        crossover[condition] = {}
        for subsample in SUBSAMPLE_ORDER:
            _, sa_cr = mean_stats[condition][subsample].get(
                "SA", (float("nan"), float("nan"))
            )
            last_valid_idx = None
            for t_idx in range(N_THRESHOLDS - 1, -1, -1):
                _, pp_cr = mean_thr_stats[condition][subsample].get(
                    t_idx, (float("nan"), float("nan"))
                )
                if pp_cr != pp_cr:  # NaN: no data at this threshold, skip it
                    continue
                if pp_cr < sa_cr:
                    break
                last_valid_idx = t_idx
            if last_valid_idx is None:
                crossover[condition][subsample] = (None, None)
            else:
                crossover[condition][subsample] = (THRESHOLDS[last_valid_idx], last_valid_idx)
    return crossover


def write_crossover_csv(crossover, filename="pp_sa_crossover.csv"):
    """Write the full crossover dict to CSV (all conditions, all subsamples)."""
    rows = []
    for condition, sub_dict in crossover.items():
        for subsample, (threshold, t_idx) in sub_dict.items():
            rows.append({
                "condition":     condition,
                "subsample":     subsample,
                "threshold":     threshold,
                "threshold_idx": t_idx,
            })
    with open(filename, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=["condition", "subsample", "threshold", "threshold_idx"]
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Written {filename}")


def _mode_crossover_threshold(condition_crossover):
    """
    Given crossover[subsample] = (threshold_value, threshold_idx), return the
    mode threshold_idx across subsamples. On a tie, returns the least stringent
    (highest index) among the tied values. Returns None if no valid entries.
    """
    indices = [t_idx for _, t_idx in condition_crossover.values() if t_idx is not None]
    if not indices:
        return None
    try:
        return statistics.mode(indices)
    except statistics.StatisticsError:
        # Tie: return the highest (least stringent) index among the tied modes
        counts = {}
        for i in indices:
            counts[i] = counts.get(i, 0) + 1
        max_count = max(counts.values())
        return max(k for k, v in counts.items() if v == max_count)


# ---------------------------------------------------------------------------
# Plot 4 — n_reads vs PP_thr / SA difference (MLE only)
# ---------------------------------------------------------------------------

def nreads_acc_diff(gene_nreads_stats, gene_nreads_thr_stats, all_genes,
                      mle_mode_t_idx, run_metadata):
    """
    Two figures, each with one panel per subsample (sub0.8–sub20, 3×2 layout).

    Figure 1 (nreads_acc_diff.pdf)  — y-axis: PP_thr minus SA accuracy.
    Figure 2 (nreads_cr_diff.pdf)   — y-axis: PP_thr minus SA call rate.

    Each point is one (Run, n_reads_cat, gene_region) observation within that subsample.
    x-axis : n_reads value (integer).
    Color  : CenterName (from run_metadata).
    Shape  : gene_region.
    """
    _MARKERS = ['o', 's', '^', 'v', 'D', 'P', '*', 'X', 'h', 'p', 'H', '8']
    sc  = 40
    lfs = 8
    gene_markers = {g: _MARKERS[i % len(_MARKERS)] for i, g in enumerate(all_genes)}

    center_names = sorted({meta["CenterName"] for meta in run_metadata.values()})
    center_colors = {
        c: cm.tab10.colors[i % len(cm.tab10.colors)]
        for i, c in enumerate(center_names)
    }
    color_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=center_colors[c],
               markersize=lfs, label=c)
        for c in center_names
    ]
    shape_handles = [
        Line2D([0], [0], marker=gene_markers[g], color="gray", linestyle="None",
               markersize=lfs - 2, label=g)
        for g in all_genes
    ]
    plot_subsamples = [s for s in SUBSAMPLE_ORDER if s != "full"]

    def _collect(subsample, metric):
        """Return {gene_region: (xs, ys, cs)} for one subsample and metric."""
        result = {}
        if subsample not in gene_nreads_stats or mle_mode_t_idx is None:
            return result
        for gene in all_genes:
            if gene not in gene_nreads_stats[subsample]:
                continue
            if gene not in gene_nreads_thr_stats[subsample]:
                continue
            xs = []; ys = []; cs = []
            for nr_cat, method_dict in gene_nreads_stats[subsample][gene].items():
                n_reads_val = int(nr_cat[2:])
                if nr_cat not in gene_nreads_thr_stats[subsample][gene]:
                    continue
                thr_by_run = gene_nreads_thr_stats[subsample][gene][nr_cat][mle_mode_t_idx]
                for run, (acc_sum_sa, cr_sum_sa, n_total) in method_dict["SA"].items():
                    if run not in run_metadata or run not in thr_by_run:
                        continue
                    color = center_colors[run_metadata[run]["CenterName"]]
                    acc_sum_pp, cr_sum_pp, n_passing = thr_by_run[run]
                    if metric == "acc":
                        sa_val = acc_sum_sa / cr_sum_sa if cr_sum_sa > 0 else float("nan")
                        pp_val = acc_sum_pp / cr_sum_pp if cr_sum_pp > 0 else float("nan")
                    else:
                        sa_val = cr_sum_sa / n_total   if n_total   > 0 else float("nan")
                        pp_val = n_passing / n_total   if n_total   > 0 else float("nan")
                    diff = pp_val - sa_val
                    if diff == diff:  # not NaN
                        xs.append(n_reads_val); ys.append(diff); cs.append(color)
            if xs:
                result[gene] = (xs, ys, cs)
        return result

    for metric, ylabel, title_word, filename in [
        ("acc", "PP_thr \u2212 SA accuracy",  "Accuracy",  "nreads_acc_diff.pdf"),
        #("cr",  "PP_thr \u2212 SA call rate", "Call rate", "nreads_cr_diff.pdf"),
    ]:
        fig, axes = plt.subplots(
            PLOT_NROWS, PLOT_NCOLS,
            figsize=(4.6 * PLOT_NCOLS, 4 * PLOT_NROWS),
            sharey=False,
        )
        for ax, subsample in zip(axes.flatten(), plot_subsamples):
            gene_data = _collect(subsample, metric)
            for gene, (xs, ys, cs) in gene_data.items():
                ax.scatter(xs, ys, c=cs, s=sc, alpha=0.6, linewidths=0,
                           marker=gene_markers[gene])
            ax.axhline(0, color="black", linewidth=0.8, linestyle="--")
            ax.set_title(subsample)
            ax.set_xlabel("n_reads")
            ax.set_ylabel(ylabel)
            ax.ticklabel_format(useOffset=False)
            # ax.grid(True, linestyle="--", alpha=0.4)
        # fig.suptitle(
        #     f"{title_word} difference (PP_thr \u2212 SA) by n_reads "
        #     f"(pr_scaling=MLE, threshold={thr_value})",
        #     y=1.02,
        # )
        fig.tight_layout()
        fig.subplots_adjust(right=0.78, wspace=0.45)
        leg1 = fig.legend(handles=color_handles, loc="upper left",
                          bbox_to_anchor=(0.79, 0.78), fontsize=lfs,
                          title="CenterName", title_fontsize=lfs)
        fig.add_artist(leg1)
        fig.legend(handles=shape_handles, loc="lower left",
                   bbox_to_anchor=(0.79, 0.22), fontsize=lfs,
                   title="gene region", title_fontsize=lfs)
        plt.savefig(filename, bbox_inches="tight")
        plt.close(fig)


# ---------------------------------------------------------------------------
# Gene × replicate accuracy diff plot
# ---------------------------------------------------------------------------

def replicate_acc_diff(gene_rep_stats, gene_rep_thr_stats, all_genes,
                        mle_mode_t_idx, run_metadata):
    """
    3-row × 2-column figure: rows = CenterName, columns = condition
    (pr_scaling=0.0 / pr_scaling=MLE). Splitting by condition (rather than
    overlaying both on one panel, colored by condition) avoids one
    condition's larger diff range squishing the other's visible variation
    onto a shared y-axis. There happen to be 3 CenterName values in the
    metadata (same as the 3 gene_region_type rows this replaced), so the
    figure's overall shape/dimensions are unchanged. Panel size is
    4.6in x 4in, same absolute size as the sample_metadata/quality_flag/
    gene_region panels (figsize scales with the actual row/column counts,
    n_rows/n_conds — not the unrelated global PLOT_NCOLS=4, which previously
    left this figure's panels roughly twice as wide as intended with a lot
    of empty space).
    Data comes from the sub20-only replicate call files (REPLICATE_CONDITIONS,
    REPLICATE_DIR), not the main condition files — see read_replicate_data().

    Output: replicate_acc_diff.pdf — y-axis: mean(PP_thr minus SA accuracy).
    (A call-rate analogue, replicate_cr_diff.pdf, used to exist here too, but
    was dropped: since find_pp_sa_crossover now picks mle_mode_t_idx as the
    most stringent threshold whose call rate still meets/exceeds SA's, PP's
    call rate at that threshold is by construction always >= SA's, making a
    call-rate diff plot uninformative.)

    Each point is one (Run, n_reads_cat) observation within that CenterName
    row and condition column: the diff is averaged across that run's
    replicates before plotting (previously each replicate was plotted
    separately, which mostly stacked near-identical points on top of each
    other), plotted with alpha=0.55 and a small random x jitter (n_reads is
    bucketed to a handful of integer values, so multiple runs can still share
    the same x — jitter and transparency together make overlapping points
    visible rather than stacking invisibly on top of each other; same jitter
    pattern as gene_nreads_violin, random.seed(42)).
    x-axis : n_reads value (integer), jittered.
    Color  : gene_region — same palette/assignment as gene_region.pdf (tab20
             if >10 genes else tab10, keyed by position in all_genes), so
             a given gene's color matches across both figures. "other"
             (positions outside any named gene) is excluded, same as
             gene_region.pdf — uninformative for a gene-by-gene comparison.
    Each row's CenterName is prepended to that row's y-axis label (rather
    than a separate row-title element, which would need post-hoc layout
    measurement like the sa_pp family's gradient bars) since only the
    leftmost column in each row carries a y-axis label at all.
    """
    plot_genes = sorted(
        {g for gs in gene_rep_stats.values() for g in gs if g != "other"},
        key=lambda g: all_genes.index(g) if g in all_genes else len(all_genes),
    )
    plot_conditions = list(gene_rep_stats.keys())
    if not plot_genes or not plot_conditions or mle_mode_t_idx is None:
        print("replicate_acc_diff: no replicate data available, skipping.")
        return

    random.seed(42)
    sc  = 40
    lfs = 8
    x_jitter = 0.15

    cmap = cm.tab20 if len(all_genes) > 10 else cm.tab10
    cat_colors = {g: cmap.colors[i % len(cmap.colors)] for i, g in enumerate(all_genes)}
    color_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=cat_colors[g],
               markersize=lfs, label=g)
        for g in plot_genes
    ]

    center_names = sorted({meta["CenterName"] for meta in run_metadata.values()})

    n_rows  = len(center_names)
    n_conds = len(plot_conditions)

    def _collect(condition, gene, center):
        """Return (xs, ys): one point per (run, n_reads_cat) belonging to a
        run at this CenterName, accuracy diff averaged across that run's
        replicates."""
        per_run_nreads = {}  # (run, n_reads_val) -> list of diffs, one per replicate
        gs  = gene_rep_stats.get(condition, {})
        gts = gene_rep_thr_stats.get(condition, {})
        if gene not in gs or gene not in gts:
            return [], []
        for nr_cat, method_dict in gs[gene].items():
            n_reads_val = int(nr_cat[2:])
            if nr_cat not in gts[gene]:
                continue
            thr_by_rep = gts[gene][nr_cat][mle_mode_t_idx]
            for (run, rep), (acc_sum_sa, cr_sum_sa, n_total) in method_dict["SA"].items():
                if run not in run_metadata or run_metadata[run]["CenterName"] != center:
                    continue
                if (run, rep) not in thr_by_rep:
                    continue
                acc_sum_pp, cr_sum_pp, n_passing = thr_by_rep[(run, rep)]
                sa_val = acc_sum_sa / cr_sum_sa if cr_sum_sa > 0 else float("nan")
                pp_val = acc_sum_pp / cr_sum_pp if cr_sum_pp > 0 else float("nan")
                diff = pp_val - sa_val
                if diff == diff:  # not NaN
                    per_run_nreads.setdefault((run, n_reads_val), []).append(diff)
        xs, ys = [], []
        for (run, n_reads_val), diffs in per_run_nreads.items():
            xs.append(n_reads_val)
            ys.append(sum(diffs) / len(diffs))
        return xs, ys

    fig, axes = plt.subplots(n_rows, n_conds,
                              figsize=(4.6 * n_conds, 4 * n_rows + 1.5),
                              sharey=False)

    for row, center in enumerate(center_names):
        for col, condition in enumerate(plot_conditions):
            ax = axes[row, col]
            for gene in plot_genes:
                color = cat_colors[gene]
                xs, ys = _collect(condition, gene, center)
                xs_jittered = [x + random.uniform(-x_jitter, x_jitter) for x in xs]
                ax.scatter(xs_jittered, ys, color=color, s=sc, alpha=0.55, linewidths=0)
            ax.axhline(0, color="black", linewidth=0.8, linestyle="--")
            if row == 0:
                ax.set_title(condition, fontsize=lfs + 1)
            ax.set_xlabel("n_reads", fontsize=lfs)
            ax.tick_params(labelsize=lfs - 1)
            ax.ticklabel_format(useOffset=False)
        axes[row, 0].set_ylabel(f"{center}\nmean(PP_thr − SA accuracy)", fontsize=lfs)

    fig.tight_layout()
    fig.subplots_adjust(right=0.8)
    fig.legend(handles=color_handles, loc="center left",
               bbox_to_anchor=(0.82, 0.5), fontsize=lfs,
               title="gene region", title_fontsize=lfs)
    plt.savefig("replicate_acc_diff.pdf", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Gene × n_reads violin plot
# ---------------------------------------------------------------------------

def gene_nreads_violin(gene_nreads_stats, run_metadata):
    """
    Panels over subsamples (sub0.8–sub20, 3×2 layout).
    x-axis  : gene_region (categorical).
    y-axis  : weighted mean n_reads per run (weight = n_total observations).
    Violins : one per CenterName per gene_region, side by side, colored by CenterName.
    Points  : one per run, jittered within its violin, colored by CenterName.
    Output  : gene_nreads_violin.pdf
    """
    random.seed(42)

    sc    = 20
    lfs   = 8
    lw    = 0.8
    plot_subsamples = [s for s in SUBSAMPLE_ORDER if s != "full"]
    center_names  = sorted({meta["CenterName"] for meta in run_metadata.values()})
    center_colors = {
        c: cm.tab10.colors[i % len(cm.tab10.colors)]
        for i, c in enumerate(center_names)
    }
    run_to_center = {run: meta["CenterName"] for run, meta in run_metadata.items()}

    all_gene_regions = sorted({
        gene for sub_dict in gene_nreads_stats.values() for gene in sub_dict
    })
    n_genes   = len(all_gene_regions)
    n_centers = len(center_names)
    gene_x    = {g: i for i, g in enumerate(all_gene_regions)}

    violin_span    = 0.8
    v_width        = violin_span / n_centers
    center_offsets = {
        c: (i - (n_centers - 1) / 2) * v_width
        for i, c in enumerate(center_names)
    }
    jitter = v_width * 0.25

    panel_w = max(4.6, n_genes * 0.7)
    fig, axes = plt.subplots(
        PLOT_NROWS, PLOT_NCOLS,
        figsize=(panel_w * PLOT_NCOLS, 5 * PLOT_NROWS),
        sharey=False,
    )

    for ax, subsample in zip(axes.flatten(), plot_subsamples):
        if subsample not in gene_nreads_stats:
            ax.set_visible(False)
            continue

        for gene_region in all_gene_regions:
            if gene_region not in gene_nreads_stats[subsample]:
                continue
            gx      = gene_x[gene_region]
            nr_dict = gene_nreads_stats[subsample][gene_region]

            for center in center_names:
                color = center_colors[center]
                x_pos = gx + center_offsets[center]

                # Compute weighted mean n_reads per run for this center
                run_accum = {}  # run -> [weighted_sum, total_n]
                for nr_cat, method_dict in nr_dict.items():
                    n_reads_val = int(nr_cat[2:])
                    for run, (_, _, n_total) in method_dict["SA"].items():
                        if run_to_center.get(run) != center:
                            continue
                        if run not in run_accum:
                            run_accum[run] = [0, 0]
                        run_accum[run][0] += n_reads_val * n_total
                        run_accum[run][1] += n_total

                means = [ws / tn for ws, tn in run_accum.values() if tn > 0]
                if not means:
                    continue

                # Violin (requires >= 2 points for density estimation)
                if len(means) >= 2:
                    parts = ax.violinplot(
                        means,
                        positions=[x_pos],
                        widths=v_width * 0.85,
                        showmeans=False,
                        showmedians=True,
                        showextrema=True,
                    )
                    for body in parts["bodies"]:
                        body.set_facecolor(color)
                        body.set_alpha(0.35)
                        body.set_edgecolor(color)
                    for key in ("cbars", "cmins", "cmaxes", "cmedians"):
                        if key in parts:
                            parts[key].set_color(color)
                            parts[key].set_linewidth(lw)

                # Jittered scatter points
                for mean_val in means:
                    jx = x_pos + random.uniform(-jitter, jitter)
                    ax.scatter(jx, mean_val, color=color, s=sc, alpha=0.8,
                               zorder=5, linewidths=0)

        ax.set_title(subsample)
        ax.set_xticks(range(n_genes))
        ax.set_xticklabels(all_gene_regions, rotation=45, ha="right", fontsize=lfs - 1)
        ax.set_xlim(-0.5, n_genes - 0.5)
        ax.set_ylabel("Weighted mean n_reads")
        ax.ticklabel_format(useOffset=False, axis="y")
        # ax.grid(True, linestyle="--", alpha=0.4, axis="y")

    legend_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=center_colors[c],
               markersize=lfs, label=c)
        for c in center_names
    ]
    # fig.suptitle(
    #     "Weighted mean n_reads by gene region and CenterName (pr_scaling=MLE)", y=1.02
    # )
    fig.tight_layout()
    fig.subplots_adjust(right=0.82)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.83, 0.5), fontsize=lfs)
    filename = "gene_nreads_violin.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Plot 4 — Per-position PP_thr vs SA accuracy diff histogram by gene region
# ---------------------------------------------------------------------------

def gene_acc_diff_hist(pos_run_diffs, run_metadata, all_genes):
    """
    Histogram of PP_thresh − SA accuracy diff per gene_region panel.
    Only positions where the per-run mean diff > 0 are included.
    A position appearing in multiple subsamples is collapsed to a single observation
    (mean diff across subsamples).

    y-axis : mean count of unique positions per sample within each CenterName.
    x-axis : accuracy difference bins (0, 1].
    Color  : CenterName.
    Panels : one per gene_region (5 cols × ceil(n_genes/5) rows).
    """
    center_names  = sorted({meta["CenterName"] for meta in run_metadata.values()})
    center_colors = {c: cm.tab10(i / 10) for i, c in enumerate(center_names)}
    run_to_center = {run: meta["CenterName"] for run, meta in run_metadata.items()}

    # mean acc diff per (pos, run); filter to > 0; group by (run, gene)
    run_gene_diffs = {}  # run -> gene -> [mean_diff, ...]
    for pos, data in pos_run_diffs.items():
        gene = data["gene"]
        for run, diffs in data["runs"].items():
            mean_diff = sum(d[0] for d in diffs) / len(diffs)
            if mean_diff > 0:
                run_gene_diffs.setdefault(run, {}).setdefault(gene, []).append(mean_diff)

    ncols      = 3
    nrows      = 4
    lfs        = 9
    lw         = 1.5
    n_bins     = _DIFF_HIST_N_BINS
    vmin, vmax = 0.0, 1.0
    width      = (vmax - vmin) / n_bins
    bin_centers = [vmin + (i + 0.5) * width for i in range(n_bins)]

    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3.5 * nrows))
    axes_flat = axes.flatten()

    n_centers  = len(center_names)
    bar_width  = width * 0.9 / n_centers
    offsets    = [(i - (n_centers - 1) / 2) * bar_width for i in range(n_centers)]

    for ax_idx, gene in enumerate(all_genes):
        ax = axes_flat[ax_idx]
        for ci, center in enumerate(center_names):
            runs_here = [r for r, c in run_to_center.items()
                         if c == center and r in run_gene_diffs]
            if not runs_here:
                continue
            per_run = [
                _hist_counts(run_gene_diffs[run].get(gene, []), n_bins, vmin, vmax)
                for run in runs_here
            ]
            mean_counts = [
                sum(rc[i] for rc in per_run) / len(per_run)
                for i in range(n_bins)
            ]
            x_pos = [bc + offsets[ci] for bc in bin_centers]
            ax.bar(x_pos, mean_counts, width=bar_width,
                   color=center_colors[center], label=center)
        ax.set_title(gene, fontsize=lfs + 1)
        ax.set_xlabel("PP_thr \u2212 SA accuracy", fontsize=lfs)
        ax.set_ylabel("Mean unique pos / sample", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)

    for ax_idx in range(len(all_genes), nrows * ncols):
        axes_flat[ax_idx].set_visible(False)

    legend_handles = [
        Line2D([0], [0], color=center_colors[c], linewidth=lw * 2, label=c)
        for c in center_names
    ]
    # fig.suptitle(
    #     "PP_thr vs SA accuracy diff by gene region (pr_scaling=MLE, diff > 0 only)",
    #     fontsize=lfs + 1
    # )
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.2)
    fig.legend(handles=legend_handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.15), fontsize=lfs, ncol=len(center_names))
    filename = "gene_acc_diff_hist.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


def gene_cr_diff_hist(pos_run_diffs, run_metadata, all_genes):
    """
    Histogram of PP_thresh − SA call-rate diff per gene_region panel.
    Only positions where the per-run mean diff > 0 are included.
    A position appearing in multiple subsamples is collapsed to a single observation
    (mean diff across subsamples).

    y-axis : mean count of unique positions per sample within each CenterName.
    x-axis : call-rate difference bins (0, 1].
    Color  : CenterName.
    Panels : one per gene_region (3 cols × 4 rows).
    """
    center_names  = sorted({meta["CenterName"] for meta in run_metadata.values()})
    center_colors = {c: cm.tab10(i / 10) for i, c in enumerate(center_names)}
    run_to_center = {run: meta["CenterName"] for run, meta in run_metadata.items()}

    # mean cr diff per (pos, run); filter to > 0; group by (run, gene)
    run_gene_diffs = {}  # run -> gene -> [mean_diff, ...]
    for pos, data in pos_run_diffs.items():
        gene = data["gene"]
        for run, diffs in data["runs"].items():
            mean_diff = sum(d[1] for d in diffs) / len(diffs)
            if mean_diff > 0:
                run_gene_diffs.setdefault(run, {}).setdefault(gene, []).append(mean_diff)

    ncols      = 3
    nrows      = 4
    lfs        = 9
    lw         = 1.5
    n_bins     = _DIFF_HIST_N_BINS
    vmin, vmax = 0.0, 1.0
    width      = (vmax - vmin) / n_bins
    bin_centers = [vmin + (i + 0.5) * width for i in range(n_bins)]

    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3.5 * nrows))
    axes_flat = axes.flatten()

    n_centers  = len(center_names)
    bar_width  = width * 0.9 / n_centers
    offsets    = [(i - (n_centers - 1) / 2) * bar_width for i in range(n_centers)]

    for ax_idx, gene in enumerate(all_genes):
        ax = axes_flat[ax_idx]
        for ci, center in enumerate(center_names):
            runs_here = [r for r, c in run_to_center.items()
                         if c == center and r in run_gene_diffs]
            if not runs_here:
                continue
            per_run = [
                _hist_counts(run_gene_diffs[run].get(gene, []), n_bins, vmin, vmax)
                for run in runs_here
            ]
            mean_counts = [
                sum(rc[i] for rc in per_run) / len(per_run)
                for i in range(n_bins)
            ]
            x_pos = [bc + offsets[ci] for bc in bin_centers]
            ax.bar(x_pos, mean_counts, width=bar_width,
                   color=center_colors[center], label=center)
        ax.set_title(gene, fontsize=lfs + 1)
        ax.set_xlabel("PP_thr − SA call rate", fontsize=lfs)
        ax.set_ylabel("Mean unique pos / sample", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)

    for ax_idx in range(len(all_genes), nrows * ncols):
        axes_flat[ax_idx].set_visible(False)

    legend_handles = [
        Line2D([0], [0], color=center_colors[c], linewidth=lw * 2, label=c)
        for c in center_names
    ]
    # fig.suptitle(
    #     "PP_thr vs SA call-rate diff by gene region (pr_scaling=MLE, diff > 0 only)",
    #     fontsize=lfs + 1
    # )
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.2)
    fig.legend(handles=legend_handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.15), fontsize=lfs, ncol=len(center_names))
    filename = "gene_cr_diff_hist.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


def gene_acc_diff_kde(pos_run_diffs, run_metadata, all_genes):
    """
    Violin plot of PP_thresh − SA accuracy diff per gene_region panel.
    All diffs included (no sign filter). Violin width scales with mean unique
    positions per sample for that (gene, CenterName).

    y-axis : PP_thr − SA accuracy diff
    x-axis : CenterName (one violin per center per panel)
    Color  : CenterName
    Panels : one per gene_region (3 cols × 4 rows)
    """
    center_names  = sorted({meta["CenterName"] for meta in run_metadata.values()})
    center_colors = {c: cm.tab10(i / 10) for i, c in enumerate(center_names)}
    run_to_center = {run: meta["CenterName"] for run, meta in run_metadata.items()}

    ncols = 4
    nrows = (len(all_genes) + ncols - 1) // ncols
    lfs   = 9
    lw    = 1.5
    lms   = 6
    base_half_width = 0.4

    # Collect per-(gene, center): diffs and per-run unique-position counts
    # Each (pos, run) contributes one value: mean diff across subsamples.
    gene_center_diffs = {}   # (gene, center) -> [diff, ...]
    run_gene_n_pos    = {}   # run -> gene -> n_unique_positions (for width)

    for pos, data in pos_run_diffs.items():
        gene = data["gene"]
        for run, subsample_diffs in data["runs"].items():
            center = run_to_center.get(run)
            if center is None:
                continue
            mean_diff = sum(d[0] for d in subsample_diffs) / len(subsample_diffs)
            gene_center_diffs.setdefault((gene, center), []).append(mean_diff)
            run_gene_n_pos.setdefault(run, {})
            run_gene_n_pos[run][gene] = run_gene_n_pos[run].get(gene, 0) + 1

    # Mean unique positions per run for each (gene, center)
    gene_center_n_pos = {}
    for run, gene_counts in run_gene_n_pos.items():
        center = run_to_center.get(run)
        if center is None:
            continue
        for gene, count in gene_counts.items():
            gene_center_n_pos.setdefault((gene, center), []).append(count)

    global_max_n_pos = max(
        (sum(v) / len(v) for v in gene_center_n_pos.values() if v),
        default=1.0,
    )

    fig, axes = plt.subplots(nrows, ncols, figsize=(4.6 * PLOT_NCOLS, 4 * nrows + 1.5))
    axes_flat = axes.flatten()

    for ax_idx, gene in enumerate(all_genes):
        ax = axes_flat[ax_idx]
        ax.axhline(0, color="gray", linewidth=0.8, linestyle="--", zorder=1)

        for ci, center in enumerate(center_names):
            key = (gene, center)
            diffs     = gene_center_diffs.get(key, [])
            n_pos_list = gene_center_n_pos.get(key, [])
            color     = center_colors[center]

            mean_n_pos   = sum(n_pos_list) / len(n_pos_list) if n_pos_list else 0
            width_factor = mean_n_pos / global_max_n_pos if global_max_n_pos > 0 else 0
            half_width   = base_half_width * width_factor

            if len(diffs) >= 2 and half_width > 0:
                kde     = gaussian_kde(diffs)
                y_grid  = np.linspace(min(diffs), max(diffs), 200)
                density = kde(y_grid)
                density = density / density.max() * half_width
                ax.fill_betweenx(y_grid, ci - density, ci + density,
                                 color=color, alpha=0.7, zorder=3)
            elif diffs:
                ax.scatter([ci], [diffs[0]], color=color, s=30, zorder=4)

            if diffs:
                med = statistics.median(diffs)
                ax.hlines(med, ci - half_width, ci + half_width,
                          color="white", linewidth=1.5, zorder=5)

        ax.set_title(gene, fontsize=lfs + 1)
        ax.set_ylabel("PP_thr − SA accuracy", fontsize=lfs)
        ax.set_xticks(range(len(center_names)))
        ax.set_xticklabels(center_names, rotation=45, ha="right", fontsize=lfs - 1)
        ax.tick_params(labelsize=lfs - 1)

    for ax_idx in range(len(all_genes), nrows * ncols):
        axes_flat[ax_idx].set_visible(False)

    legend_handles = [
        Line2D([0], [0], marker="s", color="w", markerfacecolor=center_colors[c],
               markersize=lms, label=c)
        for c in center_names
    ]

    # fig.suptitle(...)
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.15)
    fig.legend(handles=legend_handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.12), fontsize=lfs, ncol=len(center_names))
    filename = "gene_acc_diff_kde.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Gene × n_reads call rate CSV
# ---------------------------------------------------------------------------

def write_gene_nreads_csv(gene_nreads_stats, gene_nreads_thr_stats, mle_mode_t_idx,
                          filename="gene_nreads_callrate.csv"):
    """
    Write a tidy CSV with per-(subsample, gene_region, n_reads, run) call rates
    for SA and PP_thr (pr_scaling=MLE only).

    Columns: subsample, gene_region, n_reads, run, call_rate_SA, call_rate_PP_thr

    call_rate_SA     = cr_sum_SA / n_total
    call_rate_PP_thr = n_passing / n_total  (0.0 if run absent from threshold bucket)
    Denominator n_total = total observations in that (subsample, gene_region,
    n_reads_cat, run) bucket (across all positions/subsamples-within-run that
    contributed to it).
    """
    if mle_mode_t_idx is None:
        print("write_gene_nreads_csv: mle_mode_t_idx is None, skipping.")
        return

    rows = []
    for subsample in SUBSAMPLE_ORDER:
        if subsample not in gene_nreads_stats:
            continue
        for gene_region, nr_dict in gene_nreads_stats[subsample].items():
            for nr_cat, method_dict in nr_dict.items():
                n_reads_val = int(nr_cat[2:])
                thr_by_run  = gene_nreads_thr_stats[subsample][gene_region][nr_cat][mle_mode_t_idx]
                for run, (acc_sum_sa, cr_sum_sa, n_total) in method_dict["SA"].items():
                    call_rate_sa = cr_sum_sa / n_total if n_total > 0 else float("nan")
                    if run in thr_by_run:
                        _, _, n_passing = thr_by_run[run]
                        call_rate_pp = n_passing / n_total if n_total > 0 else float("nan")
                    else:
                        call_rate_pp = 0.0
                    rows.append({
                        "subsample":       subsample,
                        "gene_region":     gene_region,
                        "n_reads":         n_reads_val,
                        "run":             run,
                        "call_rate_SA":    call_rate_sa,
                        "call_rate_PP_thr": call_rate_pp,
                    })

    with open(filename, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=["subsample", "gene_region", "n_reads", "run",
                           "call_rate_SA", "call_rate_PP_thr"]
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Written {filename}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    rebuild = "--rebuild" in sys.argv
    # --rebuild forces both caches; --rebuild-replicates forces only the (small,
    # independent) replicate cache without touching the main one.
    rebuild_replicates = rebuild or "--rebuild-replicates" in sys.argv

    # 1. Load metadata (small CSVs — always reloaded)
    run_metadata        = load_sample_metadata(SAMPLE_METADATA_PATH)
    pos_filter             = load_filter_metadata(FILTER_METADATA_PATH)
    pos_gene, gene_lengths = load_gene_metadata(GENE_METADATA_PATH)
    filter_lengths         = compute_filter_lengths(pos_filter)

    # 2. Read + aggregate (or restore from cache)
    if not rebuild and os.path.exists(CACHE_PATH):
        print(f"Loading cache from {CACHE_PATH} (use --rebuild to force re-read) ...")
        with open(CACHE_PATH, "rb") as _f:
            _cache = pickle.load(_f)
        stats                 = _cache["stats"]
        threshold_stats       = _cache["threshold_stats"]
        mean_stats            = _cache["mean_stats"]
        mean_thr_stats        = _cache["mean_thr_stats"]
        mean_filter_stats     = _cache["mean_filter_stats"]
        mean_filter_thr_stats = _cache["mean_filter_thr_stats"]
        mean_gene_stats       = _cache["mean_gene_stats"]
        mean_gene_thr_stats   = _cache["mean_gene_thr_stats"]
        all_genes             = _cache["all_genes"]
        crossover             = _cache["crossover"]
        mle_mode_t_idx        = _cache["mle_mode_t_idx"]
        nreads_stats          = _cache["nreads_stats"]
        nreads_thr_stats      = _cache["nreads_thr_stats"]
        gene_nreads_stats     = _cache["gene_nreads_stats"]
        gene_nreads_thr_stats = _cache["gene_nreads_thr_stats"]
    else:
        if rebuild:
            print("--rebuild: re-reading all condition files ...")
        stats            = {}; threshold_stats  = {}
        filter_stats     = {}; filter_thr_stats = {}
        gene_stats       = {}; gene_thr_stats   = {}
        mean_stats       = {}; mean_thr_stats   = {}
        mean_filter_stats = {}; mean_filter_thr_stats = {}
        mean_gene_stats  = {}; mean_gene_thr_stats = {}
        crossover        = {}
        all_genes        = []
        nreads_stats          = None
        nreads_thr_stats      = None
        gene_nreads_stats     = None
        gene_nreads_thr_stats = None

        for condition, filepath in CONDITIONS.items():
            s, ts, fs, fts, gs, gts, nrs, nrts, gnrs, gnrts = read_one_condition(
                condition, filepath, pos_filter, pos_gene
            )
            stats[condition]            = s
            threshold_stats[condition]  = ts
            filter_stats[condition]     = fs
            filter_thr_stats[condition] = fts
            gene_stats[condition]       = gs
            gene_thr_stats[condition]   = gts
            if nrs is not None:
                nreads_stats          = nrs
                nreads_thr_stats      = nrts
                gene_nreads_stats     = gnrs
                gene_nreads_thr_stats = gnrts

            ms, mts = aggregate_stats({condition: s}, {condition: ts})
            mean_stats.update(ms)
            mean_thr_stats.update(mts)

            mfs, mfts = aggregate_filter_stats({condition: fs}, {condition: fts}, filter_lengths)
            mean_filter_stats.update(mfs)
            mean_filter_thr_stats.update(mfts)

            mgs, mgts, all_genes = aggregate_gene_stats(
                {condition: gs}, {condition: gts}, gene_lengths
            )
            mean_gene_stats.update(mgs)
            mean_gene_thr_stats.update(mgts)

            crossover.update(find_pp_sa_crossover(
                {condition: ms[condition]}, {condition: mts[condition]}
            ))

        write_crossover_csv(crossover)
        mle_mode_t_idx = _mode_crossover_threshold(crossover["pr_scaling=MLE"])

        print(f"Saving cache to {CACHE_PATH} ...")
        with open(CACHE_PATH, "wb") as _f:
            pickle.dump({
                "stats":                 stats,
                "threshold_stats":       threshold_stats,
                "mean_stats":            mean_stats,
                "mean_thr_stats":        mean_thr_stats,
                "mean_filter_stats":     mean_filter_stats,
                "mean_filter_thr_stats": mean_filter_thr_stats,
                "mean_gene_stats":       mean_gene_stats,
                "mean_gene_thr_stats":   mean_gene_thr_stats,
                "all_genes":             all_genes,
                "crossover":             crossover,
                "mle_mode_t_idx":        mle_mode_t_idx,
                "nreads_stats":          nreads_stats,
                "nreads_thr_stats":      nreads_thr_stats,
                "gene_nreads_stats":     gene_nreads_stats,
                "gene_nreads_thr_stats": gene_nreads_thr_stats,
            }, _f)

    # 3. pos_run_diffs always recomputed (depends on mle_mode_t_idx; recomputing
    #    ensures correctness if the crossover threshold changes across runs)
    pos_run_diffs = read_mle_per_position_diffs(
        CONDITIONS["pr_scaling=MLE"], pos_gene, mle_mode_t_idx
    )

    # 3b. Replicate data (sub20_only/) — separate cache from the main data above,
    #     so this can be rebuilt independently (see REPLICATE_CACHE_PATH).
    if not rebuild_replicates and os.path.exists(REPLICATE_CACHE_PATH):
        print(f"Loading replicate cache from {REPLICATE_CACHE_PATH} "
              f"(use --rebuild-replicates to force re-read) ...")
        with open(REPLICATE_CACHE_PATH, "rb") as _f:
            _rep_cache = pickle.load(_f)
        gene_rep_stats     = _rep_cache["gene_rep_stats"]
        gene_rep_thr_stats = _rep_cache["gene_rep_thr_stats"]
    else:
        if rebuild_replicates:
            print("--rebuild-replicates: re-reading replicate files ...")
        gene_rep_stats, gene_rep_thr_stats = read_replicate_data(pos_gene)

        print(f"Saving replicate cache to {REPLICATE_CACHE_PATH} ...")
        with open(REPLICATE_CACHE_PATH, "wb") as _f:
            pickle.dump({
                "gene_rep_stats":     gene_rep_stats,
                "gene_rep_thr_stats": gene_rep_thr_stats,
            }, _f)

    # 4. Plots (standard)
    #all_curves(mean_stats, mean_thr_stats)
    #pp_conditions(mean_stats, mean_thr_stats)  # merged into sa_pp_split for now
    sa_pp(mean_stats, mean_thr_stats)
    sa_pp_1v5(mean_stats, mean_thr_stats)
    #sa_pp_mle_only(mean_stats, mean_thr_stats, crossover=crossover)  # merged into sa_pp_split for now
    #sa_pp_split(mean_stats, mean_thr_stats, crossover=crossover)
    sample_metadata(stats, threshold_stats, run_metadata)
    sample_metadata_1v5(stats, threshold_stats, run_metadata)
    quality_flag(mean_filter_stats, mean_filter_thr_stats)
    quality_flag_1v5(mean_filter_stats, mean_filter_thr_stats)
    gene_region(mean_gene_stats, mean_gene_thr_stats, all_genes)
    gene_region_1v5(mean_gene_stats, mean_gene_thr_stats, all_genes)
    #nreads_acc_diff(gene_nreads_stats, gene_nreads_thr_stats, all_genes, mle_mode_t_idx, run_metadata)
    #write_gene_nreads_csv(gene_nreads_stats, gene_nreads_thr_stats, mle_mode_t_idx)
    #gene_nreads_violin(gene_nreads_stats, run_metadata)
    #gene_acc_diff_hist(pos_run_diffs, run_metadata, all_genes)
    #gene_cr_diff_hist(pos_run_diffs, run_metadata, all_genes)
    #gene_acc_diff_kde(pos_run_diffs, run_metadata, all_genes)
    replicate_acc_diff(gene_rep_stats, gene_rep_thr_stats, all_genes, mle_mode_t_idx, run_metadata)
