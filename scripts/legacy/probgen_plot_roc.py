import csv
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from matplotlib.lines import Line2D
from compare_nucleotides import compare_nucleotides

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

CONDITIONS = {
    "pr_scaling=0.0":   "all_calls_pr_scaling0.0.txt",
    "pr_scaling=0.001": "all_calls_pr_scaling0.001.txt",
    "pr_scaling=MLE":   "all_calls_pr_scaling_MLE.txt",
}

METHODS = ["SA", "PR", "LL", "PP"]

SUBSAMPLE_ORDER = ["sub0.8", "sub1", "sub3", "sub5", "sub10", "sub20", "full"]

FILTER_VALUES = ["PASS", "mask", "caution"]

THRESHOLDS = [
    0.999999999999, 0.999999999995, 0.99999999999, 0.99999999995,
    0.9999999999,   0.9999999995,   0.999999999,   0.999999995,
    0.99999999,     0.99999995,     0.9999999,     0.9999995,
    0.999999,       0.999995,       0.99999,       0.9999,
    0.999,          0.99,           0.9,            0.85,
    0.8,            0.75,           0.7,            0.65,
    0.6,            0.55,           0.5,
]
N_THRESHOLDS = len(THRESHOLDS)

GENOME_LENGTH = 29903  # denominator for call_rate over all positions

SAMPLE_METADATA_PATH = "sample_sequencing_metadata.csv"  # columns: Run, CenterName, primer_scheme
FILTER_METADATA_PATH = "position_masks_metadata.csv"     # columns: pos, FILTER
GENE_METADATA_PATH   = "position_regions_metadata.csv"   # columns: pos, gene_region, gene_region_length

PLOT_NROWS, PLOT_NCOLS = 2, 3  # layout for the 6 non-full subsamples (Plot 1)

# Subset of conditions used in plots 2 and 3 (pr_scaling=0.0 excluded)
CONDITIONS_23 = {k: v for k, v in CONDITIONS.items() if k != "pr_scaling=0.0"}

LINESTYLES  = ["-", "--", "-.", ":"]          # cycle for category values in stratified plots
CAT_MARKERS = ["o", "s", "^", "D", "v", "p"] # cycle for SA markers in stratified plots

STRUCTURAL_GENES = {"Envelope", "Membrane", "Nucleocapsid", "Spike"}
GENE_REGION_TYPES = ["structural protein genes", "nonstructural genes"]

# Condition subset for plot1c (MLE only)
CONDITIONS_1C = {"pr_scaling=MLE": "all_calls_pr_scaling_MLE.txt"}

# Alluvial plot settings
ALLUVIAL_SUBSAMPLE_ORDER = ["full", "sub20", "sub10", "sub5", "sub3", "sub1", "sub0.8"]
ALLUVIAL_CONDITION       = "pr_scaling=0.0"
ALLUVIAL_PP_T_IDX        = THRESHOLDS.index(0.5)  # index 26

POSTER_RC = {
    "font.size":        13,
    "axes.titlesize":   13,
    "axes.labelsize":   13,
    "xtick.labelsize":  11,
    "ytick.labelsize":  11,
}


def _poster_name(filename):
    """Insert '_poster' before the file extension: foo.pdf → foo_poster.pdf"""
    base, ext = filename.rsplit(".", 1)
    return f"{base}_poster.{ext}"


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


# ---------------------------------------------------------------------------
# Main read loop
# ---------------------------------------------------------------------------

def read_all_files(pos_filter, pos_gene):
    """
    Read each call file once, accumulating summary statistics.

    Returns
    -------
    stats             : [condition][Run][subsample][method]        -> [acc_sum, cr_sum, n]
    threshold_stats   : [condition][Run][subsample][t_idx]         -> [acc_sum, cr_sum, n]
    filter_stats      : [condition][Run][subsample][filt][method]  -> [acc_sum, cr_sum, n]
    filter_thr_stats  : [condition][Run][subsample][filt][t_idx]   -> [acc_sum, cr_sum, n]
    gene_stats        : [condition][Run][subsample][gene][method]  -> [acc_sum, cr_sum, n]
    gene_thr_stats    : [condition][Run][subsample][gene][t_idx]   -> [acc_sum, cr_sum, n]
    """
    stats            = {c: {} for c in CONDITIONS}
    threshold_stats  = {c: {} for c in CONDITIONS}
    filter_stats     = {c: {} for c in CONDITIONS}
    filter_thr_stats = {c: {} for c in CONDITIONS}
    gene_stats       = {c: {} for c in CONDITIONS}
    gene_thr_stats   = {c: {} for c in CONDITIONS}

    for condition, filepath in CONDITIONS.items():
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
                    sample  = row[0]
                    pos     = int(float(row[1]))
                    gt      = row[3]
                    sa      = row[4]
                    pr      = row[5]
                    ll      = row[6]
                    pp      = row[7]
                    # pr_val = float(row[8])
                    # ll_val = float(row[9])
                    pp_val  = float(row[10])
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

                s   = stats[condition]
                ts  = threshold_stats[condition]
                fs  = filter_stats[condition]
                fts = filter_thr_stats[condition]
                gs  = gene_stats[condition]
                gts = gene_thr_stats[condition]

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
                    if pp_val > THRESHOLDS[t_idx]:
                        # thresholds descending: all subsequent also satisfied
                        _add_score(ts[run][subsample][t_idx], pp_acc, pp_cr)

                if filt_val not in fs[run][subsample]:
                    fs[run][subsample][filt_val]  = {m: _new_method_acc() for m in METHODS}
                    fts[run][subsample][filt_val] = _new_threshold_acc()
                for method in METHODS:
                    acc, cr = method_scores[method]
                    _add_score(fs[run][subsample][filt_val][method], acc, cr)
                for t_idx in range(N_THRESHOLDS):
                    if pp_val > THRESHOLDS[t_idx]:
                        _add_score(fts[run][subsample][filt_val][t_idx], pp_acc, pp_cr)

                if gene_val is not None:
                    if gene_val not in gs[run][subsample]:
                        gs[run][subsample][gene_val]  = {m: _new_method_acc() for m in METHODS}
                        gts[run][subsample][gene_val] = _new_threshold_acc()
                    for method in METHODS:
                        acc, cr = method_scores[method]
                        _add_score(gs[run][subsample][gene_val][method], acc, cr)
                    for t_idx in range(N_THRESHOLDS):
                        if pp_val > THRESHOLDS[t_idx]:
                            _add_score(gts[run][subsample][gene_val][t_idx], pp_acc, pp_cr)

        if skipped:
            print(f"  WARNING: skipped {skipped} malformed rows in {filepath}")

    return stats, threshold_stats, filter_stats, filter_thr_stats, gene_stats, gene_thr_stats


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
    for condition in CONDITIONS:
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
    mean_fs  = {c: {s: {} for s in SUBSAMPLE_ORDER} for c in CONDITIONS}
    mean_fts = {c: {s: {} for s in SUBSAMPLE_ORDER} for c in CONDITIONS}

    for condition in CONDITIONS:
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
        for condition in CONDITIONS
        for run_dict in gene_stats[condition].values()
        for sub_dict in run_dict.values()
        for gene in sub_dict.keys()
    })

    mean_gs  = {c: {s: {} for s in SUBSAMPLE_ORDER} for c in CONDITIONS}
    mean_gts = {c: {s: {} for s in SUBSAMPLE_ORDER} for c in CONDITIONS}

    for condition in CONDITIONS:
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
                 conditions=None,
                 poster=False):
    """
    Draw and save a 3-col × 2-row accuracy vs call-rate figure.

    Parameters
    ----------
    mean_s              : {condition: {subsample: {method: (mean_acc, mean_cr)}}}
    mean_ts             : {condition: {subsample: {t_idx:  (mean_acc, mean_cr)}}}
    show_sa             : plot SA as a single condition-independent black point.
    show_pr_ll          : plot PR (square) and LL (triangle) as single points.
    pr_ll_condition     : if set, PR/LL are drawn only for this condition key and
                          coloured black (condition-independent reference points).
                          If None and show_pr_ll=True, PR/LL are drawn per condition.
    show_threshold_points : overlay diamond markers on each PP curve at every
                          _THRESHOLD_POINT_STRIDE-th threshold, filled with a gradient
                          from condition color (high threshold) to black (low threshold).
    conditions          : dict of conditions to plot (default: all CONDITIONS). Colors
                          are always assigned by position in the full CONDITIONS dict so
                          they stay consistent across plots.
    """
    lw  = 3.0 if poster else 1.5
    sc  = 120 if poster else 60
    dia = 80  if poster else 40
    lfs = 12  if poster else 8
    lms = 10  if poster else 6

    active_conditions = conditions if conditions is not None else CONDITIONS
    plot_subsamples = [s for s in SUBSAMPLE_ORDER if s != "full"]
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
            ax.plot(curve_cr, curve_acc, color=color, linewidth=lw, label=f"PP ({condition})")

            # Threshold overlay points (diamonds, gradient condition color → black)
            if show_threshold_points:
                for t_idx in range(0, N_THRESHOLDS, _THRESHOLD_POINT_STRIDE):
                    acc, cr = mean_ts[condition][subsample].get(t_idx, (float("nan"), float("nan")))
                    fraction = 1 - t_idx / (N_THRESHOLDS - 1)
                    pt_color = _lerp_to_black(color, fraction)
                    ax.scatter(cr, acc, color=pt_color, marker="D", s=dia, zorder=6)

        # Proxy legend entries for threshold gradient (added once per panel; deduped by label)
        if show_threshold_points:
            ax.scatter(float("nan"), float("nan"), color=(0.6, 0.6, 0.6), marker="D", s=dia,
                       label="PP threshold (low, condition color)")
            ax.scatter(float("nan"), float("nan"), color="black", marker="D", s=dia,
                       label="PP threshold (high, black)")

            # PR and LL single points
            if show_pr_ll and (pr_ll_condition is None or condition == pr_ll_condition):
                pr_acc, pr_cr = mean_s[condition][subsample].get("PR", (float("nan"), float("nan")))
                ll_acc, ll_cr = mean_s[condition][subsample].get("LL", (float("nan"), float("nan")))
                pt_color = "black" if pr_ll_condition is not None else color
                pr_label = "PR" if pr_ll_condition is not None else f"PR ({condition})"
                ll_label = "LL" if pr_ll_condition is not None else f"LL ({condition})"
                ax.scatter(pr_cr, pr_acc, color=pt_color, marker="s", s=int(sc * 0.83), zorder=5,
                           label=pr_label)
                ax.scatter(ll_cr, ll_acc, color=pt_color, marker="^", s=int(sc * 0.83), zorder=5,
                           label=ll_label)

        ax.set_title(subsample)
        ax.set_xlabel("Mean call rate")
        ax.ticklabel_format(useOffset=False)
        ax.grid(True, linestyle="--", alpha=0.4)

    # y-label on left column only
    for row_ax in axes[:, 0]:
        row_ax.set_ylabel("Mean accuracy")

    handles, labels = axes_flat[-1].get_legend_handles_labels()
    by_label = dict(zip(labels, handles))

    fig.suptitle(title, y=1.02)
    fig.tight_layout()
    fig.subplots_adjust(right=0.78)
    fig.legend(by_label.values(), by_label.keys(),
               loc="center left", bbox_to_anchor=(0.79, 0.5), fontsize=lfs)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Stratified figure helper (2 rows × 6 cols: SA top, PP bottom)
# ---------------------------------------------------------------------------

def _make_figure_stratified(mean_s_by_cat, mean_ts_by_cat, cat_values, title, filename,
                            conditions=None, poster=False):
    """
    Draw a 2-row × 6-column figure for category-stratified plots.

    Top row    — SA scatter points (black; marker encodes category value).
    Bottom row — PP threshold curves (color = condition; linestyle = category value).

    Parameters
    ----------
    mean_s_by_cat  : {cat_val: {condition: {subsample: {method: (acc, cr)}}}}
    mean_ts_by_cat : {cat_val: {condition: {subsample: {t_idx:  (acc, cr)}}}}
    cat_values     : ordered list of category value labels.
    conditions     : dict of conditions to plot (default: all CONDITIONS). Colors
                     are always assigned by position in the full CONDITIONS dict so
                     they stay consistent across plots.
    """
    lw  = 3.0 if poster else 1.5
    sc  = 120 if poster else 60
    lfs = 12  if poster else 8
    lms = 10  if poster else 6

    active_conditions = conditions if conditions is not None else CONDITIONS
    plot_subsamples = [s for s in SUBSAMPLE_ORDER if s != "full"]
    all_condition_colors = {
        cond: col for cond, col in zip(CONDITIONS.keys(), cm.tab10.colors[:len(CONDITIONS)])
    }
    condition_colors = {c: all_condition_colors[c] for c in active_conditions}
    first_cond = next(iter(active_conditions))

    cat_ls  = {v: LINESTYLES[i  % len(LINESTYLES)]  for i, v in enumerate(cat_values)}
    cat_mrk = {v: CAT_MARKERS[i % len(CAT_MARKERS)] for i, v in enumerate(cat_values)}

    n_subs = len(plot_subsamples)
    fig, axes = plt.subplots(2, n_subs, figsize=(3 * n_subs, 8.05), sharey=False)

    for col, subsample in enumerate(plot_subsamples):
        ax_sa = axes[0, col]
        ax_pp = axes[1, col]

        for cat_val in cat_values:
            ms  = mean_s_by_cat[cat_val]
            mts = mean_ts_by_cat[cat_val]
            ls  = cat_ls[cat_val]
            mrk = cat_mrk[cat_val]

            # SA (top row): condition-independent, black, marker = category value
            sa_acc, sa_cr = ms[first_cond][subsample].get("SA", (float("nan"), float("nan")))
            ax_sa.scatter(sa_cr, sa_acc, color="black", marker=mrk, s=sc, zorder=5)

            # PP (bottom row): curve per condition, color = condition, linestyle = category
            for condition, color in condition_colors.items():
                curve_cr, curve_acc = [], []
                for t_idx in range(N_THRESHOLDS):
                    acc, cr = mts[condition][subsample].get(t_idx, (float("nan"), float("nan")))
                    curve_cr.append(cr)
                    curve_acc.append(acc)
                ax_pp.plot(curve_cr, curve_acc, color=color, linestyle=ls, linewidth=lw)

        ax_sa.set_title(subsample)
        ax_sa.set_xlabel("Mean call rate")
        ax_pp.set_xlabel("Mean call rate")
        ax_sa.ticklabel_format(useOffset=False)
        ax_sa.grid(True, linestyle="--", alpha=0.4)
        ax_pp.ticklabel_format(useOffset=False)
        ax_pp.grid(True, linestyle="--", alpha=0.4)

    axes[0, 0].set_ylabel("Mean accuracy")
    axes[1, 0].set_ylabel("Mean accuracy")

    # Row labels on the left
    for row_idx, row_label in enumerate(("SA", "PP")):
        axes[row_idx, 0].annotate(
            row_label, xy=(0, 0.5), xytext=(-0.4, 0.5),
            xycoords="axes fraction", textcoords="axes fraction",
            fontsize=11, fontweight="bold", ha="center", va="center", rotation=90,
        )

    # Legend: one entry per condition (colored solid line) +
    #         one entry per category value (black line+marker showing ls and mrk)
    legend_handles = []
    for condition, color in condition_colors.items():
        legend_handles.append(
            Line2D([0], [0], color=color, linewidth=lw, label=f"PP {condition}")
        )
    for cat_val in cat_values:
        legend_handles.append(
            Line2D([0], [0], color="black", linestyle=cat_ls[cat_val],
                   marker=cat_mrk[cat_val], linewidth=lw, markersize=lms, label=cat_val)
        )

    fig.suptitle(title, y=1.02)
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.2)
    fig.legend(handles=legend_handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.15), fontsize=lfs, ncol=4)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Compact stratified figure helper (3 cols × 2 rows, SA + PP on same panel)
# ---------------------------------------------------------------------------

def _make_figure_stratified_compact(mean_s_by_cat, mean_ts_by_cat, cat_values,
                                    title, filename, conditions=None, poster=False):
    """
    3-col × 2-row figure (one panel per subsample) with SA points and PP curves
    overlaid on the same axes. Color = condition, linestyle/marker = category value.

    Parameters
    ----------
    mean_s_by_cat  : {cat_val: {condition: {subsample: {method: (acc, cr)}}}}
    mean_ts_by_cat : {cat_val: {condition: {subsample: {t_idx:  (acc, cr)}}}}
    cat_values     : ordered list of category value labels.
    conditions     : dict of conditions to plot (default: all CONDITIONS).
    """
    lw  = 3.0 if poster else 1.5
    sc  = 120 if poster else 60
    lfs = 12  if poster else 8
    lms = 10  if poster else 6

    active_conditions = conditions if conditions is not None else CONDITIONS
    plot_subsamples = [s for s in SUBSAMPLE_ORDER if s != "full"]
    all_condition_colors = {
        cond: col for cond, col in zip(CONDITIONS.keys(), cm.tab10.colors[:len(CONDITIONS)])
    }
    condition_colors = {c: all_condition_colors[c] for c in active_conditions}
    first_cond = next(iter(active_conditions))

    cat_ls  = {v: LINESTYLES[i  % len(LINESTYLES)]  for i, v in enumerate(cat_values)}
    cat_mrk = {v: CAT_MARKERS[i % len(CAT_MARKERS)] for i, v in enumerate(cat_values)}

    fig, axes = plt.subplots(
        PLOT_NROWS, PLOT_NCOLS,
        figsize=(4.6 * PLOT_NCOLS, 4 * PLOT_NROWS),
        sharey=False,
    )
    axes_flat = axes.flatten()

    for ax, subsample in zip(axes_flat, plot_subsamples):
        for cat_val in cat_values:
            ms  = mean_s_by_cat[cat_val]
            mts = mean_ts_by_cat[cat_val]
            ls  = cat_ls[cat_val]
            mrk = cat_mrk[cat_val]

            # SA: condition-independent, black, marker = category value
            sa_acc, sa_cr = ms[first_cond][subsample].get("SA", (float("nan"), float("nan")))
            ax.scatter(sa_cr, sa_acc, color="black", marker=mrk, s=sc, zorder=5)

            # PP curves: color = condition, linestyle = category value
            for condition, color in condition_colors.items():
                curve_cr, curve_acc = [], []
                for t_idx in range(N_THRESHOLDS):
                    acc, cr = mts[condition][subsample].get(t_idx, (float("nan"), float("nan")))
                    curve_cr.append(cr)
                    curve_acc.append(acc)
                ax.plot(curve_cr, curve_acc, color=color, linestyle=ls, linewidth=lw)

        ax.set_title(subsample)
        ax.set_xlabel("Mean call rate")
        ax.ticklabel_format(useOffset=False)
        ax.grid(True, linestyle="--", alpha=0.4)

    for row_ax in axes[:, 0]:
        row_ax.set_ylabel("Mean accuracy")

    # Legend: one entry per condition (colored solid line) +
    #         one entry per category value (black, showing linestyle and SA marker)
    legend_handles = []
    for condition, color in condition_colors.items():
        legend_handles.append(
            Line2D([0], [0], color=color, linewidth=lw, label=f"PP {condition}")
        )
    for cat_val in cat_values:
        legend_handles.append(
            Line2D([0], [0], color="black", linestyle=cat_ls[cat_val],
                   marker=cat_mrk[cat_val], linewidth=lw, markersize=lms, label=cat_val)
        )

    fig.suptitle(title, y=1.02)
    fig.tight_layout()
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Single-panel figure helper (Plot 1a new style)
# ---------------------------------------------------------------------------

def _make_figure_single(mean_s, mean_ts, title, filename,
                        show_sa=True, show_threshold_points=False,
                        conditions=None, poster=False):
    """
    Single-panel accuracy vs call-rate figure. All subsamples overlaid on one axes.
    Color = condition, marker shape = subsample (on threshold diamonds if enabled).

    Parameters
    ----------
    mean_s  : {condition: {subsample: {method: (mean_acc, mean_cr)}}}
    mean_ts : {condition: {subsample: {t_idx:  (mean_acc, mean_cr)}}}
    show_sa : plot SA as condition-independent black points (one per subsample).
    show_threshold_points : overlay gradient diamonds every _THRESHOLD_POINT_STRIDE steps.
    conditions : dict of conditions to plot (default: all CONDITIONS).
    """
    lw  = 3.0 if poster else 1.5
    sc  = 120 if poster else 60
    dia = 80  if poster else 40
    lfs = 12  if poster else 8
    lms = 10  if poster else 6

    active_conditions = conditions if conditions is not None else CONDITIONS
    plot_subsamples = [s for s in SUBSAMPLE_ORDER if s != "full"]
    all_condition_colors = {
        cond: col for cond, col in zip(CONDITIONS.keys(), cm.tab10.colors[:len(CONDITIONS)])
    }
    condition_colors = {c: all_condition_colors[c] for c in active_conditions}
    first_cond = next(iter(active_conditions))
    sub_mrk = {s: CAT_MARKERS[i % len(CAT_MARKERS)] for i, s in enumerate(plot_subsamples)}

    fig, ax = plt.subplots(1, 1, figsize=(6, 5))

    if show_sa:
        for subsample in plot_subsamples:
            sa_acc, sa_cr = mean_s[first_cond][subsample].get("SA", (float("nan"), float("nan")))
            ax.scatter(sa_cr, sa_acc, color="black", marker=sub_mrk[subsample],
                       s=sc, zorder=5, label=f"SA ({subsample})" if subsample == plot_subsamples[0] else "_")

    for condition, color in condition_colors.items():
        for subsample in plot_subsamples:
            curve_cr, curve_acc = [], []
            for t_idx in range(N_THRESHOLDS):
                acc, cr = mean_ts[condition][subsample].get(t_idx, (float("nan"), float("nan")))
                curve_cr.append(cr)
                curve_acc.append(acc)
            ax.plot(curve_cr, curve_acc, color=color, linewidth=lw)

            if show_threshold_points:
                for t_idx in range(0, N_THRESHOLDS, _THRESHOLD_POINT_STRIDE):
                    acc, cr = mean_ts[condition][subsample].get(t_idx, (float("nan"), float("nan")))
                    fraction = 1 - t_idx / (N_THRESHOLDS - 1)
                    pt_color = _lerp_to_black(color, fraction)
                    ax.scatter(cr, acc, color=pt_color, marker=sub_mrk[subsample], s=dia, zorder=6)

    ax.set_xlabel("Mean call rate")
    ax.set_ylabel("Mean accuracy")
    ax.ticklabel_format(useOffset=False)
    ax.grid(True, linestyle="--", alpha=0.4)

    legend_handles = []
    for condition, color in condition_colors.items():
        legend_handles.append(
            Line2D([0], [0], color=color, linewidth=lw, label=f"PP {condition}")
        )
    for subsample in plot_subsamples:
        legend_handles.append(
            Line2D([0], [0], color="gray", marker=sub_mrk[subsample], markersize=lms,
                   linestyle="none", label=subsample)
        )

    fig.suptitle(title, y=1.02)
    fig.tight_layout()
    fig.subplots_adjust(right=0.72)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.73, 0.5), fontsize=lfs)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Category-colored figure helper (2 rows × 6 cols, color = category value)
# ---------------------------------------------------------------------------

def _make_figure_cat_colored(mean_s_by_cat, mean_ts_by_cat, cat_values, title, filename,
                             poster=False):
    """
    2-row × 6-column figure where color encodes category value (not condition).
    Used for single-condition plots (e.g. gene region with pr_scaling=MLE).

    Top row    — SA scatter points, color = category.
    Bottom row — PP threshold curves, color = category.

    Parameters
    ----------
    mean_s_by_cat  : {cat_val: {subsample: {method: (acc, cr)}}}
    mean_ts_by_cat : {cat_val: {subsample: {t_idx:  (acc, cr)}}}
    cat_values     : ordered list of category value labels.
    """
    lw  = 3.0 if poster else 1.5
    sc  = 120 if poster else 60
    lfs = 12  if poster else 8
    lms = 10  if poster else 5

    plot_subsamples = [s for s in SUBSAMPLE_ORDER if s != "full"]
    cmap = cm.tab20 if len(cat_values) > 10 else cm.tab10
    cat_colors = {v: cmap.colors[i % len(cmap.colors)] for i, v in enumerate(cat_values)}

    n_subs = len(plot_subsamples)
    fig, axes = plt.subplots(2, n_subs, figsize=(3 * n_subs, 8.05), sharey=False)

    for col, subsample in enumerate(plot_subsamples):
        ax_sa = axes[0, col]
        ax_pp = axes[1, col]

        for cat_val in cat_values:
            color = cat_colors[cat_val]
            ms    = mean_s_by_cat[cat_val]
            mts   = mean_ts_by_cat[cat_val]

            # SA (top row)
            sa_acc, sa_cr = ms[subsample].get("SA", (float("nan"), float("nan")))
            ax_sa.scatter(sa_cr, sa_acc, color=color, marker="o", s=sc, zorder=5)

            # PP (bottom row)
            curve_cr, curve_acc = [], []
            for t_idx in range(N_THRESHOLDS):
                acc, cr = mts[subsample].get(t_idx, (float("nan"), float("nan")))
                curve_cr.append(cr)
                curve_acc.append(acc)
            ax_pp.plot(curve_cr, curve_acc, color=color, linewidth=lw)

        ax_sa.set_title(subsample)
        ax_sa.set_xlabel("Mean call rate")
        ax_pp.set_xlabel("Mean call rate")
        ax_sa.ticklabel_format(useOffset=False)
        ax_sa.grid(True, linestyle="--", alpha=0.4)
        ax_pp.ticklabel_format(useOffset=False)
        ax_pp.grid(True, linestyle="--", alpha=0.4)

    axes[0, 0].set_ylabel("Mean accuracy")
    axes[1, 0].set_ylabel("Mean accuracy")

    for row_idx, row_label in enumerate(("SA", "PP")):
        axes[row_idx, 0].annotate(
            row_label, xy=(0, 0.5), xytext=(-0.4, 0.5),
            xycoords="axes fraction", textcoords="axes fraction",
            fontsize=11, fontweight="bold", ha="center", va="center", rotation=90,
        )

    legend_handles = [
        Line2D([0], [0], color=cat_colors[v], linewidth=lw, marker="o",
               markersize=lms, linestyle="-", label=v)
        for v in cat_values
    ]
    fig.suptitle(title, y=1.02)
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.2)
    fig.legend(handles=legend_handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.15), fontsize=lfs, ncol=4)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Plot 1 — All positions, all runs
# ---------------------------------------------------------------------------

def plot1_threshold_curves(mean_stats, mean_thr_stats, poster=False):
    _make_figure(
        mean_stats, mean_thr_stats,
        title="Accuracy vs call rate by subsample level (PP threshold sweep)",
        filename=_poster_name("plot1_threshold_curves.pdf") if poster else "plot1_threshold_curves.pdf",
        poster=poster,
    )


def plot1a_pp_conditions(mean_stats, mean_thr_stats, poster=False):
    """PP threshold curves only, all subsamples overlaid on one panel. No SA."""
    _make_figure_single(
        mean_stats, mean_thr_stats,
        title="PP accuracy vs call rate (conditions compared, all subsamples)",
        filename=_poster_name("plot1a_pp_conditions.pdf") if poster else "plot1a_pp_conditions.pdf",
        show_sa=False,
        show_threshold_points=True,
        poster=poster,
    )


def plot1b_all_methods(mean_stats, mean_thr_stats, poster=False):
    """PP curves per condition + PR/LL from pr_scaling=0.0 only (black). No SA.
    Threshold overlay diamonds on each PP curve, gradient condition color → black."""
    _make_figure(
        mean_stats, mean_thr_stats,
        title="Accuracy vs call rate by subsample level (PP by condition; PR, LL reference)",
        filename=_poster_name("plot1b_all_methods.pdf") if poster else "plot1b_all_methods.pdf",
        show_sa=False,
        show_pr_ll=True,
        pr_ll_condition="pr_scaling=0.0",
        show_threshold_points=True,
        poster=poster,
    )


def plot1c_focused(mean_stats, mean_thr_stats, poster=False):
    """pr_scaling=MLE only with SA; PR/LL from pr_scaling=0.0 as reference (black)."""
    _make_figure(
        mean_stats, mean_thr_stats,
        title="Accuracy vs call rate by subsample level (pr_scaling=MLE; PR, LL reference)",
        filename=_poster_name("plot1c_focused.pdf") if poster else "plot1c_focused.pdf",
        show_sa=True,
        show_pr_ll=True,
        pr_ll_condition="pr_scaling=0.0",
        show_threshold_points=True,
        conditions=CONDITIONS_1C,
        poster=poster,
    )


# ---------------------------------------------------------------------------
# Plot 2 — Stratification by sample metadata (CenterName, primer_scheme)
# ---------------------------------------------------------------------------

def plot2_sample_metadata(stats, threshold_stats, sample_metadata, poster=False):
    """
    For each category variable (CenterName, primer_scheme), produce one figure showing
    all category values together. Layout: 2 rows × 6 cols (SA top, PP bottom).
    Linestyle and SA marker encode category value; color encodes condition.
    Output: plot2_CenterName.pdf, plot2_primer_scheme.pdf
    """
    for cat_var in ("CenterName", "primer_scheme"):
        groups = {}
        for run, meta in sample_metadata.items():
            groups.setdefault(meta[cat_var], set()).add(run)

        cat_values = sorted(groups.keys())
        mean_s_by_cat  = {}
        mean_ts_by_cat = {}
        for cat_val in cat_values:
            mean_s_by_cat[cat_val]  = {}
            mean_ts_by_cat[cat_val] = {}
            for condition in CONDITIONS:
                ms, mts = _aggregate_for_run_subset(
                    stats[condition], threshold_stats[condition], groups[cat_val]
                )
                mean_s_by_cat[cat_val][condition]  = ms
                mean_ts_by_cat[cat_val][condition] = mts

        safe_var = cat_var.replace(" ", "_")
        base_fn = f"plot2_{safe_var}.pdf"
        _make_figure_stratified_compact(
            mean_s_by_cat, mean_ts_by_cat,
            cat_values=cat_values,
            title=f"Accuracy vs call rate stratified by {cat_var}",
            filename=_poster_name(base_fn) if poster else base_fn,
            conditions=CONDITIONS_23,
            poster=poster,
        )


# ---------------------------------------------------------------------------
# Plot 3 — Stratification by FILTER value
# ---------------------------------------------------------------------------

def plot3_filter(mean_filter_stats, mean_filter_thr_stats, poster=False):
    """
    All FILTER values on one 2×6 figure (linestyle/marker = FILTER value).
    Output: plot3_FILTER.pdf
    """
    mean_s_by_cat  = {}
    mean_ts_by_cat = {}
    for filt_val in FILTER_VALUES:
        mean_s_by_cat[filt_val]  = {
            c: {s: mean_filter_stats[c][s][filt_val] for s in SUBSAMPLE_ORDER}
            for c in CONDITIONS_23
        }
        mean_ts_by_cat[filt_val] = {
            c: {s: mean_filter_thr_stats[c][s][filt_val] for s in SUBSAMPLE_ORDER}
            for c in CONDITIONS_23
        }
    _make_figure_stratified_compact(
        mean_s_by_cat, mean_ts_by_cat,
        cat_values=FILTER_VALUES,
        title="Accuracy vs call rate stratified by FILTER",
        filename=_poster_name("plot3_FILTER.pdf") if poster else "plot3_FILTER.pdf",
        conditions=CONDITIONS_23,
        poster=poster,
    )


# ---------------------------------------------------------------------------
# Plot 3 — Stratification by gene region
# ---------------------------------------------------------------------------

def plot3_gene_region(mean_gene_stats, mean_gene_thr_stats, all_genes, poster=False):
    """
    2-row × 4-column figure. Rows = gene_region_type (structural / nonstructural).
    Columns = sub3, sub5, sub10, sub20. SA + PP on same panel. Color = gene region.
    Only pr_scaling=MLE. Output: plot3_gene_region.pdf
    """
    lw  = 3.0 if poster else 1.5
    sc  = 120 if poster else 60
    lfs = 12  if poster else 8
    lms = 10  if poster else 5

    condition = "pr_scaling=MLE"
    plot_subsamples = ["sub3", "sub5", "sub10", "sub20"]
    filename = _poster_name("plot3_gene_region.pdf") if poster else "plot3_gene_region.pdf"

    gene_to_type = {
        gene: ("structural protein genes" if gene in STRUCTURAL_GENES else "nonstructural genes")
        for gene in all_genes
    }
    genes_by_type = {t: [g for g in all_genes if gene_to_type[g] == t] for t in GENE_REGION_TYPES}

    cmap = cm.tab20 if len(all_genes) > 10 else cm.tab10
    cat_colors = {g: cmap.colors[i % len(cmap.colors)] for i, g in enumerate(all_genes)}

    n_types = len(GENE_REGION_TYPES)
    n_subs  = len(plot_subsamples)
    fig, axes = plt.subplots(
        n_types, n_subs,
        figsize=(4.6 * n_subs, 5.5 * n_types),
        sharey=False,
    )

    for row, gene_type in enumerate(GENE_REGION_TYPES):
        for col, subsample in enumerate(plot_subsamples):
            ax = axes[row, col]
            ms  = mean_gene_stats[condition][subsample]
            mts = mean_gene_thr_stats[condition][subsample]

            for gene in genes_by_type[gene_type]:
                if gene not in ms:
                    continue
                color = cat_colors[gene]

                sa_acc, sa_cr = ms[gene].get("SA", (float("nan"), float("nan")))
                ax.scatter(sa_cr, sa_acc, color=color, marker="o", s=sc, zorder=5)

                curve_cr, curve_acc = [], []
                for t_idx in range(N_THRESHOLDS):
                    acc, cr = mts[gene].get(t_idx, (float("nan"), float("nan")))
                    curve_cr.append(cr)
                    curve_acc.append(acc)
                ax.plot(curve_cr, curve_acc, color=color, linewidth=lw)

            if row == 0:
                ax.set_title(subsample)
            ax.set_xlabel("Mean call rate")
            ax.ticklabel_format(useOffset=False)
            ax.grid(True, linestyle="--", alpha=0.4)

        axes[row, 0].set_ylabel("Mean accuracy")
        axes[row, 0].annotate(
            gene_type, xy=(0, 0.5), xytext=(-0.5, 0.5),
            xycoords="axes fraction", textcoords="axes fraction",
            fontsize=9, fontweight="bold", ha="center", va="center", rotation=90,
            annotation_clip=False,
        )

    legend_handles = [
        Line2D([0], [0], color=cat_colors[g], linewidth=lw, marker="o",
               markersize=lms, linestyle="-", label=g)
        for g in all_genes
    ]
    fig.suptitle("Accuracy vs call rate by gene region (pr_scaling=MLE)", y=1.02)
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.2)
    fig.legend(handles=legend_handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.15), fontsize=lfs, ncol=4)
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Alluvial data export
# ---------------------------------------------------------------------------

def write_gene_position_counts_csv(gene_stats, gene_thr_stats, all_genes,
                                   filename="gene_position_counts.csv"):
    """
    Write a tidy CSV for alluvial plots in R.

    Columns: subsample, gene_region, method, mean_n, mean_cr_sum

    Methods:
      SA        — base SA stats from gene_stats
      PP_thr0.5 — PP threshold stats at THRESHOLDS[ALLUVIAL_PP_T_IDX] (= 0.5)

    Condition: ALLUVIAL_CONDITION (pr_scaling=0.0).
    Missing (run, subsample, gene_region) combinations are treated as 0,
    so the denominator for the mean is always the total number of runs.
    """
    condition = ALLUVIAL_CONDITION
    t_idx     = ALLUVIAL_PP_T_IDX
    all_runs  = sorted(gene_stats[condition].keys())
    n_runs    = len(all_runs)

    rows = []
    for subsample in ALLUVIAL_SUBSAMPLE_ORDER:
        for gene in all_genes:
            # SA
            sa_n = 0; sa_cr = 0
            for run in all_runs:
                sd = gene_stats[condition].get(run, {})
                if subsample in sd and gene in sd[subsample]:
                    bucket = sd[subsample][gene]["SA"]
                    sa_n  += bucket[2]
                    sa_cr += bucket[1]
            rows.append(dict(subsample=subsample, gene_region=gene, method="SA",
                             mean_n=sa_n / n_runs, mean_cr_sum=sa_cr / n_runs))

            # PP @ threshold = 0.5
            pp_n = 0; pp_cr = 0
            for run in all_runs:
                sd = gene_thr_stats[condition].get(run, {})
                if subsample in sd and gene in sd[subsample]:
                    bucket = sd[subsample][gene][t_idx]
                    pp_n  += bucket[2]
                    pp_cr += bucket[1]
            rows.append(dict(subsample=subsample, gene_region=gene, method="PP_thr0.5",
                             mean_n=pp_n / n_runs, mean_cr_sum=pp_cr / n_runs))

    with open(filename, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=["subsample", "gene_region", "method", "mean_n", "mean_cr_sum"]
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Written {filename}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    # 1. Load metadata
    sample_metadata          = load_sample_metadata(SAMPLE_METADATA_PATH)
    pos_filter               = load_filter_metadata(FILTER_METADATA_PATH)
    pos_gene, gene_lengths   = load_gene_metadata(GENE_METADATA_PATH)
    filter_lengths           = compute_filter_lengths(pos_filter)

    # 2. Read all call files (single pass each)
    (
        stats, threshold_stats,
        filter_stats, filter_thr_stats,
        gene_stats, gene_thr_stats,
    ) = read_all_files(pos_filter, pos_gene)

    # 3. Aggregate
    mean_stats,        mean_thr_stats                  = aggregate_stats(stats, threshold_stats)
    mean_filter_stats, mean_filter_thr_stats           = aggregate_filter_stats(filter_stats, filter_thr_stats, filter_lengths)
    mean_gene_stats,   mean_gene_thr_stats, all_genes  = aggregate_gene_stats(gene_stats, gene_thr_stats, gene_lengths)

    # 3b. Export alluvial data
    write_gene_position_counts_csv(gene_stats, gene_thr_stats, all_genes)

    # 4. Plots (standard)
    #plot1_threshold_curves(mean_stats, mean_thr_stats)
    #plot1a_pp_conditions(mean_stats, mean_thr_stats)
    #plot1b_all_methods(mean_stats, mean_thr_stats)
    #plot1c_focused(mean_stats, mean_thr_stats)
    #plot2_sample_metadata(stats, threshold_stats, sample_metadata)
    #plot3_filter(mean_filter_stats, mean_filter_thr_stats)
    #plot3_gene_region(mean_gene_stats, mean_gene_thr_stats, all_genes)

    # 4b. Poster versions (thicker lines, larger points, larger fonts)
    with plt.rc_context(POSTER_RC):
        plot1_threshold_curves(mean_stats, mean_thr_stats, poster=True)
        plot1a_pp_conditions(mean_stats, mean_thr_stats, poster=True)
        plot1b_all_methods(mean_stats, mean_thr_stats, poster=True)
        plot1c_focused(mean_stats, mean_thr_stats, poster=True)
        plot2_sample_metadata(stats, threshold_stats, sample_metadata, poster=True)
        plot3_filter(mean_filter_stats, mean_filter_thr_stats, poster=True)
        plot3_gene_region(mean_gene_stats, mean_gene_thr_stats, all_genes, poster=True)
