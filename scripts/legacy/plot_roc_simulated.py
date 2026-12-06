import csv
import math
import os
import pickle
import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from compare_nucleotides import compare_nucleotides

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

CONDITIONS = {
    "pr_scaling=0.0":   "all_sim_calls_pr_scaling0.0_precise.txt",
    "pr_scaling=0.001": "all_sim_calls_pr_scaling0.001_precise.txt",
    "pr_scaling=MLE":   "all_sim_calls_pr_scalingMLE_precise.txt",
}

METHODS = ["SA", "PR", "LL", "PP"]

# Known depth values — ordering is by numeric value after "sub" (see _depth_sort_key)
SUBSAMPLE_ORDER = ["sub0.8", "sub1", "sub3", "sub5", "sub10", "sub20", "full"]

# Expressed as linear probabilities (used for display/labeling via _fmt_threshold).
# PP_val in the call files is log10(probability) as of the "_precise" file format
# (see THRESHOLDS_LOG10 below) — comparisons against PP_val must use that list, not
# this one, since deltas below ~1e-15 cannot be represented as distinct linear floats.
# Geometric grid in delta = 1-t: 1x/5x steps per decade from delta=1e-15 (the
# float64/log10 precision floor) down through delta=1e-1, plus t=0.0 kept as an
# explicit sentinel ("always passes"). Same formula/rationale as plot_roc.py's
# THRESHOLDS — see that file for the full derivation notes.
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
# cancellation for t extremely close to 1.
THRESHOLDS_LOG10 = [_log10_threshold(t) for t in THRESHOLDS]

GENOME_LENGTH = 29903

CACHE_PATH = "plot_roc_simulated_cache.pkl"

_DEPTH_MARKERS          = ["o", "s", "^", "D", "v", "p", "*"]
_ERROR_LINESTYLES       = ["-", "--", "-."]
_ERROR_BLENDS           = [1.0, 0.55, 0.15]  # darkening per sorted error_rate index
_THRESHOLD_POINT_STRIDE = 4  # plot one gradient point every this many threshold indices


# ---------------------------------------------------------------------------
# Sample name parsing
# ---------------------------------------------------------------------------

def parse_sample(sample):
    """
    Parse simulated sample name into (sample_id, error_rate, mean_depth).

    Example: "EPI_ISL_18106665_err_beta0.001.simulated_5x_cov"
      parts  :  [0]  [1]   [2]   [3]         [4]           [5] [6]
      → sample_id  = "EPI_ISL_18106665"
      → error_rate = "beta0.001"   (strip ".simulated" from parts[4])
      → mean_depth = "sub5"        (strip "x" from parts[-2], prepend "sub")
    """
    parts      = sample.split("_")
    sample_id  = "_".join(parts[0:3])
    error_rate = parts[4].replace(".simulated", "")
    mean_depth = "sub" + parts[-2].rstrip("x")
    return sample_id, error_rate, mean_depth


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


def _safe_mean(values):
    return sum(values) / len(values) if values else float("nan")


def _fmt_threshold(t):
    """Format a threshold value for display as a diamond label.
    If 1-t < 0.001 (four or more repeating 9s), use '1-Xe-Y' notation.
    Otherwise display the value as-is with trailing zeros stripped.
    """
    delta = 1.0 - t
    if delta < 0.001:
        s = f"{delta:.2e}"          # e.g. "1.00e-04", "5.00e-12"
        coeff, exp = s.split("e")
        coeff = coeff.rstrip("0").rstrip(".")
        exp_int = int(exp)
        return f"1-{coeff}e{exp_int}"   # e.g. "1-1e-4", "1-5e-12"
    return f"{t:g}"                 # e.g. "0.999", "0.5", "0.1", "0"


# ---------------------------------------------------------------------------
# Main read loop
# ---------------------------------------------------------------------------

def read_one_condition(condition, filepath):
    """
    Read one simulated call file.

    Returns
    -------
    stats[run][error_rate][mean_depth][method]    → [acc_sum, cr_sum, n]
    thr_stats[run][error_rate][mean_depth][t_idx] → [acc_sum, cr_sum, n_passing]
    """
    s  = {}
    ts = {}

    print(f"Reading {filepath} ...")

    with open(filepath, newline="") as f:
        reader = csv.reader(f)
        next(reader)

        skipped = 0
        for row in reader:
            if len(row) != 11 or any(field == "" for field in row):  # TODO: remove once confirmed clean
                skipped += 1
                continue
            try:  # TODO: remove once confirmed clean
                sample = row[0]
                gt     = row[3]
                sa     = row[4]
                pr     = row[5]
                ll     = row[6]
                pp     = row[7]
                pp_val = float(row[10])
            except ValueError:
                skipped += 1
                continue

            run, error_rate, mean_depth = parse_sample(sample)

            if run not in s:
                s[run]  = {}
                ts[run] = {}
            if error_rate not in s[run]:
                s[run][error_rate]  = {}
                ts[run][error_rate] = {}
            if mean_depth not in s[run][error_rate]:
                s[run][error_rate][mean_depth]  = {m: _new_method_acc() for m in METHODS}
                ts[run][error_rate][mean_depth] = _new_threshold_acc()

            method_scores = {
                "SA": compare_nucleotides(sa, gt),
                "PR": compare_nucleotides(pr, gt),
                "LL": compare_nucleotides(ll, gt),
                "PP": compare_nucleotides(pp, gt),
            }

            for method in METHODS:
                acc, cr = method_scores[method]
                _add_score(s[run][error_rate][mean_depth][method], acc, cr)

            pp_acc, pp_cr = method_scores["PP"]
            for t_idx in range(N_THRESHOLDS):
                if pp_val > THRESHOLDS_LOG10[t_idx]:
                    _add_score(ts[run][error_rate][mean_depth][t_idx], pp_acc, pp_cr)

    if skipped:
        print(f"  WARNING: skipped {skipped} malformed rows in {filepath}")

    return s, ts


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------

def aggregate_stats(stats, threshold_stats):
    """
    Average per-run (sample_id) stats for each (condition, error_rate, mean_depth).

    Parameters
    ----------
    stats[condition][run][error_rate][mean_depth][method]    → [acc_sum, cr_sum, n]
    threshold_stats[condition][run][error_rate][mean_depth][t_idx] → [acc_sum, cr_sum, n_passing]

    Returns
    -------
    mean_stats[condition][error_rate][mean_depth][method]    → (mean_acc, mean_cr)
    mean_thr_stats[condition][error_rate][mean_depth][t_idx] → (mean_acc, mean_cr)
    """
    mean_s  = {}
    mean_ts = {}

    for condition, run_dict in stats.items():
        mean_s[condition]  = {}
        mean_ts[condition] = {}
        thr_dict = threshold_stats[condition]

        # Discover all (error_rate, mean_depth) pairs present in the data
        pairs = {
            (error_rate, mean_depth)
            for run, err_d in run_dict.items()
            for error_rate, dep_d in err_d.items()
            for mean_depth in dep_d
        }

        for error_rate, mean_depth in pairs:
            mean_s[condition].setdefault(error_rate, {})[mean_depth] = {}
            mean_ts[condition].setdefault(error_rate, {})[mean_depth] = {}

            runs = [
                r for r in run_dict
                if error_rate in run_dict[r] and mean_depth in run_dict[r][error_rate]
            ]

            for method in METHODS:
                run_accs, run_crs = [], []
                for run in runs:
                    acc_sum, cr_sum, n = run_dict[run][error_rate][mean_depth][method]
                    if n > 0:
                        run_accs.append(acc_sum / cr_sum if cr_sum > 0 else float("nan"))
                        run_crs.append(cr_sum / GENOME_LENGTH)
                mean_s[condition][error_rate][mean_depth][method] = (
                    _safe_mean(run_accs), _safe_mean(run_crs)
                )

            for t_idx in range(N_THRESHOLDS):
                run_accs, run_crs = [], []
                for run in runs:
                    if (run not in thr_dict
                            or error_rate not in thr_dict[run]
                            or mean_depth not in thr_dict[run][error_rate]):
                        continue
                    acc_sum, cr_sum, n_passing = thr_dict[run][error_rate][mean_depth][t_idx]
                    run_crs.append(n_passing / GENOME_LENGTH)
                    if n_passing > 0:
                        run_accs.append(acc_sum / n_passing)
                mean_ts[condition][error_rate][mean_depth][t_idx] = (
                    _safe_mean(run_accs), _safe_mean(run_crs)
                )

    return mean_s, mean_ts


# ---------------------------------------------------------------------------
# Crossover analysis
# ---------------------------------------------------------------------------

def find_pp_sa_crossover(mean_stats, mean_thr_stats):
    """
    For each (condition, error_rate, mean_depth), find the least stringent threshold
    (highest index, lowest value) at which PP accuracy > SA accuracy.

    Returns
    -------
    crossover[condition][error_rate][mean_depth] = (threshold_value, threshold_idx)
        or (None, None) if PP never exceeds SA.
    """
    crossover = {}
    for condition, err_dict in mean_stats.items():
        crossover[condition] = {}
        for error_rate, dep_dict in err_dict.items():
            crossover[condition][error_rate] = {}
            for mean_depth, method_dict in dep_dict.items():
                sa_acc, _ = method_dict.get("SA", (float("nan"), float("nan")))
                result = (None, None)
                for t_idx in range(N_THRESHOLDS - 1, -1, -1):
                    pp_acc, _ = mean_thr_stats[condition][error_rate][mean_depth].get(
                        t_idx, (float("nan"), float("nan"))
                    )
                    if pp_acc > sa_acc:
                        result = (THRESHOLDS[t_idx], t_idx)
                        break
                crossover[condition][error_rate][mean_depth] = result
    return crossover


def write_crossover_csv(crossover, filename="sim_pp_sa_crossover.csv"):
    rows = []
    for condition, err_dict in crossover.items():
        for error_rate, dep_dict in err_dict.items():
            for mean_depth, (thr_val, t_idx) in dep_dict.items():
                rows.append({
                    "condition":     condition,
                    "error_rate":    error_rate,
                    "mean_depth":    mean_depth,
                    "threshold":     thr_val,
                    "threshold_idx": t_idx,
                })
    with open(filename, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=["condition", "error_rate", "mean_depth",
                           "threshold", "threshold_idx"]
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Written {filename}")


# ---------------------------------------------------------------------------
# Plot: SA vs PP accuracy by error rate and depth
# ---------------------------------------------------------------------------

def _depth_sort_key(d):
    if d == "full":
        return float("inf")
    try:
        return float(d[3:])  # strip leading "sub"
    except ValueError:
        return float("inf")


def _fmt_depth(d):
    """Format mean_depth label for panel titles: 'sub5' → 'mean depth = 5x'."""
    if d == "full":
        return "full"
    return f"mean depth = {d[3:]}x"


def _cond_colors():
    """Return {condition: RGB color} using tab10, indexed by CONDITIONS order."""
    cmap = cm.tab10
    return {c: cmap.colors[i % len(cmap.colors)] for i, c in enumerate(CONDITIONS)}


def _darken(color, blend):
    """Blend an RGB/RGBA color toward black. blend=1.0 → original, blend=0.0 → black."""
    return tuple(c * blend for c in color[:3])


def _lerp_to_black(color, fraction):
    """fraction=0 → original color; fraction=1 → black."""
    return tuple(c * (1.0 - fraction) for c in color[:3])


# Fixed real-world (inch) size for the sa_pp-family gradient bars, so they
# render identically small regardless of the enclosing figure's own size —
# this is what lets sim_sa_pp_1v5.pdf (~9.5in tall, two stacked error_rate
# blocks) match plot_roc.py's sa_pp_1v5.pdf (4in tall) despite the very
# different overall figure heights. Same values as plot_roc.py's constants.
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
    figure-level placement (rect in figure fractions). bar_w/bar_h/gap are
    already-converted fractions (see _place_pp_gradient_bars).
    Mirrors plot_roc.py's _draw_pp_gradient_bars."""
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
    """Draw the sa_pp-family gradient bars, horizontally left-aligned to
    `legend`'s left edge, vertically centered on the midpoint of the topmost
    panel as a whole. `panel_axes` is the sequence of Axes making up that one
    panel — sim_sa_pp_1v5 has no y-axis break, so this is a single-element
    sequence containing that one unbroken axis (plot_roc.py's sa_pp/sa_pp_1v5
    instead pass (ax_top, ax_bottom), since there "the panel" means the union
    of both halves of the broken axis, not just the top half). Rather than
    positioned relative to the legend's own height, which made the offset
    hard to predict since it moved whenever the legend's entry count
    changed. Bar size is fixed in real inches (_GRADIENT_BAR_*_IN) and
    converted to the target's own fraction units using its actual rendered
    size, guaranteeing the bars come out the same absolute size as
    plot_roc.py's sa_pp_1v5.pdf despite this figure's much taller overall
    size. Mirrors plot_roc.py's _place_pp_gradient_bars."""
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
    breaking on. Ported from plot_roc.py — see that file for the derivation."""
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
    top's min), since no clean break exists between them. Ported from
    plot_roc.py — see that file for the derivation."""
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


def plot_sim_accuracy(mean_stats, mean_thr_stats, condition):
    """
    SA scatter points + full PP threshold curves per error_rate.

    Panels  : one per mean_depth (ordered by SUBSAMPLE_ORDER).
    Color   : error_rate.
    SA      : circle scatter point.
    PP      : curve through all thresholds.
    Output  : sim1_{condition_str}.pdf
    """
    lw  = 1.5
    sc  = 60
    lfs = 8
    lms = 6

    cond_s   = mean_stats.get(condition, {})
    cond_ts  = mean_thr_stats.get(condition, {})

    error_rates = sorted(cond_s.keys())
    all_depths  = sorted(
        {d for ed in cond_s.values() for d in ed},
        key=_depth_sort_key,
    )

    cmap = cm.tab10
    error_colors = {e: cmap.colors[i % len(cmap.colors)] for i, e in enumerate(error_rates)}

    n_panels = len(all_depths)
    ncols = min(3, n_panels)
    nrows = (n_panels + ncols - 1) // ncols

    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(4.6 * ncols, 4 * nrows),
                             squeeze=False)
    axes_flat = axes.flatten()

    for ax_idx, mean_depth in enumerate(all_depths):
        ax = axes_flat[ax_idx]
        for error_rate in error_rates:
            if error_rate not in cond_s or mean_depth not in cond_s[error_rate]:
                continue
            color = error_colors[error_rate]

            # SA scatter point
            sa_acc, sa_cr = cond_s[error_rate][mean_depth].get(
                "SA", (float("nan"), float("nan"))
            )
            ax.scatter([sa_cr], [sa_acc], c=[color], marker="o", s=sc,
                       zorder=3, linewidths=lw * 0.5)

            # PP threshold curve
            pp_crs  = []
            pp_accs = []
            for ti in range(N_THRESHOLDS):
                pp_acc, pp_cr = cond_ts[error_rate][mean_depth].get(
                    ti, (float("nan"), float("nan"))
                )
                pp_accs.append(pp_acc)
                pp_crs.append(pp_cr)
            ax.plot(pp_crs, pp_accs, color=color, linewidth=lw, zorder=2)

        ax.set_title(_fmt_depth(mean_depth), fontsize=lfs + 1)
        ax.set_xlabel("Call rate", fontsize=lfs)
        ax.set_ylabel("Accuracy", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)

    for ax_idx in range(n_panels, nrows * ncols):
        axes_flat[ax_idx].set_visible(False)

    # Legend: error_rate colors, then method glyphs
    legend_handles = [
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=error_colors[e], markersize=lms, label=e)
        for e in error_rates
    ]
    legend_handles += [
        Line2D([0], [0], marker="o", color="gray", linestyle="None",
               markersize=lms, label="SA"),
        Line2D([0], [0], color="gray", linewidth=lw, label="PP curve"),
    ]

    condition_str = condition.replace("=", "_").replace(".", "p")
    # fig.suptitle(f"SA and PP accuracy vs call rate ({condition})", fontsize=lfs + 2)
    fig.tight_layout()
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)

    filename = f"sim1_{condition_str}.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"Written {filename}")


def plot_sim_accuracy_by_error_rate(mean_stats, mean_thr_stats):
    """
    SA scatter points + full PP threshold curves per error_rate.

    Rows    : one per condition (pr_scaling=0.0 top, pr_scaling=0.001 bottom).
    Cols    : one per error_rate (3 columns).
    Color   : mean_depth (ordered numerically).
    SA      : circle scatter point.
    PP      : curve through all thresholds.
    Output  : sim2.pdf
    """
    lw  = 1.5
    sc  = 60
    lfs = 8
    lms = 6

    # Discover error_rates and depths across all conditions
    all_error_rates = sorted({
        er for c in CONDITIONS if c in mean_stats
        for er in mean_stats[c]
    })
    all_depths = sorted({
        d for c in CONDITIONS if c in mean_stats
        for er_d in mean_stats[c].values()
        for d in er_d
    }, key=_depth_sort_key)

    cmap = cm.tab10
    depth_colors = {d: cmap.colors[i % len(cmap.colors)] for i, d in enumerate(all_depths)}

    nrows = len(CONDITIONS)
    ncols = len(all_error_rates)

    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(4.6 * ncols * 1.1, 4 * nrows),
                             squeeze=False)

    for row, condition in enumerate(CONDITIONS):
        cond_s   = mean_stats.get(condition, {})
        cond_ts  = mean_thr_stats.get(condition, {})

        for col, error_rate in enumerate(all_error_rates):
            ax = axes[row, col]

            for mean_depth in all_depths:
                if error_rate not in cond_s or mean_depth not in cond_s[error_rate]:
                    continue
                color = depth_colors[mean_depth]

                # SA scatter point
                sa_acc, sa_cr = cond_s[error_rate][mean_depth].get(
                    "SA", (float("nan"), float("nan"))
                )
                ax.scatter([sa_cr], [sa_acc], c=[color], marker="o", s=sc,
                           zorder=3, linewidths=lw * 0.5)

                # PP threshold curve
                pp_crs, pp_accs = [], []
                for ti in range(N_THRESHOLDS):
                    pp_acc, pp_cr = cond_ts[error_rate][mean_depth].get(
                        ti, (float("nan"), float("nan"))
                    )
                    pp_accs.append(pp_acc)
                    pp_crs.append(pp_cr)
                ax.plot(pp_crs, pp_accs, color=color, linewidth=lw, zorder=2)

            ax.set_title(error_rate, fontsize=lfs + 1)
            ax.set_xlabel("Call rate", fontsize=lfs)
            # Row label on leftmost panel only
            if col == 0:
                ax.set_ylabel(f"{condition}\n\nAccuracy", fontsize=lfs)
            else:
                ax.set_ylabel("Accuracy", fontsize=lfs)
            ax.tick_params(labelsize=lfs - 1)

    # Legend: mean_depth colors, then method glyphs
    legend_handles = [
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=depth_colors[d], markersize=lms, label=d)
        for d in all_depths
    ]
    legend_handles += [
        Line2D([0], [0], marker="o", color="gray", linestyle="None",
               markersize=lms, label="SA"),
        Line2D([0], [0], color="gray", linewidth=lw, label="PP curve"),
    ]

    # fig.suptitle("SA and PP accuracy vs call rate", fontsize=lfs + 2)
    fig.tight_layout()
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)

    filename = "sim2.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"Written {filename}")


def plot_sim_accuracy_by_error_rate_a(mean_stats, mean_thr_stats):
    """
    SA scatter points + full PP threshold curves per error_rate; both conditions overlaid.

    Cols    : one per error_rate.
    Color   : pr_scaling condition.
    Shape   : mean_depth (subsample); gradient from light (less stringent) to dark
              (more stringent) on PP curves, spaced every _THRESHOLD_POINT_STRIDE.
    SA      : single scatter point per (condition, depth).
    Output  : sim2a_accuracy_by_error_rate.pdf
    """
    lw  = 1.5
    sc  = 60
    dia = 40
    lfs = 8
    lms = 6

    cond_cols = _cond_colors()

    all_error_rates = sorted({
        er for c in CONDITIONS if c in mean_stats
        for er in mean_stats[c]
    })
    all_depths = sorted({
        d for c in CONDITIONS if c in mean_stats
        for er_d in mean_stats[c].values()
        for d in er_d
    }, key=_depth_sort_key)

    depth_mrk = {d: _DEPTH_MARKERS[i % len(_DEPTH_MARKERS)]
                 for i, d in enumerate(all_depths)}

    ncols = len(all_error_rates)
    fig, axes = plt.subplots(1, ncols,
                             figsize=(4.6 * ncols * 1.1, 4),
                             sharex=True, sharey=True,
                             squeeze=False)

    for col, error_rate in enumerate(all_error_rates):
        ax = axes[0, col]
        for condition in CONDITIONS:
            color    = cond_cols[condition]
            cond_s   = mean_stats.get(condition, {})
            cond_ts  = mean_thr_stats.get(condition, {})
            if error_rate not in cond_s:
                continue

            for mean_depth in all_depths:
                if mean_depth not in cond_s[error_rate]:
                    continue
                marker = depth_mrk[mean_depth]

                # SA scatter point
                sa_acc, sa_cr = cond_s[error_rate][mean_depth].get(
                    "SA", (float("nan"), float("nan"))
                )
                ax.scatter([sa_cr], [sa_acc], color=color, marker=marker, s=sc,
                           zorder=5)

                # PP threshold curve
                pp_crs, pp_accs = [], []
                for ti in range(N_THRESHOLDS):
                    pp_acc, pp_cr = cond_ts[error_rate][mean_depth].get(
                        ti, (float("nan"), float("nan"))
                    )
                    pp_accs.append(pp_acc)
                    pp_crs.append(pp_cr)
                ax.plot(pp_crs, pp_accs, color=color, linewidth=lw, zorder=2)

                # gradient subsample-shaped markers every stride
                for ti in range(0, N_THRESHOLDS, _THRESHOLD_POINT_STRIDE):
                    fraction = 1 - ti / (N_THRESHOLDS - 1)
                    pt_color = _lerp_to_black(color, fraction)
                    ax.scatter(pp_crs[ti], pp_accs[ti],
                               color=pt_color, marker=marker, s=dia, zorder=3)

        ax.set_title(error_rate, fontsize=lfs + 1)
        ax.set_xlabel("Call rate", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)

    axes[0, 0].set_ylabel("Accuracy", fontsize=lfs)

    legend_handles = [
        Line2D([0], [0], color=cond_cols[c], linewidth=lw, label=f"PP {c}")
        for c in CONDITIONS
    ]
    legend_handles += [
        Line2D([0], [0], marker=depth_mrk[d], color="w", markerfacecolor="gray",
               markersize=lms, label=d)
        for d in all_depths
    ]
    legend_handles += [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="gray",
               markersize=lms, label="SA"),
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=(0.6, 0.6, 0.6), markersize=lms,
               label="← less stringent threshold"),
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=(0.05, 0.05, 0.05), markersize=lms,
               label="more stringent threshold →"),
    ]

    # fig.suptitle("SA and PP accuracy vs call rate", fontsize=lfs + 2)
    fig.tight_layout()
    fig.subplots_adjust(right=0.75)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.76, 0.5), fontsize=lfs)

    filename = "sim2a_accuracy_by_error_rate.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"Written {filename}")


def plot_sim_pp_curves(mean_thr_stats):
    """
    PP threshold curves only; panels by mean_depth.

    Panels   : 2 rows × 4 cols (mean_depth); sized to match sim4.
    Color    : pr_scaling condition.
    Linestyle: error_rate.
    Gradient markers: threshold direction (circle, condition color → black).
    Output   : sim3_pp_curves.pdf
    """
    lw  = 1.5
    dia = 40
    lfs = 8
    lms = 6

    cond_cols = _cond_colors()

    all_error_rates = sorted({
        er for c in CONDITIONS if c in mean_thr_stats
        for er in mean_thr_stats[c]
    })
    all_depths = sorted({
        d for c in CONDITIONS if c in mean_thr_stats
        for er_d in mean_thr_stats[c].values()
        for d in er_d
    }, key=_depth_sort_key)

    error_ls = {e: _ERROR_LINESTYLES[i % len(_ERROR_LINESTYLES)]
                for i, e in enumerate(all_error_rates)}

    ncols = 4
    nrows = 2
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(4.6 * ncols, 4 * nrows),
                             squeeze=False)
    axes_flat = axes.flatten()

    for ax_idx, mean_depth in enumerate(all_depths):
        ax = axes_flat[ax_idx]
        for condition in CONDITIONS:
            if condition not in mean_thr_stats:
                continue
            color   = cond_cols[condition]
            cond_ts = mean_thr_stats[condition]

            for error_rate in all_error_rates:
                if error_rate not in cond_ts or mean_depth not in cond_ts[error_rate]:
                    continue
                ls = error_ls[error_rate]

                pp_crs, pp_accs = [], []
                for ti in range(N_THRESHOLDS):
                    pp_acc, pp_cr = cond_ts[error_rate][mean_depth].get(
                        ti, (float("nan"), float("nan"))
                    )
                    pp_accs.append(pp_acc)
                    pp_crs.append(pp_cr)
                ax.plot(pp_crs, pp_accs, color=color, linestyle=ls, linewidth=lw, zorder=2)

                for ti in range(0, N_THRESHOLDS, _THRESHOLD_POINT_STRIDE):
                    fraction = 1 - ti / (N_THRESHOLDS - 1)
                    pt_color = _lerp_to_black(color, fraction)
                    ax.scatter(pp_crs[ti], pp_accs[ti],
                               color=pt_color, marker="o", s=dia, zorder=3)

        ax.set_title(_fmt_depth(mean_depth), fontsize=lfs + 1)
        ax.set_xlabel("Mean call rate", fontsize=lfs)
        ax.set_ylabel("Mean accuracy", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)

    for ax_idx in range(len(all_depths), nrows * ncols):
        axes_flat[ax_idx].set_visible(False)

    # Legend: condition lines + error_rate linestyles + threshold direction hint
    legend_handles = [
        Line2D([0], [0], color=cond_cols[c], linewidth=lw, label=f"PP {c}")
        for c in CONDITIONS if c in mean_thr_stats
    ]
    legend_handles += [
        Line2D([0], [0], color="gray", linestyle=error_ls[e], linewidth=lw, label=e)
        for e in all_error_rates
    ]
    legend_handles += [
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=(0.6, 0.6, 0.6), markersize=lms,
               label="← less stringent threshold"),
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=(0.05, 0.05, 0.05), markersize=lms,
               label="more stringent threshold →"),
    ]

    # fig.suptitle("PP accuracy vs call rate", fontsize=lfs + 2)
    fig.tight_layout()
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)

    filename = "sim3_pp_curves.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"Written {filename}")


def plot_sim3_focused(mean_thr_stats, error_rate="beta0.007"):
    """
    Focused version of sim3 for a single error_rate.

    Panels   : 2 rows × 4 cols (mean_depth); sized to match sim4.
    Color    : pr_scaling condition.
    Gradient markers: threshold direction (circle, condition color → black).
    Output   : sim3_focused_{error_rate}.pdf
    """
    lw  = 1.5
    dia = 40
    lfs = 8
    lms = 6

    cond_cols = _cond_colors()

    all_depths = sorted({
        d for c in CONDITIONS if c in mean_thr_stats
        for er_d in mean_thr_stats[c].values()
        for d in er_d
    }, key=_depth_sort_key)

    ncols = 4
    nrows = 2
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(4.6 * ncols, 4 * nrows),
                             squeeze=False)
    axes_flat = axes.flatten()

    for ax_idx, mean_depth in enumerate(all_depths):
        ax = axes_flat[ax_idx]
        for condition in CONDITIONS:
            if condition not in mean_thr_stats:
                continue
            color   = cond_cols[condition]
            cond_ts = mean_thr_stats[condition]
            if error_rate not in cond_ts or mean_depth not in cond_ts[error_rate]:
                continue

            pp_crs, pp_accs = [], []
            for ti in range(N_THRESHOLDS):
                pp_acc, pp_cr = cond_ts[error_rate][mean_depth].get(
                    ti, (float("nan"), float("nan"))
                )
                pp_accs.append(pp_acc)
                pp_crs.append(pp_cr)
            ax.plot(pp_crs, pp_accs, color=color, linewidth=lw, zorder=2)

            for ti in range(0, N_THRESHOLDS, _THRESHOLD_POINT_STRIDE):
                fraction = 1 - ti / (N_THRESHOLDS - 1)
                pt_color = _lerp_to_black(color, fraction)
                ax.scatter(pp_crs[ti], pp_accs[ti],
                           color=pt_color, marker="o", s=dia, zorder=3)

        ax.set_title(_fmt_depth(mean_depth), fontsize=lfs + 1)
        ax.set_xlabel("Mean call rate", fontsize=lfs)
        ax.set_ylabel("Mean accuracy", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)

    for ax_idx in range(len(all_depths), nrows * ncols):
        axes_flat[ax_idx].set_visible(False)

    legend_handles = [
        Line2D([0], [0], color=cond_cols[c], linewidth=lw, label=f"PP {c}")
        for c in CONDITIONS if c in mean_thr_stats
    ]
    legend_handles += [
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=(0.6, 0.6, 0.6), markersize=lms,
               label="← less stringent threshold"),
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=(0.05, 0.05, 0.05), markersize=lms,
               label="more stringent threshold →"),
    ]

    # fig.suptitle(...)
    fig.tight_layout()
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)

    er_str   = error_rate.replace(".", "p")
    filename = f"sim3_focused_{er_str}.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"Written {filename}")


def plot_sim4_accuracy_by_depth(mean_stats, mean_thr_stats, crossover):
    """
    SA scatter points + full PP threshold curves; panels by mean_depth.
    Analogue of plot2_sample_metadata in plot_roc.py.

    Panels   : 2 rows × 4 cols (mean_depth, ordered by SUBSAMPLE_ORDER).
    Color    : error_rate.
    PP       : pr_scaling=MLE only; full threshold curve + labeled crossover-threshold diamond per (error_rate, subsample).
    SA       : single scatter point (pr_scaling=MLE).
    Output   : sim4_accuracy_by_depth.pdf
    """
    lw  = 1.5
    sc  = 60
    lfs = 8
    lms = 6

    condition_mle = "pr_scaling=MLE"
    cond_s  = mean_stats.get(condition_mle, {})
    cond_ts = mean_thr_stats.get(condition_mle, {})

    error_rates = sorted(cond_s.keys())
    all_depths  = sorted(
        {d for ed in cond_s.values() for d in ed},
        key=_depth_sort_key,
    )

    cmap = cm.tab10
    error_colors = {e: cmap.colors[i % len(cmap.colors)] for i, e in enumerate(error_rates)}

    cov_mle = crossover.get(condition_mle, {})

    n_panels = len(all_depths)
    ncols    = 4
    nrows    = 2

    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(4.6 * ncols, 4 * nrows),
                             squeeze=False)
    axes_flat = axes.flatten()

    for ax_idx, mean_depth in enumerate(all_depths):
        ax = axes_flat[ax_idx]
        for error_rate in error_rates:
            if error_rate not in cond_s or mean_depth not in cond_s[error_rate]:
                continue
            color = error_colors[error_rate]

            sa_acc, sa_cr = cond_s[error_rate][mean_depth].get(
                "SA", (float("nan"), float("nan"))
            )
            ax.scatter([sa_cr], [sa_acc], color=color, marker="o", s=sc, zorder=5)

            pp_crs, pp_accs = [], []
            for ti in range(N_THRESHOLDS):
                pp_acc, pp_cr = cond_ts[error_rate][mean_depth].get(
                    ti, (float("nan"), float("nan"))
                )
                pp_accs.append(pp_acc)
                pp_crs.append(pp_cr)
            ax.plot(pp_crs, pp_accs, color=color, linewidth=lw, zorder=2)

            thr_val, t_idx = cov_mle.get(error_rate, {}).get(mean_depth, (None, None))
            if t_idx is not None:
                m_acc, m_cr = cond_ts[error_rate][mean_depth].get(
                    t_idx, (float("nan"), float("nan"))
                )
                ax.scatter([m_cr], [m_acc], color=color, marker="D", s=sc, zorder=6)
                if m_acc == m_acc and m_cr == m_cr:  # not nan
                    ax.annotate(
                        _fmt_threshold(thr_val),
                        xy=(m_cr, m_acc),
                        xytext=(4, 4),
                        textcoords="offset points",
                        fontsize=lfs - 3,
                        color=color,
                        va="bottom",
                    )

        ax.set_title(_fmt_depth(mean_depth), fontsize=lfs + 1)
        ax.set_xlabel("Call rate", fontsize=lfs)
        ax.set_ylabel("Accuracy", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)

    for ax_idx in range(n_panels, nrows * ncols):
        axes_flat[ax_idx].set_visible(False)

    legend_handles = [
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=error_colors[e], markersize=lms, label=e)
        for e in error_rates
    ]
    legend_handles.append(
        Line2D([0], [0], marker="o", color="w", markerfacecolor="gray",
               markersize=lms, label="SA")
    )
    legend_handles.append(
        Line2D([0], [0], marker="D", color="w", markerfacecolor="gray",
               markersize=lms, label="PP crossover thr")
    )

    # fig.suptitle("SA and PP accuracy vs call rate (pr_scaling=MLE)", fontsize=lfs + 2)
    fig.tight_layout()
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)

    filename = "sim4_accuracy_by_depth.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"Written {filename}")


# ---------------------------------------------------------------------------
# Sim4 focused (single error_rate)
# ---------------------------------------------------------------------------

def plot_sim4_focused(mean_stats, mean_thr_stats, crossover,
                      error_rate="beta0.007"):
    """
    Focused version of sim4 for a single error_rate.

    Panels   : 2 rows × 4 cols (mean_depth, ordered by SUBSAMPLE_ORDER).
    Color    : same as in plot_sim4_accuracy_by_depth for consistency.
    PP       : pr_scaling=0.001 only; full threshold curve + labeled crossover diamond.
    SA       : single scatter point (pr_scaling=0.001).
    Output   : sim4_focused_{error_rate}.pdf
    """
    lw  = 1.5
    sc  = 60
    lfs = 8
    lms = 6

    condition_001 = "pr_scaling=0.001"
    cond_s  = mean_stats.get(condition_001, {})
    cond_ts = mean_thr_stats.get(condition_001, {})

    if error_rate not in cond_s:
        print(f"plot_sim4_focused: '{error_rate}' not found, skipping.")
        return

    color_sa = "black"
    color_pp = "tab:green"

    all_depths = sorted(
        {d for d in cond_s.get(error_rate, {})},
        key=_depth_sort_key,
    )

    cov_001 = crossover.get(condition_001, {})

    n_panels = len(all_depths)
    ncols    = 4
    nrows    = 2

    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(4.6 * ncols, 4 * nrows),
                             squeeze=False)
    axes_flat = axes.flatten()

    for ax_idx, mean_depth in enumerate(all_depths):
        ax = axes_flat[ax_idx]

        sa_acc, sa_cr = cond_s[error_rate][mean_depth].get(
            "SA", (float("nan"), float("nan"))
        )
        ax.scatter([sa_cr], [sa_acc], color=color_sa, marker="o", s=sc, zorder=5)

        pp_crs, pp_accs = [], []
        for ti in range(N_THRESHOLDS):
            pp_acc, pp_cr = cond_ts[error_rate][mean_depth].get(
                ti, (float("nan"), float("nan"))
            )
            pp_accs.append(pp_acc)
            pp_crs.append(pp_cr)
        ax.plot(pp_crs, pp_accs, color=color_pp, linewidth=lw, zorder=2)

        thr_val, t_idx = cov_001.get(error_rate, {}).get(mean_depth, (None, None))
        if t_idx is not None:
            m_acc, m_cr = cond_ts[error_rate][mean_depth].get(
                t_idx, (float("nan"), float("nan"))
            )
            ax.scatter([m_cr], [m_acc], color=color_pp, marker="D", s=sc, zorder=6)
            if m_acc == m_acc and m_cr == m_cr:  # not nan
                ax.annotate(
                    _fmt_threshold(thr_val),
                    xy=(m_cr, m_acc),
                    xytext=(4, 4),
                    textcoords="offset points",
                    fontsize=lfs - 3,
                    color=color_pp,
                    va="bottom",
                )

        ax.set_title(_fmt_depth(mean_depth), fontsize=lfs + 1)
        ax.set_xlabel("Call rate", fontsize=lfs)
        ax.set_ylabel("Accuracy", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)

    for ax_idx in range(n_panels, nrows * ncols):
        axes_flat[ax_idx].set_visible(False)

    legend_handles = [
        Line2D([0], [0], color=color_pp, linewidth=lw, label="PP"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=color_sa,
               markersize=lms, label="SA"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="gray",
               markersize=lms, label="PP crossover thr"),
    ]

    # fig.suptitle(...)
    fig.tight_layout(w_pad=2.0)
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)

    er_str   = error_rate.replace(".", "p")
    filename = f"sim4_focused_{er_str}.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"Written {filename}")


def plot_sim4_merged(mean_stats, mean_thr_stats,
                     error_rate="beta0.007"):
    """
    Both conditions overlaid on the same panels; focused on one error_rate.

    Panels   : 2 rows × 4 cols (mean_depth).
    Color    : pr_scaling condition.
    SA       : single black circle per panel (condition-independent; taken from
               first condition since SA does not vary with pr_scaling).
    PP       : one curve per condition; pr_scaling=0.001 gets 6 labeled diamonds
               at fixed thresholds (0, 0.5, 0.8, 0.99, 0.99999, ~1.0);
               pr_scaling=0.0 gets one unlabeled diamond at the most stringent thr.
    Output   : sim4_merged_{error_rate}.pdf
    """
    lw  = 1.5
    sc  = 60
    lfs = 8
    lms = 6

    cond_cols  = _cond_colors()
    first_cond = next(iter(CONDITIONS))

    if not any(error_rate in mean_stats.get(c, {}) for c in CONDITIONS):
        print(f"plot_sim4_merged: '{error_rate}' not found in any condition, skipping.")
        return

    all_depths = sorted({
        d
        for c in CONDITIONS
        for d in mean_stats.get(c, {}).get(error_rate, {})
    }, key=_depth_sort_key)

    ncols = 4
    nrows = 2
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(4.6 * ncols, 4 * nrows),
                             squeeze=False)
    axes_flat = axes.flatten()

    for ax_idx, mean_depth in enumerate(all_depths):
        ax = axes_flat[ax_idx]

        # SA: condition-independent — draw once using first condition's values
        first_ms = mean_stats.get(first_cond, {})
        if error_rate in first_ms and mean_depth in first_ms[error_rate]:
            sa_acc, sa_cr = first_ms[error_rate][mean_depth].get(
                "SA", (float("nan"), float("nan"))
            )
            ax.scatter([sa_cr], [sa_acc], color="black", marker="o", s=sc, zorder=5)

        for condition, color in cond_cols.items():
            if error_rate not in mean_stats.get(condition, {}):
                continue
            if mean_depth not in mean_stats[condition][error_rate]:
                continue
            cond_ts = mean_thr_stats.get(condition, {})

            pp_crs, pp_accs = [], []
            for ti in range(N_THRESHOLDS):
                pp_acc, pp_cr = cond_ts[error_rate][mean_depth].get(
                    ti, (float("nan"), float("nan"))
                )
                pp_accs.append(pp_acc)
                pp_crs.append(pp_cr)
            ax.plot(pp_crs, pp_accs, color=color, linewidth=lw, zorder=2)

            thr_indices = [0, 14, 32] if condition == "pr_scaling=0.001" else [0]
            # per-index (x_pts, y_pts, ha, va) for pr_scaling=0.001; bottom row uses
            # tighter offsets for index 14 since the wider xlim gives less headroom
            _offsets_001 = {
                0:  ( 4, -8, "left",  "top"),
                14: ( 4,  4, "left",  "bottom") if ax_idx < ncols else (-4, -8, "right", "top"),
                32: (-4,  4, "right", "bottom") if ax_idx < ncols else (-4, -6, "right", "top"),
            }
            for ti in thr_indices:
                m_acc, m_cr = cond_ts[error_rate][mean_depth].get(
                    ti, (float("nan"), float("nan"))
                )
                ax.scatter([m_cr], [m_acc], color=color, marker="D", s=sc, zorder=6)
                if m_acc == m_acc and m_cr == m_cr:
                    if condition == "pr_scaling=0.001":
                        xo, yo, ha, va = _offsets_001[ti]
                    else:
                        # pr_scaling=0.0, index 0: top panels above-right, bottom panels above-left
                        xo, yo, ha, va = (4, 4, "left", "bottom") if ax_idx < ncols else (-4, 4, "right", "bottom")
                    ax.annotate(
                        _fmt_threshold(THRESHOLDS[ti]),
                        xy=(m_cr, m_acc),
                        xytext=(xo, yo),
                        textcoords="offset points",
                        fontsize=lfs - 3,
                        color=color,
                        ha=ha,
                        va=va,
                    )

        ax.set_title(_fmt_depth(mean_depth), fontsize=lfs + 1)
        ax.set_xlabel("Mean call rate", fontsize=lfs)
        ax.set_ylabel("Mean accuracy", fontsize=lfs)
        ax.tick_params(labelsize=lfs - 1)
        if ax_idx < ncols:
            ax.set_ylim(bottom=0.9980)
        else:
            ax.set_ylim(bottom=0.999)

    for ax_idx in range(len(all_depths), nrows * ncols):
        axes_flat[ax_idx].set_visible(False)

    # Shared x limits: data runs 0–1 (call rate), small margin beyond 1.0
    for i in range(len(all_depths)):
        axes_flat[i].set_xlim(0, 1.05)

    legend_handles = [
        Line2D([0], [0], color=cond_cols[c], linewidth=lw, label=f"PP {c}")
        for c in CONDITIONS
    ]
    legend_handles += [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="black",
               markersize=lms, label="SA"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="gray",
               markersize=lms, label="PP threshold"),
    ]

    # fig.suptitle(...)
    fig.tight_layout(w_pad=2.0)
    fig.subplots_adjust(right=0.78)
    fig.legend(handles=legend_handles, loc="center left",
               bbox_to_anchor=(0.79, 0.5), fontsize=lfs)

    er_str   = error_rate.replace(".", "p")
    filename = f"sim4_merged_{er_str}.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"Written {filename}")


# ---------------------------------------------------------------------------
# Sim SA/PP 1v5 — simulated-data analogue of plot_roc.py's sa_pp_1v5
# ---------------------------------------------------------------------------

# Same per-panel width/height as plot_roc.py's sa_pp_1v5 panels (that script's
# _SA_PP_PANEL_WIDTH = (4.6 * PLOT_NCOLS * 0.8) / (2 + 0.64) with PLOT_NCOLS=4,
# and its sa_pp_1v5 figure height = 4 * PLOT_NROWS with PLOT_NROWS=1) — kept as
# literal values here since plot_roc.py's PLOT_NROWS/PLOT_NCOLS constants
# aren't available in this file.
_SA_PP_PANEL_WIDTH = (4.6 * 4 * 0.8) / (2 + 0.64)
_SA_PP_PANEL_HEIGHT = 4.0


def sim_sa_pp_1v5(mean_stats, mean_thr_stats):
    """
    SA + PP curves excluding pr_scaling=0.001, no PR/LL — simulated-data
    analogue of plot_roc.py's sa_pp_1v5.

    2x2 panel grid: rows = error_rate (beta0.001 top block, beta0.007 bottom
    block), columns = mean_depth (sub1 left, sub5 right). Unlike sa_pp_1v5,
    each panel here is a single (unbroken) axis — no y-axis break. Panel
    width and height match plot_roc.py's sa_pp_1v5 panels exactly
    (_SA_PP_PANEL_WIDTH / _SA_PP_PANEL_HEIGHT), and the same wspace (0.3) is
    used between columns, so the overall figure width equals sa_pp_1v5's;
    the figure is taller only because of the second error_rate row (plus the
    gap between blocks for the block label). Each block's y-range is
    computed independently (not shared across both blocks), since the two
    error rates can sit at very different overall accuracy levels — two
    separate GridSpecs, one per block, positioned at different top/bottom
    figure-fraction ranges (converted from inch-based block heights/margins
    so panel size stays fixed in inches regardless of block count).

    Every threshold plotted as a point, gradient condition color (least
    stringent) → black (most stringent), threaded together by a connecting
    line in the condition's base color (plain line, not gradient — the
    gradient lives on the points). SA gets its own color (tab10 index 1,
    otherwise unused since pr_scaling=0.001 is excluded). The legend's PP
    entries are a zero-length line+diamond proxy in the condition's color (so
    the swatch shows both the line and the marker at once), and SA's legend
    entry is likewise just its circle (_SA_MARKER). Every panel has exactly
    one depth, so (unlike sa_pp's multi-subsample panels) no marker/linestyle
    is needed to disambiguate — one fixed marker/style throughout, and one
    shared legend for the whole figure (all four panels produce identical
    labeled handles), placed fully outside the plotted area (not drifting
    over the rightmost panel — see the gridspec's right= margin below).
    Rather than a hand-labeled "PP threshold (low/high)" proxy legend entry,
    each condition gets its own vertical gradient colorbar-style strip
    (_draw_pp_gradient_bars, placed via _place_pp_gradient_bars), left-aligned
    under that SA/PP legend but vertically centered on the top block's panel
    midpoint, labeled with the actual threshold values (via _fmt_threshold)
    rather than "least/most stringent" text -- same convention as
    plot_roc.py's sa_pp_1v5, including matching the bars' absolute (inch)
    size despite this figure being much taller overall.

    Output: sim_sa_pp_1v5.pdf
    """
    error_rate_blocks = ("beta0.001", "beta0.007")
    _ERROR_RATE_LABELS = {"beta0.001": "Low error rate", "beta0.007": "High error rate"}
    depths = ("sub1", "sub5")

    conditions = {k: v for k, v in CONDITIONS.items() if k != "pr_scaling=0.001"}
    all_condition_colors = {
        cond: col for cond, col in zip(CONDITIONS.keys(), cm.tab10.colors[:len(CONDITIONS)])
    }
    condition_colors = {c: all_condition_colors[c] for c in conditions}
    first_cond = next(iter(conditions))
    sa_color = cm.tab10.colors[1]  # unused by any plotted condition here

    sc, dia, lfs = 30, 20, 8
    _SA_MARKER = "o"
    _PP_MARKER = "D"

    n_cols = len(depths)
    n_blocks = len(error_rate_blocks)
    wspace = 0.3

    # Block layout computed in inches (panel height fixed, matching
    # sa_pp_1v5), then converted to figure fractions for add_gridspec.
    block_gap_in = 0.7      # inches between error_rate blocks, for the block label
    top_margin_in = 0.4
    bottom_margin_in = 0.45

    fig_width = _SA_PP_PANEL_WIDTH * (n_cols + (n_cols - 1) * wspace)
    fig_height = (top_margin_in + n_blocks * _SA_PP_PANEL_HEIGHT
                  + (n_blocks - 1) * block_gap_in + bottom_margin_in)
    fig = plt.figure(figsize=(fig_width, fig_height))

    last_ax = None
    top_block_ax = None  # any panel from the first (topmost) error_rate block
    for bi, error_rate in enumerate(error_rate_blocks):
        block_top_in = fig_height - top_margin_in - bi * (_SA_PP_PANEL_HEIGHT + block_gap_in)
        block_bottom_in = block_top_in - _SA_PP_PANEL_HEIGHT
        block_top = block_top_in / fig_height
        block_bottom = block_bottom_in / fig_height
        gs = fig.add_gridspec(1, n_cols, wspace=wspace,
                               left=0.08, right=0.80, top=block_top, bottom=block_bottom)

        # Precompute this block's data and its shared y-range (no break, so
        # SA + all PP conditions share one range per block).
        sa_by_depth = {}
        curves_by_depth = {}
        all_values = []
        for depth in depths:
            sa_acc, sa_cr = mean_stats.get(first_cond, {}).get(error_rate, {}).get(
                depth, {}
            ).get("SA", (float("nan"), float("nan")))
            sa_by_depth[depth] = (sa_cr, sa_acc)
            if sa_acc == sa_acc:
                all_values.append(sa_acc)

            depth_curves = []
            for condition, color in condition_colors.items():
                curve_cr, curve_acc = [], []
                cond_ts = mean_thr_stats.get(condition, {}).get(error_rate, {}).get(depth, {})
                for t_idx in range(N_THRESHOLDS):
                    acc, cr = cond_ts.get(t_idx, (float("nan"), float("nan")))
                    curve_cr.append(cr)
                    curve_acc.append(acc)
                    if acc == acc:
                        all_values.append(acc)
                depth_curves.append((condition, color, curve_cr, curve_acc))
            curves_by_depth[depth] = depth_curves

        if all_values:
            lo, hi = min(all_values), max(all_values)
            pad = (hi - lo) * 0.05 or 0.01
            ylim = (lo - pad, hi + pad)
        else:
            ylim = (0, 1)

        for col, depth in enumerate(depths):
            ax = fig.add_subplot(gs[0, col])

            sa_cr, sa_acc = sa_by_depth[depth]
            ax.scatter(sa_cr, sa_acc, marker=_SA_MARKER, color=sa_color, s=sc, zorder=5,
                       label="SA")

            for condition, color, curve_cr, curve_acc in curves_by_depth[depth]:
                pp_label = f"PP ({condition})"
                ax.plot(curve_cr, curve_acc, color=color, linewidth=1.5, zorder=4)
                ax.plot([], [], color=color, linewidth=1.5, marker=_PP_MARKER,
                        markersize=6, label=pp_label)
                for t_idx, (cr, acc) in enumerate(zip(curve_cr, curve_acc)):
                    fraction = 1 - t_idx / (N_THRESHOLDS - 1)
                    pt_color = _lerp_to_black(color, fraction)
                    ax.scatter(cr, acc, color=pt_color, marker=_PP_MARKER, s=dia, zorder=6)

            ax.set_ylim(*ylim)
            ax.set_xlim(0, 1.05)
            ax.ticklabel_format(useOffset=False)
            ax.tick_params(labelsize=lfs - 1)

            ax.set_title(_fmt_depth(depth), fontsize=lfs + 1)
            ax.set_xlabel("Mean call rate", fontsize=lfs)
            if col == 0:
                ax.set_ylabel("Mean accuracy", fontsize=lfs)

            last_ax = ax
            if bi == 0:
                top_block_ax = ax

        # Block-level label identifying the error_rate, in the gap above this
        # block's top row.
        fig.text(0.44, block_top + 0.015, _ERROR_RATE_LABELS[error_rate],
                  ha="center", fontsize=lfs + 2)

    # One shared legend for the whole figure — every panel produced identical
    # labeled handles (SA, PP per condition), so pull from whichever axis was
    # drawn last. Anchored past the panels' right edge (gridspec right=0.80
    # above) so it sits fully outside the plotted area rather than drifting
    # over the rightmost column. Gradient bars are left-aligned under this
    # legend but vertically centered on the top block's panel midpoint (see
    # _place_pp_gradient_bars), matching plot_roc.py's sa_pp_1v5.
    handles, labels = last_ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    legend = fig.legend(by_label.values(), by_label.keys(), fontsize=lfs - 1,
                         loc="upper left", bbox_to_anchor=(0.83, 0.95))
    _place_pp_gradient_bars(fig, legend, condition_colors, lfs, panel_axes=(top_block_ax,))

    filename = "sim_sa_pp_1v5.pdf"
    plt.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"Written {filename}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    rebuild = "--rebuild" in sys.argv

    if not rebuild and os.path.exists(CACHE_PATH):
        print(f"Loading cache from {CACHE_PATH} (use --rebuild to force re-read) ...")
        with open(CACHE_PATH, "rb") as _f:
            _cache = pickle.load(_f)
        stats           = _cache["stats"]
        threshold_stats = _cache["threshold_stats"]
        mean_stats      = _cache["mean_stats"]
        mean_thr_stats  = _cache["mean_thr_stats"]
        crossover       = _cache["crossover"]
    else:
        if rebuild:
            print("--rebuild: re-reading all condition files ...")
        stats           = {}
        threshold_stats = {}

        for condition, filepath in CONDITIONS.items():
            s, ts = read_one_condition(condition, filepath)
            stats[condition]           = s
            threshold_stats[condition] = ts

        mean_stats, mean_thr_stats = aggregate_stats(stats, threshold_stats)
        crossover = find_pp_sa_crossover(mean_stats, mean_thr_stats)
        write_crossover_csv(crossover)

        print(f"Saving cache to {CACHE_PATH} ...")
        with open(CACHE_PATH, "wb") as _f:
            pickle.dump({
                "stats":           stats,
                "threshold_stats": threshold_stats,
                "mean_stats":      mean_stats,
                "mean_thr_stats":  mean_thr_stats,
                "crossover":       crossover,
            }, _f)

    # TEMP: isolating sim_sa_pp_1v5 for troubleshooting — everything else
    # commented out.
    #for condition in CONDITIONS:
    #    plot_sim_accuracy(mean_stats, mean_thr_stats, condition)

    #plot_sim_accuracy_by_error_rate(mean_stats, mean_thr_stats)

    #plot_sim_accuracy_by_error_rate_a(mean_stats, mean_thr_stats)

    #plot_sim_pp_curves(mean_thr_stats)
    #plot_sim3_focused(mean_thr_stats)

    #plot_sim4_accuracy_by_depth(mean_stats, mean_thr_stats, crossover)
    #plot_sim4_focused(mean_stats, mean_thr_stats, crossover)
    #plot_sim4_merged(mean_stats, mean_thr_stats)

    sim_sa_pp_1v5(mean_stats, mean_thr_stats)
