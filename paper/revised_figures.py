"""
Candidate revised main figures from the revision's calls (interim script for analysis request Q4 part B; not part
of the final repo).

    python revised_figures.py --root $OUT --out <folder> [--rebuild] [--err-scale symlog|linear]

Reads only the pr_scaling=MLE call files of the run.sh datasets under --root (real_current, real_ont, sim_custom,
sim_art, sim_gs: <dataset>/all_calls_pr_scalingMLE_precise.txt), keeps per-unit sums in a cache
(<out>/revised_figures_cache.pkl, rebuilt when a call file changes or with --rebuild), and writes:

  revised_sim_sa_pp_1v5.pdf              simulated: accuracy vs call rate, 1x and 5x; custom simulation at
                                         beta0.007, ART, GENOMICON-Seq
  revised_newaxis_sim_sa_pp_1v5.pdf      the same, y = errors per 10,000 called bases
  revised_newaxis_genome_sim_sa_pp_1v5.pdf   y = errors per 10,000 genome positions
  revised_sa_pp_1v5.pdf                  real: Illumina (real_current) and ONT, 1x and 5x
  revised_newaxis_sa_pp_1v5.pdf, revised_newaxis_genome_sa_pp_1v5.pdf
  revised_sa_pp_5v10.pdf                 real at 5x and 10x (where ONT has calls)
  revised_figures_coords.csv             every plotted point (dataset, depth, method, threshold, means, n units)

Scoring is the preprint's (compare_nucleotides; call rate over 29,903 positions; PP threshold t keeps rows with
log10 PP > log10 t). Per unit: accuracy = correct / called, errors per 10,000 called = (1 - accuracy) x 10,000,
errors per 10,000 genome positions = (called - correct) / 29,903 x 10,000. Points are means over units.

Every mean is over the units with calls at that depth. Units without calls are left out: those with no called
base (never placed with tronko) and those not called yet. The script reports, per point, how many units of the
dataset it leaves out.
"""

import argparse
import bisect
import csv
import os
import pickle
import sys

from compare_nucleotides import compare_nucleotides
from plot_common import GENOME_LENGTH, THRESHOLDS, THRESHOLDS_LOG10, N_THRESHOLDS, _fmt_threshold, _lerp_to_black

MLE_FILE = "all_calls_pr_scalingMLE_precise.txt"
RECOMMENDED = 1 - 1e-5   # phylobc's default posterior threshold
REC_IDX = min(range(N_THRESHOLDS), key=lambda i: abs(THRESHOLDS[i] - RECOMMENDED))
# THRESHOLDS_LOG10 runs from the most stringent (close to 0) down to -inf; negated it is ascending, so the
# thresholds a row passes (log10 PP > log10 t) are the indices from bisect_right(_NEG_LOG10, -log10 PP) on
_NEG_LOG10 = [-x for x in THRESHOLDS_LOG10]
CACHE_VERSION = 1

# dataset key -> folder under --root, kind, legend label, how SA was made
DATASETS = {
    "real":       ("real_current", "real", "Illumina, 81 runs",            "SA: min_coverage 3"),
    "ont":        ("real_ont",     "real", "ONT, 60 specimens (R9.4.1)",   "SA: ARTIC consensus, min depth 3"),
    "sim_custom": ("sim_custom",   "sim",  "Custom simulation, beta = 0.007", "SA: min_coverage 0"),
    "sim_art":    ("sim_art",      "sim",  "ART (MiSeq v3)",               "SA: min_coverage 0"),
    "sim_gs":     ("sim_gs",       "sim",  "GENOMICON-Seq (MiSeq 300 bp)", "SA: min_coverage 0"),
}
CUSTOM_ERROR = "beta0.007"   # the custom simulation's error rate in the main figure


# ---------------------------------------------------------------------------
# Reading

def parse_label(label, kind):
    """(unit, group, depth) of a call-file sample label; depth "sub<d>" or "full"; group = error model (sim) or "-".
    Real/ONT: <run>_sub<d> or <run>. Simulated: <EPI>_err_<model>.simulated_<d>x_cov."""
    if kind == "real":
        run, sep, d = label.partition("_sub")
        return run, "-", ("sub" + d) if sep else "full"
    unit, _, rest = label.partition("_err_")
    model, _, tail = rest.partition(".simulated_")
    depth = "sub" + tail[:-len("x_cov")] if tail.endswith("x_cov") else "full"
    return unit, model, depth


def first_passing_threshold(pp_val):
    """Index of the most stringent threshold that log10 PP passes (all looser ones pass too); N_THRESHOLDS if none."""
    if pp_val != pp_val:   # NaN: no PP base
        return N_THRESHOLDS
    return bisect.bisect_right(_NEG_LOG10, -pp_val)


def new_unit_acc():
    # SA [correct, called]; PP histograms over the first passing threshold: rows and correct sums
    return {"sa": [0.0, 0], "hist_n": [0] * (N_THRESHOLDS + 1), "hist_a": [0.0] * (N_THRESHOLDS + 1)}


def read_calls(path, kind):
    """{(group, depth): {unit: accumulator}} from one MLE call file (header + rows of 11 fields)."""
    acc, parsed, skipped = {}, {}, 0
    with open(path, newline="") as fh:
        reader = csv.reader(fh)
        next(reader)
        for row in reader:
            if len(row) != 11:
                skipped += 1
                continue
            label = row[0]
            key = parsed.get(label)
            if key is None:
                key = parsed[label] = parse_label(label, kind)
            unit, group, depth = key
            if depth == "full":   # not plotted; only records that the unit belongs to the dataset
                acc.setdefault((group, "full"), {}).setdefault(unit, None)
                continue
            try:
                pp_val = float(row[10])
            except ValueError:
                skipped += 1
                continue
            u = acc.setdefault((group, depth), {}).get(unit)
            if u is None:
                u = acc[(group, depth)][unit] = new_unit_acc()
            gt = row[3].upper()
            a, c = compare_nucleotides(row[4].upper(), gt)
            u["sa"][0] += a
            u["sa"][1] += c
            k = first_passing_threshold(pp_val)
            if k < N_THRESHOLDS:
                pa, _ = compare_nucleotides(row[7].upper(), gt)
                u["hist_n"][k] += 1
                u["hist_a"][k] += pa
    if skipped:
        print(f"  {path}: skipped {skipped} malformed rows", file=sys.stderr)
    return acc


# ---------------------------------------------------------------------------
# Per-unit metrics and means

def unit_metrics(u):
    """{"SA": metrics, "PP": [metrics per threshold]}; metrics = dict(cr, acc, err_called, err_genome)."""
    T = GENOME_LENGTH
    nan = float("nan")

    def m(correct, called):
        if called == 0:
            return {"cr": 0.0, "acc": nan, "err_called": nan, "err_genome": 0.0}
        acc = correct / called
        return {"cr": called / T, "acc": acc, "err_called": (1 - acc) * 1e4, "err_genome": (called - correct) / T * 1e4}

    pp, n, a = [], 0, 0.0
    for t in range(N_THRESHOLDS):   # a row first passing threshold k passes every t >= k
        n += u["hist_n"][t]
        a += u["hist_a"][t]
        pp.append(m(a, n))
    return {"SA": m(u["sa"][0], u["sa"][1]), "PP": pp}


def panel_means(units_acc):
    """Means over the units with calls. Returns {"SA": means, "PP": [means per threshold], "n_called": int}."""
    per_unit = [unit_metrics(u) for u in units_acc.values()]

    def mean_of(ms):
        out = {}
        for k in ("cr", "acc", "err_called", "err_genome"):
            vals = [x[k] for x in ms if x[k] == x[k]]
            out[k] = sum(vals) / len(vals) if vals else float("nan")
        return out

    return {"SA": mean_of([p["SA"] for p in per_unit]),
            "PP": [mean_of([p["PP"][t] for p in per_unit]) for t in range(N_THRESHOLDS)],
            "n_called": len(units_acc)}


# ---------------------------------------------------------------------------
# Cache

def load_data(root, out, rebuild):
    cache_path = os.path.join(out, "revised_figures_cache.pkl")
    cache = {}
    if os.path.exists(cache_path) and not rebuild:
        with open(cache_path, "rb") as fh:
            cache = pickle.load(fh)
        if cache.get("version") != CACHE_VERSION:
            cache = {}
    data, changed = {}, False
    for key, (folder, kind, _, _) in DATASETS.items():
        path = os.path.join(root, folder, MLE_FILE)
        if not os.path.exists(path):
            print(f"{key}: no {path}, left out", file=sys.stderr)
            continue
        st = os.stat(path)
        stamp = (path, st.st_size, int(st.st_mtime))
        entry = cache.get(key)
        if entry and entry["stamp"] == stamp:
            data[key] = entry["data"]
            continue
        print(f"reading {path} ...", file=sys.stderr)
        data[key] = read_calls(path, kind)
        cache[key] = {"stamp": stamp, "data": data[key]}
        changed = True
    if changed:
        cache["version"] = CACHE_VERSION
        with open(cache_path + ".tmp", "wb") as fh:
            pickle.dump(cache, fh)
        os.replace(cache_path + ".tmp", cache_path)
    return data


# ---------------------------------------------------------------------------
# Plotting

METRIC_LABELS = {
    "acc": "Accuracy (correct / called sites)",
    "err_called": "Errors per 10,000 called bases",
    "err_genome": "Errors per 10,000 genome positions",
}
LINESTYLES = ["-", "--", ":"]
SA_MARKERS = ["o", "s", "^"]
FS = 9            # base font size
SA_SIZE = 28      # scatter size of SA points
PP_MS = 3.0       # PP threshold diamonds
REC_MS = 8.0      # ring around the recommended threshold


def _method_colors():
    import matplotlib.cm as cm
    # as in the preprint figures: SA = tab10[1]; PP with pr_scaling=MLE = tab10[2]
    return cm.tab10.colors[1], cm.tab10.colors[2]


def draw_figure(series, depths, metric, filename, err_scale="symlog"):
    """series: list of (dataset label, SA note, {depth: panel_means}); one panel per depth, one row."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.cm import ScalarMappable
    from matplotlib.lines import Line2D

    sa_color, pp_color = _method_colors()
    n = len(depths)
    fig, axes = plt.subplots(1, n, figsize=(3.3 * n + 0.9, 3.1), squeeze=False)
    axes = axes[0]
    for col, (ax, depth) in enumerate(zip(axes, depths)):
        for i, (label, _, means) in enumerate(series):
            pm = means.get(depth)
            if pm is None:
                continue
            ls, mk = LINESTYLES[i % 3], SA_MARKERS[i % 3]
            xs = [p["cr"] for p in pm["PP"]]
            ys = [p[metric] for p in pm["PP"]]
            ax.plot(xs, ys, color=pp_color, linestyle=ls, linewidth=1.2, zorder=3)
            for t, (x, y) in enumerate(zip(xs, ys)):
                frac = 1 - t / (N_THRESHOLDS - 1)   # t = 0 most stringent -> black
                ax.plot(x, y, marker="D", markersize=PP_MS, color=_lerp_to_black(pp_color, frac),
                        linestyle="none", zorder=4)
            r = pm["PP"][REC_IDX]
            ax.plot(r["cr"], r[metric], marker="o", markersize=REC_MS, markerfacecolor="none",
                    markeredgecolor="black", markeredgewidth=1.1, linestyle="none", zorder=6)
            ax.scatter(pm["SA"]["cr"], pm["SA"][metric], marker=mk, s=SA_SIZE, color=sa_color,
                       edgecolor="black", linewidth=0.5, zorder=7)
        ax.set_title(f"{depth[3:]}x mean depth", fontsize=FS + 1)
        ax.set_xlabel("Call rate (called sites / 29,903)", fontsize=FS)
        if col == 0:
            ax.set_ylabel(METRIC_LABELS[metric], fontsize=FS)
        ax.tick_params(labelsize=FS - 1)
        if metric != "acc":
            if err_scale == "symlog":   # linear below 1 error per 10,000, so zero errors stay on the axis
                try:
                    ax.set_yscale("symlog", linthresh=1, linscale=0.6)
                except TypeError:          # matplotlib < 3.3
                    ax.set_yscale("symlog", linthreshy=1, linscaley=0.6)
            ax.set_ylim(bottom=0)
        ax.text(-0.16 if col == 0 else -0.1, 1.05, "abcdefgh"[col], transform=ax.transAxes,
                fontsize=FS + 3, fontweight="bold", va="bottom")
        ax.grid(alpha=0.25, linewidth=0.5)

    handles = [Line2D([], [], color="0.25", linestyle=LINESTYLES[i % 3], marker=SA_MARKERS[i % 3],
                      markerfacecolor=sa_color, markeredgecolor="black", markersize=5,
                      label=f"{label} ({note})") for i, (label, note, _) in enumerate(series)]
    handles += [
        Line2D([], [], color=sa_color, marker="o", linestyle="none", markeredgecolor="black", markersize=5,
               label="SA (point)"),
        Line2D([], [], color=pp_color, marker="D", markersize=PP_MS + 1, label="PP, prior scaling MLE (curve)"),
        Line2D([], [], color="black", marker="o", markerfacecolor="none", markersize=REC_MS - 1, linestyle="none",
               label=f"PP at {_fmt_threshold(RECOMMENDED)} (recommended)"),
    ]
    loc = "lower left" if metric == "acc" else "upper left"
    axes[0].legend(handles=handles, loc=loc, fontsize=FS - 2.5, frameon=True, framealpha=0.85,
                   handlelength=2.6, borderaxespad=0.4)

    # threshold colour bar: least stringent (t = 0, PP colour) to most stringent (black)
    colors = [_lerp_to_black(pp_color, 1 - t / (N_THRESHOLDS - 1)) for t in range(N_THRESHOLDS)][::-1]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(range(N_THRESHOLDS + 1), N_THRESHOLDS)
    fig.tight_layout(rect=(0, 0, 0.9, 1))
    cax = fig.add_axes([0.915, 0.2, 0.018, 0.62])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    ticks = [0.0, 0.9, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15]
    idx = [min(range(N_THRESHOLDS), key=lambda i: abs(THRESHOLDS[i] - t)) for t in ticks]
    cb.set_ticks([N_THRESHOLDS - 1 - i + 0.5 for i in idx])
    cb.set_ticklabels([_fmt_threshold(THRESHOLDS[i]) for i in idx])
    cb.ax.tick_params(labelsize=FS - 1)
    cb.set_label("PP threshold", fontsize=FS)
    fig.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {filename}", file=sys.stderr)


# ---------------------------------------------------------------------------

def build_series(data, keys, depths):
    series, report = [], []
    for key in keys:
        if key not in data:
            continue
        folder, kind, label, note = DATASETS[key]
        group = CUSTOM_ERROR if key == "sim_custom" else (
            "-" if kind == "real" else next((g for g, _ in data[key]), "-"))
        known = {u for (g, _), us in data[key].items() if g == group for u in us}
        means = {}
        for d in depths:
            units = data[key].get((group, d), {})
            if not units:
                continue
            means[d] = panel_means(units)
            report.append((key, d, len(units), len(known) - len(units)))
        series.append((label, note, means, key))
    return series, report


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True, help="run.sh OUT")
    ap.add_argument("--out", required=True)
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--err-scale", choices=["symlog", "linear"], default="symlog")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    data = load_data(a.root, a.out, a.rebuild)

    figures = [
        ("sim", ["sim_custom", "sim_art", "sim_gs"], ["sub1", "sub5"], "sim_sa_pp_1v5"),
        ("real", ["real", "ont"], ["sub1", "sub5"], "sa_pp_1v5"),
        ("real", ["real", "ont"], ["sub5", "sub10"], "sa_pp_5v10"),
    ]
    rows = []
    for _, keys, depths, stem in figures:
        series, report = build_series(data, keys, depths)
        for key, d, n_called, n_out in report:
            print(f"{stem}: {key} {d}: mean over {n_called} units with calls; {n_out} units of the dataset have no "
                  f"calls at this depth (left out)", file=sys.stderr)
        plot_series = [(label, note, means) for label, note, means, _ in series]
        metrics = [("acc", "revised_")]
        if stem != "sa_pp_5v10":
            metrics += [("err_called", "revised_newaxis_"), ("err_genome", "revised_newaxis_genome_")]
        for metric, prefix in metrics:
            draw_figure(plot_series, depths, metric, os.path.join(a.out, f"{prefix}{stem}.pdf"), a.err_scale)
        for label, note, means, key in series:
            for d, pm in means.items():
                base = [stem, key, d, pm["n_called"]]
                s = pm["SA"]
                rows.append(base + ["SA", "", s["cr"], s["acc"], s["err_called"], s["err_genome"]])
                for t, p in enumerate(pm["PP"]):
                    rows.append(base + ["PP_MLE", _fmt_threshold(THRESHOLDS[t]), p["cr"], p["acc"],
                                        p["err_called"], p["err_genome"]])
    with open(os.path.join(a.out, "revised_figures_coords.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["figure", "dataset", "depth", "n_units", "method",
                    "threshold", "call_rate", "accuracy", "errors_per_10k_called", "errors_per_10k_genome"])
        w.writerows(rows)
    print(f"wrote {os.path.join(a.out, 'revised_figures_coords.csv')}", file=sys.stderr)


if __name__ == "__main__":
    main()
