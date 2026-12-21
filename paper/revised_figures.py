"""
Candidate revised main figures from the revision's calls (interim script for analysis request Q4 part B; not part
of the final repo).

    python revised_figures.py --root $OUT --out <folder> [--depths 1 5] [--rebuild] [--err-scale symlog|linear]

One panel per dataset, the depths compared within it:
  revised_real_<metric>_<depths>.pdf   short reads (Illumina, 81 runs) | long reads (ONT, 60 specimens)
  revised_sim_<metric>_<depths>.pdf    ART | GENOMICON-Seq (70 genomes each)
with <metric> acc (accuracy), err_called (errors per 10,000 called bases), err_genome (errors per 10,000 genome
positions); x = call rate. Colour = method (SA, PP); marker = dataset; depth = PP's line style and SA's marker
fill (open at the first depth given, filled at the others). SA is one point per assembly setting (min_coverage 0-3;
ONT: ARTIC minimum depth 1-3), labelled mincov=<setting> and not joined (the settings are discrete); PP is a curve
over its thresholds, the recommended 1 - 1e-5 ringed.
Also revised_figures_coords.csv (every plotted point, with the units in each mean and left out) and
revised_figures_captions.txt (caption drafts; the legends stay short and the details go there).

Scoring is scoring_table.py's (the Q2 table): every method at the call file's sites (sites with reads where the
ground truth has a base), IUPAC codes scored fractionally, call rate over 29,903 positions. Means over units with
calls; an SA setting whose assembly has no called base leaves that unit out of that point (decision 2026-12-21),
counted in the coords file. Per-unit scores are cached (<out>/revised_figures_cache.pkl; --rebuild to redo).
The custom simulation is not drawn (main figures: established simulators only).
"""

import argparse
import csv
import math
import os
import pickle
import sys

import scoring_table as st
from plot_common import THRESHOLDS, N_THRESHOLDS, _fmt_threshold, _lerp_to_black

CACHE_VERSION = 2
REC_IDX = st.REC_IDX
METRIC_KEYS = {"cr": "C_over_T", "acc": "A_over_C", "err_called": "errors_per_10k_called",
               "err_genome": "errors_per_10k_genome"}
# dataset key -> (panel title / legend label, marker)
LOOK = {
    "real": ("Short reads (Illumina)", "o"),
    "ont": ("Long reads (ONT)", "s"),
    "sim_art": ("ART", "^"),
    "sim_gs": ("GENOMICON-Seq", "D"),
}
FIGURES = [("real", ["real", "ont"]), ("sim", ["sim_art", "sim_gs"])]


# ---------------------------------------------------------------------------
# Data

def score_dataset(root, ds):
    """{(group, depth): {unit: {"SA": {setting: metrics or None}, "PP": [metrics per threshold]}}}"""
    folder, kind, _, settings, _ = st.DATASETS[ds]
    path = os.path.join(root, folder, st.MLE_FILE)
    data, mismatches = {}, 0

    def keep(m):
        return {k: m[v] for k, v in METRIC_KEYS.items()} if m else None

    for label, rows in st.read_units(path, kind):
        parsed = st.parse_label(label, kind)
        if parsed is None or parsed[3] not in st.DEPTHS:
            continue
        unit, prefix, group, depth = parsed
        res, pp_by_t, mm = st.score_unit(root, ds, unit, prefix, rows)
        mismatches += mm
        data.setdefault((group, depth), {})[unit] = {
            "SA": {s: keep(res[("SA", s)][0]) for s in settings},
            "PP": [keep(m) for m in pp_by_t],
        }
    print(f"{ds}: SA at the placed setting differs from the call file at {mismatches} sites", file=sys.stderr)
    return data


def load_data(root, out, keys, rebuild):
    cache_path = os.path.join(out, "revised_figures_cache.pkl")
    cache = {}
    if os.path.exists(cache_path) and not rebuild:
        with open(cache_path, "rb") as fh:
            cache = pickle.load(fh)
        if cache.get("version") != CACHE_VERSION:
            cache = {}
    data, changed = {}, False
    for ds in keys:
        path = os.path.join(root, st.DATASETS[ds][0], st.MLE_FILE)
        if not os.path.exists(path):
            print(f"{ds}: no {path}, left out", file=sys.stderr)
            continue
        s = os.stat(path)
        stamp = (path, s.st_size, int(s.st_mtime))
        entry = cache.get(ds)
        if entry and entry["stamp"] == stamp:
            data[ds] = entry["data"]
            continue
        print(f"reading {path} ...", file=sys.stderr)
        data[ds] = score_dataset(root, ds)
        cache[ds] = {"stamp": stamp, "data": data[ds]}
        changed = True
    if changed:
        cache["version"] = CACHE_VERSION
        with open(cache_path + ".tmp", "wb") as fh:
            pickle.dump(cache, fh)
        os.replace(cache_path + ".tmp", cache_path)
    return data


def _mean(vals):
    vals = [v for v in vals if v is not None and v == v]
    return sum(vals) / len(vals) if vals else float("nan")


def panel_means(units, settings):
    """{"SA": {setting: (means, n_in, n_out, call rate with left-out units as 0)}, "PP": [means], "n": units}"""
    sa = {}
    for s in settings:
        got = [u["SA"][s] for u in units.values()]
        ok = [m for m in got if m]
        n_out = len(got) - len(ok)
        sa[s] = ({k: _mean([m[k] for m in ok]) for k in METRIC_KEYS}, len(ok), n_out,
                 _mean([m["cr"] for m in ok] + [0.0] * n_out))
    pp = [{k: _mean([u["PP"][t][k] for u in units.values() if u["PP"][t]]) for k in METRIC_KEYS}
          for t in range(N_THRESHOLDS)]
    return {"SA": sa, "PP": pp, "n": len(units)}


def build_panels(data, keys, depths):
    panels = []
    for ds in keys:
        if ds not in data:
            continue
        settings = st.DATASETS[ds][3]
        groups = sorted({g for g, _ in data[ds]})
        group = groups[0] if groups else "-"
        means = {d: panel_means(data[ds][(group, d)], settings) for d in depths if (group, d) in data[ds]}
        panels.append((ds, settings, means))
    return panels


# ---------------------------------------------------------------------------
# Drawing

METRIC_LABELS = {
    "acc": "Accuracy (correct / called sites)",
    "err_called": "Errors per 10,000 called bases",
    "err_genome": "Errors per 10,000 genome positions",
}
LINESTYLES = ["-", "--", ":", "-."]
FS = 9
SA_SIZE = 34
PP_MS = 3.0
REC_MS = 9.0


def _method_colors():
    import matplotlib.cm as cm
    # as in the preprint figures: SA = tab10[1]; PP = tab10[2]
    return cm.tab10.colors[1], cm.tab10.colors[2]


def _place_labels(ax, labels, markers=(), radius=3.0, gap=4.0):
    """Place each SA label (offset in points) as close to its point as it can go: right of it, else left,
    within about one label height above or below; only where that is crowded, further out (up to about three
    label heights, or a label width to the side). It must stay inside the axes and should not overlap a label
    already placed or cover an SA marker (markers: [(x, y)] in data units, radius in points); it may cover
    the PP line (labels are drawn above it, on a light background). Every label moved from its default spot
    (right, just above) gets a thin grey leader line to its point, so each label stays tied to its own point
    even in a crowd. labels: [(annotation, x, y)]."""
    from matplotlib.text import Text
    k = 72.0 / ax.figure.dpi
    renderer = ax.figure.canvas.get_renderer()
    bb = ax.get_window_extent()
    x0, y0, x1, y1 = bb.x0 * k, bb.y0 * k, bb.x1 * k, bb.y1 * k
    pt = lambda x, y: tuple(v * k for v in ax.transData.transform((x, y)))
    marker_boxes = [(mx - radius, my - radius, mx + radius, my + radius) for mx, my in (pt(*m) for m in markers)]
    overlaps = lambda a, b: not (a[2] <= b[0] or a[0] >= b[2] or a[3] <= b[1] or a[1] >= b[3])
    placed = []
    for ann, x, y in sorted(labels, key=lambda t: pt(t[1], t[2])[1]):
        px, py = pt(x, y)
        ext = Text.get_window_extent(ann, renderer)          # the text itself, as drawn
        w, h = ext.width * k + 1.0, ext.height * k + 1.0
        near = [(side, 0.0, dy) for side in ("right", "left") for dy in (2.0, -h - 2.0, h + 2.0, -h / 2.0)]
        far = [(side, dx, dy) for dy in (2 * h + 2.0, -2 * h - 2.0, 3 * h + 2.0, -3 * h - 2.0, 2.0, -h - 2.0)
               for dx in (0.0, 0.6 * w) for side in ("right", "left") if (dx, dy) != (0.0, 2.0)
               and (dx, dy) != (0.0, -h - 2.0)]
        candidates = near + far
        best = None
        for rank, (side, dx, dy) in enumerate(candidates):
            lx = px + gap + dx if side == "right" else px - gap - dx - w
            box = (lx, py + dy, lx + w, py + dy + h)
            outside = box[0] < x0 or box[2] > x1 or box[1] < y0 or box[3] > y1
            hits = sum(overlaps(box, q) for q in placed) + sum(overlaps(box, q) for q in marker_boxes)
            cost = 100 * outside + 10 * hits + rank / 10.0
            if best is None or cost < best[0]:
                best = (cost, side, dx, dy, box, rank)
        _, side, dx, dy, box, rank = best
        ann.xyann = (gap + dx, dy) if side == "right" else (-gap - dx, dy)
        ann.set_ha("left" if side == "right" else "right")
        ann.set_va("bottom")
        if ann.arrow_patch is not None:
            ann.arrow_patch.set_visible(rank != 0)
        placed.append(box)


def _error_ticks(ax):
    """Readable ticks for the errors-per-10,000 axis (symlog shows only 0 and 10^0 by default)."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    top = ax.get_ylim()[1]
    ticks = [t for t in (0, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000) if t <= top * 1.001]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def _threshold_colorbar(fig, pp_color):
    """Colour bar for the PP threshold, below the legend: least stringent (no threshold, PP colour) at the
    top to most stringent (black) at the bottom, as in the preprint figures."""
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import BoundaryNorm, ListedColormap
    colors = [_lerp_to_black(pp_color, 1 - t / (N_THRESHOLDS - 1)) for t in range(N_THRESHOLDS)]
    cmap = ListedColormap(colors)                      # index t: t = 0 most stringent (black)
    norm = BoundaryNorm(range(N_THRESHOLDS + 1), N_THRESHOLDS)
    cax = fig.add_axes([0.862, 0.1, 0.016, 0.34])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)   # bottom: t = 0 (black); top: no threshold
    ticks = {"0": 0.0, "0.9": 0.9, "1-1e-5": 1 - 1e-5, "1-1e-10": 1 - 1e-10, "1-1e-15": 1 - 1e-15}
    at = {name: min(range(N_THRESHOLDS), key=lambda i: abs(THRESHOLDS[i] - t)) for name, t in ticks.items()}
    names = sorted(at, key=at.get)
    cb.set_ticks([at[n] + 0.5 for n in names])
    cb.set_ticklabels(names)                       # exact names (1 - 1e-15 prints as 1-9.99e-16 otherwise)
    cb.ax.tick_params(labelsize=FS - 2)
    cb.set_label("PP threshold", fontsize=FS - 1)


def draw_figure(panels, depths, metric, filename, err_scale="symlog", one_style=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    sa_color, pp_color = _method_colors()
    n = len(panels)
    # one y-axis for the figure, so the datasets compare directly
    fig, axes = plt.subplots(1, n, figsize=(3.4 * n + 1.6, 3.2), squeeze=False, sharey=True)
    axes = axes[0]
    labels = {}
    for col, (ax, (ds, settings, means)) in enumerate(zip(axes, panels)):
        title, marker = LOOK[ds]
        for i, d in enumerate(depths):
            pm = means.get(d)
            if pm is None:
                continue
            ls = "-" if one_style else LINESTYLES[i % len(LINESTYLES)]
            open_sa = not one_style and len(depths) > 1 and i == 0   # SA has no line: first depth's points open
            xs = [p["cr"] for p in pm["PP"]]
            ys = [p[metric] for p in pm["PP"]]
            ax.plot(xs, ys, color=pp_color, linestyle=ls, linewidth=1.3, zorder=3)
            # each threshold's point coloured from PP colour (no threshold) to black (most stringent)
            ax.scatter(xs, ys, marker=marker, s=PP_MS ** 2, linewidths=0, zorder=4,
                       c=[_lerp_to_black(pp_color, 1 - t / (N_THRESHOLDS - 1)) for t in range(len(xs))])
            r = pm["PP"][REC_IDX]
            ax.plot(r["cr"], r[metric], marker="o", markersize=REC_MS, markerfacecolor="none",
                    markeredgecolor="black", markeredgewidth=1.0, linestyle="none", zorder=6)
            for s in settings:
                m, n_in, _, _ = pm["SA"][s]
                if not n_in:
                    continue
                ax.scatter(m["cr"], m[metric], marker=marker, s=SA_SIZE,
                           facecolor="white" if open_sa else sa_color, edgecolor=sa_color if open_sa else "black",
                           linewidth=1.2 if open_sa else 0.5, zorder=7)
                ann = ax.annotate(f"mincov={s}", (m["cr"], m[metric]), xytext=(4, 2), textcoords="offset points",
                                  fontsize=FS - 2.5, zorder=8,
                                  bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none",
                                            alpha=0.75),
                                  arrowprops=dict(arrowstyle="-", color="0.5", linewidth=0.4, shrinkA=0,
                                                  shrinkB=3))
                labels.setdefault(col, []).append((ann, m["cr"], m[metric], s, i))
        ax.set_title(title, fontsize=FS + 1)
        ax.set_xlabel("Call rate (called sites / 29,903)", fontsize=FS)
        if col == 0:
            ax.set_ylabel(METRIC_LABELS[metric], fontsize=FS)
        ax.tick_params(labelsize=FS - 1)
        if metric == "acc":
            ax.ticklabel_format(axis="y", useOffset=False, style="plain")   # 0.9995, not "+1" and -0.0005
        else:
            if err_scale == "symlog":   # linear below 1 error per 10,000, so zero errors stay on the axis
                try:
                    ax.set_yscale("symlog", linthresh=1, linscale=0.6)
                except TypeError:          # matplotlib < 3.3
                    ax.set_yscale("symlog", linthreshy=1, linscaley=0.6)
        ax.text(-0.16 if col == 0 else -0.1, 1.05, "abcdefgh"[col], transform=ax.transAxes,
                fontsize=FS + 3, fontweight="bold", va="bottom")
        ax.grid(alpha=0.25, linewidth=0.5)
    # limits once every panel is drawn (the y-axis is shared: setting them earlier would fit the first panel only)
    axes[0].autoscale_view()
    if metric != "acc":
        axes[0].set_ylim(bottom=0)
    if metric != "acc":
        for ax in axes:
            _error_ticks(ax)
    fig.tight_layout(rect=(0, 0, 0.84, 1))   # final axes positions, then the labels
    for col, ax in enumerate(axes):
        col_labels = labels.get(col, [])
        radius = math.sqrt(SA_SIZE) / 2.0 + 0.5            # SA marker, in points
        _place_labels(ax, [(a, x, y) for a, x, y, _, _ in col_labels],
                      markers=[(x, y) for _, x, y, _, _ in col_labels], radius=radius)

    handles = [Line2D([], [], color="0.4", marker=LOOK[ds][1], linestyle="none", markersize=6,
                      label=LOOK[ds][0]) for ds, _, _ in panels]
    handles += [Patch(color=sa_color, label="SA"), Patch(color=pp_color, label="PP"),
                Line2D([], [], color="black", marker="o", markerfacecolor="none", markersize=REC_MS - 1,
                       linestyle="none", label=f"PP at {_fmt_threshold(THRESHOLDS[REC_IDX])}")]
    handles += [] if one_style else [Line2D([], [], color="0.3", linestyle=LINESTYLES[i % len(LINESTYLES)], linewidth=1.5,
                       marker="o", markersize=5, markerfacecolor="white" if (len(depths) > 1 and i == 0) else "0.3",
                       markeredgecolor="0.3", label=f"{d}x") for i, d in enumerate(depths)]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.845, 0.97), fontsize=FS - 1,
               frameon=False, handlelength=2.4)
    _threshold_colorbar(fig, pp_color)
    fig.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {filename}", file=sys.stderr)


CAPTION = {
    "real": ("Accuracy and call rate of SA and PP on real data: short reads (Illumina, 81 runs; a) and long reads "
             "(ONT R9.4.1, 60 specimens; b), at {depths} mean depth (PP: line style; SA: open markers at the "
             "lower depth). SA: the consensus assembly, one point per minimum depth required to call a site "
             "(mincov: viral-ngs min_coverage 0-3 for Illumina, ARTIC minimum depth 1-3 for ONT); the paper's SA "
             "is mincov=3. PP: the posterior call at every "
             "threshold (curve), the recommended threshold 1 - 1e-5 ringed. Scored at the sites with reads where "
             "the full-depth consensus has a base; call rate over the 29,903 genome positions. Points are means "
             "over the subsamples with calls; an SA setting whose assembly has no called base leaves that "
             "subsample out of that point."),
    "sim": ("As above for simulated MiSeq reads of 70 genomes: ART (MiSeq v3 profile; a) and GENOMICON-Seq "
            "(b), at {depths} mean depth. SA: viral-ngs min_coverage 0-3 (mincov); the simulations' SA is mincov=0. "
            "Ground truth: the genome the reads were simulated from."),
}


# ---------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True, help="run.sh OUT")
    ap.add_argument("--out", required=True)
    ap.add_argument("--depths", nargs="+", default=["1", "5"],
                    help="depths compared within a panel; 'all' = every depth (" + ", ".join(st.DEPTHS)
                         + "), drawn in one line style, files *_all.pdf")
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--err-scale", choices=["symlog", "linear"], default="symlog")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    keys = [k for _, ks in FIGURES for k in ks]
    data = load_data(a.root, a.out, keys, a.rebuild)
    one_style = a.depths == ["all"]
    depths = list(st.DEPTHS) if one_style else a.depths
    tag = "all" if one_style else "v".join(depths)
    rows, captions = [], []
    for fig_name, ks in FIGURES:
        panels = build_panels(data, ks, depths)
        if not panels:
            continue
        for metric in ("acc", "err_called", "err_genome"):
            draw_figure(panels, depths, metric, os.path.join(a.out, f"revised_{fig_name}_{metric}_{tag}.pdf"),
                        a.err_scale, one_style)
        captions.append(f"revised_{fig_name}_*_{tag}.pdf\n"
                        + CAPTION[fig_name].format(depths=", ".join(f"{d}x" for d in depths)) + "\n")
        for ds, settings, means in panels:
            for d, pm in means.items():
                for s in settings:
                    m, n_in, n_out, cr0 = pm["SA"][s]
                    rows.append([fig_name, ds, d, "SA", s, n_in, n_out, cr0] + [m[k] for k in METRIC_KEYS])
                    print(f"{ds} {d}x SA {s}: mean over {n_in} units, {n_out} left out (no called base)",
                          file=sys.stderr)
                for t, p in enumerate(pm["PP"]):
                    rows.append([fig_name, ds, d, "PP", _fmt_threshold(THRESHOLDS[t]), pm["n"], 0, ""]
                                + [p[k] for k in METRIC_KEYS])
    with open(os.path.join(a.out, f"revised_figures_coords_{tag}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["figure", "dataset", "depth", "method", "setting_or_threshold", "n_units_in_mean",
                    "n_left_out", "call_rate_left_out_as_0", "call_rate", "accuracy", "errors_per_10k_called",
                    "errors_per_10k_genome"])
        w.writerows(rows)
    with open(os.path.join(a.out, f"revised_figures_captions_{tag}.txt"), "w") as fh:
        fh.write("\n".join(captions))
    print(f"wrote {os.path.join(a.out, f'revised_figures_coords_{tag}.csv')} and revised_figures_captions_{tag}.txt",
          file=sys.stderr)


if __name__ == "__main__":
    main()
