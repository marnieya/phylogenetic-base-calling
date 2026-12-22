"""
Candidate revised main figures from the revision's calls (interim script for analysis request Q4 part B; not part
of the final repo).

    python revised_figures.py --root $OUT --out <folder> [--depths 1 5] [--rebuild] [--err-scale symlog|linear]

Depths are compared by realized depth, the mean reads per genome position in the pileup used for calling (from
the call files). In the 1v5 figures ONT takes the nominal depths whose realized depth is nearest Illumina's at 1x
and 5x (ONT realizes about half its label; decision 2026-12-22); each curve is labelled with its realized depth.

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

CACHE_VERSION = 3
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
# datasets compared at matched realized depth: in the 1v5-style figures their depths are the labels whose realized
# depth is nearest the reference dataset's at each depth given (ONT realizes about half its label; decision
# 2026-12-22). The simulations stay close to their labels and keep them.
MATCH_REALIZED = {"ont": "real"}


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
    for (group, depth), units in data.items():
        for unit in units:
            units[unit]["realized"] = None
    for label, total in realized_depths(path).items():
        parsed = st.parse_label(label, kind)
        if parsed is not None and (parsed[2], parsed[3]) in data and parsed[0] in data[(parsed[2], parsed[3])]:
            data[(parsed[2], parsed[3])][parsed[0]]["realized"] = total / st.GENOME_LENGTH
    print(f"{ds}: SA at the placed setting differs from the call file at {mismatches} sites", file=sys.stderr)
    return data


def realized_depths(path):
    """{sample label: reads summed over its call-file rows}. Divided by the genome length this is the realized
    depth: the mean number of reads per genome position in the pileup used for calling (sites where the ground
    truth has no base are not in the call file, so it is a slight underestimate)."""
    totals = {}
    with open(path, newline="") as fh:
        reader = csv.reader(fh)
        next(reader)
        for row in reader:
            if len(row) != 11:
                continue
            try:
                totals[row[0]] = totals.get(row[0], 0) + int(row[2])
            except ValueError:
                continue
    return totals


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
    realized = sorted(u["realized"] for u in units.values() if u.get("realized") is not None)
    med = (realized[len(realized) // 2] if len(realized) % 2 else
           (realized[len(realized) // 2 - 1] + realized[len(realized) // 2]) / 2) if realized else float("nan")
    return {"SA": sa, "PP": pp, "n": len(units), "realized": med}


def build_panels(data, keys, depths, match=False):
    """[(dataset, settings, {depth: means})]. Each means carries its own label ("label") and median realized
    depth ("realized"). match: for a dataset in MATCH_REALIZED, the entry under depth d holds the label whose
    realized depth is nearest (on a log scale) the reference dataset's at d."""
    panels, all_means = [], {}
    for ds in keys:
        if ds not in data:
            continue
        settings = st.DATASETS[ds][3]
        groups = sorted({g for g, _ in data[ds]})
        group = groups[0] if groups else "-"
        every = {d: panel_means(data[ds][(group, d)], settings) for d in st.DEPTHS if (group, d) in data[ds]}
        for d, m in every.items():
            m["label"] = d
        all_means[ds] = every
        ref = MATCH_REALIZED.get(ds)
        if match and ref in all_means:
            means = {}
            for d in depths:
                target = all_means[ref].get(d, {}).get("realized")
                cands = [(abs(math.log(m["realized"] / target)), lab) for lab, m in every.items()
                         if target and target == target and m["realized"] == m["realized"] and m["realized"] > 0]
                if cands:
                    means[d] = every[min(cands)[1]]
        else:
            means = {d: every[d] for d in depths if d in every}
        panels.append((ds, settings, means))
    return panels


# ---------------------------------------------------------------------------
# Drawing

def _depth_text(pm):
    """A curve's depth label: its realized depth (median over units), e.g. 1.1x."""
    r = pm.get("realized")
    return f"{r:.1f}x" if r is not None and r == r else f"{pm.get('label', '?')}x"


def _mid_point(xs, ys):
    """The curve's point nearest the middle of its call-rate span (where a depth label goes, away from the
    crowded ends)."""
    mid = (min(xs) + max(xs)) / 2.0
    i = min(range(len(xs)), key=lambda j: abs(xs[j] - mid))
    return xs[i], ys[i]


METRIC_LABELS = {
    "acc": "Accuracy (correct / called sites)",
    "err_called": "Errors per 10,000 called bases",
    "err_genome": "Errors per 10,000 genome positions",
}
METRIC_LABELS_SHORT = {"err_called": "Errors per 10kbp"}   # the *_all figures' shorter rows
LINESTYLES = ["-", "--", ":", "-."]
FS = 9
SA_SIZE = 34
PP_MS = 3.8
REC_MS = 9.0


def _method_colors():
    import matplotlib.cm as cm
    # as in the preprint figures: SA = tab10[1]; PP = tab10[2]
    return cm.tab10.colors[1], cm.tab10.colors[2]


def _line_hits(box, polylines, step=1.5):
    """Whether any of the polylines ([[(x, y)] in points]) passes through box (x0, y0, x1, y1)."""
    for pts in polylines:
        for (ax_, ay), (bx, by) in zip(pts, pts[1:]):
            if max(ax_, bx) < box[0] or min(ax_, bx) > box[2] or max(ay, by) < box[1] or min(ay, by) > box[3]:
                continue
            n = max(1, int(math.hypot(bx - ax_, by - ay) / step))
            for i in range(n + 1):
                x, y = ax_ + (bx - ax_) * i / n, ay + (by - ay) * i / n
                if box[0] <= x <= box[2] and box[1] <= y <= box[3]:
                    return True
    return False


def _place_labels(ax, labels, markers=(), radius=3.0, gap=4.0, lines=()):
    """Place each SA label (offset in points) as close to its point as it can go: right of it, else left,
    within about one label height above or below; only where that is crowded, further out (up to about three
    label heights, or a label width to the side). It must stay inside the axes and should not overlap a label
    already placed or cover an SA marker (markers: [(x, y)] in data units, radius in points); it may cover
    the PP line (labels are drawn above it, on a light background) unless lines ([(xs, ys)] in data units)
    are given: then it keeps off those curves too, going further out if it must. Every label moved from its
    default spot (right, just above) gets a thin grey leader line to its point, so each label stays tied to
    its own point even in a crowd. labels: [(annotation, x, y)]."""
    from matplotlib.text import Text
    k = 72.0 / ax.figure.dpi
    renderer = ax.figure.canvas.get_renderer()
    bb = ax.get_window_extent()
    x0, y0, x1, y1 = bb.x0 * k, bb.y0 * k, bb.x1 * k, bb.y1 * k
    pt = lambda x, y: tuple(v * k for v in ax.transData.transform((x, y)))
    marker_boxes = [(mx - radius, my - radius, mx + radius, my + radius) for mx, my in (pt(*m) for m in markers)]
    polylines = [[pt(x, y) for x, y in zip(xs, ys)] for xs, ys in lines]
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
        farther = ([(side, dx, dy) for dy in (5 * h, -5 * h, 7 * h, -7 * h) for dx in (0.0, 0.6 * w, 1.5 * w)
                    for side in ("right", "left")] if polylines else [])
        candidates = near + far + farther
        best = None
        for rank, (side, dx, dy) in enumerate(candidates):
            lx = px + gap + dx if side == "right" else px - gap - dx - w
            box = (lx, py + dy, lx + w, py + dy + h)
            outside = box[0] < x0 or box[2] > x1 or box[1] < y0 or box[3] > y1
            hits = sum(overlaps(box, q) for q in placed) + sum(overlaps(box, q) for q in marker_boxes)
            on_line = bool(polylines) and _line_hits(box, polylines)
            cost = 100 * outside + 10 * hits + 10 * on_line + rank / 10.0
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


SA_MARKERS = {0: "^", 1: "P", 2: "s", 3: "X"}   # SA point shape per setting (mincov / ARTIC minimum depth)


def _cells(panels, depths, grouped):
    """The panels to draw: [(dataset, settings, means, depths in the panel, title, row, col, group)], and the
    grid. Default: one row, one panel per dataset (left to right), all depths in it. grouped (--depths all):
    one row per depth, one panel per dataset in it (e.g. Illumina left of ONT). Panels share axes only within
    a group, i.e. a row (the same depths), so each depth's axes fit that depth."""
    groups = [depths] if not grouped else [[d] for d in depths]
    cells = []
    for row, ds_depths in enumerate(groups):
        span = ds_depths[0] if len(ds_depths) == 1 else f"{ds_depths[0]}-{ds_depths[-1]}"
        for col, (ds, st_, m) in enumerate(panels):
            title = LOOK[ds][0]
            if grouped:
                pm = m.get(ds_depths[0], {})
                r = pm.get("realized")
                title = f"{LOOK[ds][0]}, {span}x" + (f" ({r:.1f}x realized)" if r is not None and r == r else "")
            cells.append((ds, st_, m, ds_depths, title, row, col, row))
    return cells, len(groups), len(panels)


def draw_figure(panels, depths, metric, filename, err_scale="symlog", grouped=False, sa_labels=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    sa_color, pp_color = _method_colors()
    cells, nrows, ncols = _cells(panels, depths, grouped)
    fig = plt.figure(figsize=(3.4 * ncols + 1.8, (2.2 if grouped else 3.2) * nrows))   # shorter rows in *_all
    grid = fig.add_gridspec(nrows, ncols, wspace=0.12, hspace=0.5 if grouped else 0.38)
    # axes shared only between panels of the same depths (a group = a row)
    group_first, ax_at = {}, {}
    for ds, _, _, _, _, row, col, group in cells:
        base = group_first.get(group)
        ax = fig.add_subplot(grid[row, col], sharex=base, sharey=base)
        if base is None:
            group_first[group] = ax
        else:
            ax.tick_params(labelleft=False)
        ax_at[(row, col)] = ax
    used, settings_seen, labels, curve_labels, curves = [], set(), {}, {}, {}
    for k, (ds, settings, means, cell_depths, title, row, col, group) in enumerate(cells):
        ax = ax_at[(row, col)]
        used.append(ax)
        for i, d in enumerate(cell_depths):
            pm = means.get(d)
            if pm is None:
                continue
            ls = LINESTYLES[i % len(LINESTYLES)]   # depth: line style, for PP and SA alike
            xs = [p["cr"] for p in pm["PP"]]
            ys = [p[metric] for p in pm["PP"]]
            ax.plot(xs, ys, color=pp_color, linestyle=ls, linewidth=1.3, zorder=3)
            curves.setdefault(k, []).append((xs, ys))
            # small filled circles, coloured from PP colour (no threshold) to black (most stringent)
            ax.scatter(xs, ys, marker="o", s=PP_MS ** 2, linewidths=0, zorder=4,
                       c=[_lerp_to_black(pp_color, 1 - t / (N_THRESHOLDS - 1)) for t in range(len(xs))])
            if len(cell_depths) > 1:   # name the depth near the middle of the PP curve
                lx, ly = _mid_point(xs, ys)
                ann = ax.annotate(_depth_text(pm), (lx, ly), xytext=(4, 2), textcoords="offset points",
                                  fontsize=FS - 1.5, color=_lerp_to_black(pp_color, 0.3), zorder=9,
                                  bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none",
                                            alpha=0.75),
                                  arrowprops=dict(arrowstyle="-", color="0.5", linewidth=0.4, shrinkA=0,
                                                  shrinkB=2))
                curve_labels.setdefault(k, (ax, [], []))[1].append((ann, lx, ly))
            r = pm["PP"][REC_IDX]   # the ring sits around the recommended threshold's own point
            ax.plot(r["cr"], r[metric], marker="o", markersize=REC_MS, markerfacecolor="none",
                    markeredgecolor="black", markeredgewidth=1.0, linestyle="none", zorder=6)
            sa_pts = [(s_, pm["SA"][s_][0]) for s_ in settings if pm["SA"][s_][1]]
            if len(sa_pts) > 1:   # SA's settings joined in order, in the depth's line style
                ax.plot([m["cr"] for _, m in sa_pts], [m[metric] for _, m in sa_pts], color=sa_color,
                        linestyle=ls, linewidth=1.1, zorder=5)
                curves.setdefault(k, []).append(([m["cr"] for _, m in sa_pts], [m[metric] for _, m in sa_pts]))
            if len(cell_depths) > 1 and sa_pts:   # and near the middle of the SA curve
                lx, ly = _mid_point([m["cr"] for _, m in sa_pts], [m[metric] for _, m in sa_pts])
                ann = ax.annotate(_depth_text(pm), (lx, ly), xytext=(4, 2), textcoords="offset points",
                                  fontsize=FS - 1.5, color=_lerp_to_black(sa_color, 0.3), zorder=9,
                                  bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none",
                                            alpha=0.75),
                                  arrowprops=dict(arrowstyle="-", color="0.5", linewidth=0.4, shrinkA=0,
                                                  shrinkB=3))
                curve_labels.setdefault(k, (ax, [], []))[1].append((ann, lx, ly))
            for s_, m in sa_pts:
                curve_labels.setdefault(k, (ax, [], []))[2].append((m["cr"], m[metric]))
                settings_seen.add(s_)
                ax.scatter(m["cr"], m[metric], marker=SA_MARKERS[s_], s=SA_SIZE, facecolor=sa_color,
                           edgecolor="black", linewidth=0.5, zorder=7)
                if sa_labels:   # optional text labels (the shape already gives the setting)
                    ann = ax.annotate(f"mincov={s_}", (m["cr"], m[metric]), xytext=(4, 2),
                                      textcoords="offset points", fontsize=FS - 2.5, zorder=8,
                                      bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none",
                                                alpha=0.75),
                                      arrowprops=dict(arrowstyle="-", color="0.5", linewidth=0.4, shrinkA=0,
                                                      shrinkB=3))
                    labels.setdefault(k, (ax, []))[1].append((ann, m["cr"], m[metric]))
        ax.set_title(title, fontsize=FS + 1)
        if row == nrows - 1:
            ax.set_xlabel("Call rate (called sites / 29,903)", fontsize=FS)
        if col == 0:
            ax.set_ylabel(METRIC_LABELS_SHORT.get(metric, METRIC_LABELS[metric]) if grouped
                          else METRIC_LABELS[metric], fontsize=FS)
        ax.tick_params(labelsize=FS - 1)
        if metric == "acc":
            ax.ticklabel_format(axis="y", useOffset=False, style="plain")   # 0.9995, not "+1" and -0.0005
        elif err_scale == "symlog":   # linear below 1 error per 10,000, so zero errors stay on the axis
            try:
                ax.set_yscale("symlog", linthresh=1, linscale=0.6)
            except TypeError:          # matplotlib < 3.3
                ax.set_yscale("symlog", linthreshy=1, linscaley=0.6)
        ax.text(-0.16 if group_first[group] is ax else -0.06, 1.05, "abcdefghijklmnop"[k], transform=ax.transAxes,
                fontsize=FS + 3, fontweight="bold", va="bottom")
        ax.grid(alpha=0.25, linewidth=0.5)
    # limits once every panel is drawn (axes are shared within a group: setting them earlier would fit the
    # group's first panel only)
    for base in group_first.values():
        base.autoscale_view()
        if metric != "acc":
            base.set_ylim(bottom=0)
    if metric != "acc":
        for ax in used:
            _error_ticks(ax)
    # explicit margins; the legend and colour bar go right of 0.84
    if grouped:
        fig.subplots_adjust(left=0.12, right=0.84, top=0.96, bottom=0.05)
    else:
        fig.subplots_adjust(left=0.09, right=0.84, top=0.88, bottom=0.15)
    for k, (ax, lab) in labels.items():
        _place_labels(ax, lab, markers=[(x, y) for _, x, y in lab], radius=math.sqrt(SA_SIZE) / 2.0 + 0.5,
                      lines=curves.get(k, ()))
    for k, (ax, lab, sa_marks) in curve_labels.items():   # depth labels: inside the axes, apart, off the curves
        _place_labels(ax, lab, markers=sa_marks, radius=math.sqrt(SA_SIZE) / 2.0 + 0.5, lines=curves.get(k, ()))

    handles = [Line2D([], [], color=sa_color, marker=SA_MARKERS[s_], markeredgecolor="black", markeredgewidth=0.5,
                      linestyle="none", markersize=6, label=f"SA, mincov={s_}") for s_ in sorted(settings_seen)]
    handles += [Line2D([], [], color=pp_color, marker="o", markersize=PP_MS, linewidth=1.3, label="PP"),
                Line2D([], [], color="black", marker="o", markerfacecolor="none", markersize=REC_MS - 1,
                       linestyle="none", label=f"PP at {_fmt_threshold(THRESHOLDS[REC_IDX])}")]
    groups = sorted({tuple(c[3]) for c in cells}, key=lambda g: depths.index(g[0]))
    n_styles = max(len(g) for g in groups)
    order = ["lower depth", "higher depth"] if n_styles == 2 else [f"depth {i + 1}" for i in range(n_styles)]
    for i in range(n_styles if n_styles > 1 else 0):   # line style per depth (curves carry their realized depth)
        names = order[i]
        handles.append(Line2D([], [], color="0.3", linestyle=LINESTYLES[i % len(LINESTYLES)], linewidth=1.5,
                              label=names))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.845, 0.97), fontsize=FS - 1,
               frameon=False, handlelength=2.4)
    _threshold_colorbar(fig, pp_color)
    fig.savefig(filename, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {filename}", file=sys.stderr)


CAPTION = {
    "real": ("Accuracy and call rate of SA and PP on real data: short reads (Illumina, 81 runs; a) and long reads "
             "(ONT R9.4.1, 60 specimens; b), compared at matched realized depth, i.e. the mean number of reads per "
             "genome position in the pileup used for calling (each curve labelled with its median). Illumina "
             "subsamples realize about 1.1 times their nominal depth, ONT about 0.55 times (ARTIC soft-clips "
             "adapter, barcode and primer sequence, and samtools mpileup ignores bases below quality 13 by "
             "default), so ONT is shown at the nominal depths whose realized depth is nearest Illumina's "
             "(1v5: Illumina nominal {depths}; line style: lower or higher depth, for PP and SA; *_all: one row "
             "per nominal depth, realized depths in the panel titles, the two datasets side by side sharing axes). SA: the consensus assembly, one point per minimum depth required "
             "to call a site, joined in order of the setting, shape by setting (triangle, plus, square, cross: mincov 0, 1, 2, 3; viral-ngs min_coverage "
             "for Illumina, ARTIC minimum depth 1-3 for ONT); the paper's SA is mincov=3. PP: the posterior call at every "
             "threshold (curve), the recommended threshold 1 - 1e-5 ringed. Scored at the sites with reads where "
             "the full-depth consensus has a base; call rate over the 29,903 genome positions. Points are means "
             "over the subsamples with calls; an SA setting whose assembly has no called base leaves that "
             "subsample out of that point."),
    "sim": ("As above for simulated MiSeq reads of 70 genomes: ART (MiSeq v3 profile; a) and GENOMICON-Seq "
            "(b), at {depths} nominal depth (realized depth in the curve labels or panel titles). SA: viral-ngs min_coverage 0-3 (mincov); the simulations' SA is mincov=0. "
            "Ground truth: the genome the reads were simulated from."),
}


# ---------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True, help="run.sh OUT")
    ap.add_argument("--out", required=True)
    ap.add_argument("--depths", nargs="+", default=["1", "5"],
                    help="depths compared within a panel; 'all' = every depth (" + ", ".join(st.DEPTHS)
                         + "), the lower half in the top row and the rest below, files *_all.pdf")
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--err-scale", choices=["symlog", "linear"], default="symlog")
    ap.add_argument("--sa-labels", action="store_true", help="also write mincov=k next to each SA point")
    ap.add_argument("--metrics", nargs="+", choices=["acc", "err_called", "err_genome"], default=None,
                    help="figures to draw (default: acc for 1v5, the main figures; err_called for all, the "
                         "supplement)")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    keys = [k for _, ks in FIGURES for k in ks]
    data = load_data(a.root, a.out, keys, a.rebuild)
    grouped = a.depths == ["all"]
    depths = list(st.DEPTHS) if grouped else a.depths
    tag = "all" if grouped else "v".join(depths)
    rows, captions = [], []
    for fig_name, ks in FIGURES:
        panels = build_panels(data, ks, depths, match=not grouped)
        if not panels:
            continue
        for metric in (a.metrics or (["err_called"] if grouped else ["acc"])):
            draw_figure(panels, depths, metric, os.path.join(a.out, f"revised_{fig_name}_{metric}_{tag}.pdf"),
                        a.err_scale, grouped, a.sa_labels)
        captions.append(f"revised_{fig_name}_*_{tag}.pdf\n"
                        + CAPTION[fig_name].format(depths=", ".join(f"{d}x" for d in depths)) + "\n")
        for ds, settings, means in panels:
            for d, pm in means.items():
                lab, real = pm["label"], pm["realized"]
                print(f"{ds}: panel depth {d} = label {lab}x, realized {real:.2f}x (median over {pm['n']} units)",
                      file=sys.stderr)
                for s in settings:
                    m, n_in, n_out, cr0 = pm["SA"][s]
                    rows.append([fig_name, ds, lab, real, "SA", s, n_in, n_out, cr0] + [m[k] for k in METRIC_KEYS])
                    print(f"{ds} {lab}x SA {s}: mean over {n_in} units, {n_out} left out (no called base)",
                          file=sys.stderr)
                for t, p in enumerate(pm["PP"]):
                    rows.append([fig_name, ds, lab, real, "PP", _fmt_threshold(THRESHOLDS[t]), pm["n"], 0, ""]
                                + [p[k] for k in METRIC_KEYS])
    with open(os.path.join(a.out, f"revised_figures_coords_{tag}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["figure", "dataset", "depth_label", "realized_depth_median", "method", "setting_or_threshold",
                    "n_units_in_mean",
                    "n_left_out", "call_rate_left_out_as_0", "call_rate", "accuracy", "errors_per_10k_called",
                    "errors_per_10k_genome"])
        w.writerows(rows)
    with open(os.path.join(a.out, f"revised_figures_captions_{tag}.txt"), "w") as fh:
        fh.write("\n".join(captions))
    print(f"wrote {os.path.join(a.out, f'revised_figures_coords_{tag}.csv')} and revised_figures_captions_{tag}.txt",
          file=sys.stderr)


if __name__ == "__main__":
    main()
