"""paper/revised_figures.py: data and means on a synthetic run.sh OUT folder (drawing stubbed out)."""

import csv
import math
import os
import random
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "paper"))
import revised_figures as rf  # noqa: E402
import scoring_table as st  # noqa: E402
from plot_common import GENOME_LENGTH, THRESHOLDS_LOG10, N_THRESHOLDS  # noqa: E402

HEADER = "sample,pos,n_reads,GT,SA,PR,LL,PP,PR_val,LL_val,PP_val\n"
G = GENOME_LENGTH


def _unit(root, folder, ds, unit, prefix, n, seed, empty=()):
    """Call-file rows for one unit plus an MSA per SA setting (an empty marker for the settings in `empty`)."""
    rng = random.Random(seed)
    gt = "".join(rng.choice("ACGT") for _ in range(n))
    rows, asm_placed = [], []
    for pos in range(1, n + 1):
        sa = rng.choice("ACGTN")
        pp = rng.choice("ACGT")
        v = rng.choice([0.0, -1e-7, -0.3, THRESHOLDS_LOG10[rng.randrange(N_THRESHOLDS - 1)]])
        rows.append(f"{prefix},{pos},3,{gt[pos - 1]},{sa},{pp},{pp},{pp},0,0,{v}\n")
        asm_placed.append(sa)
    _, _, placed, settings, _ = st.DATASETS[ds]
    for s in settings:
        d = (root / folder / f"{unit}_files" if s == placed else
             root / ("real_mincov" if ds == "real" else "ont_mincov" if ds == "ont" else f"sim_mincov/{ds}")
             / f"mincov{s}" / f"{unit}_files")
        d.mkdir(parents=True, exist_ok=True)
        if s in empty:
            (d / f"{prefix}.no_called_bases").write_text("")
            continue
        asm = "".join(asm_placed) if s == placed else "".join(rng.choice("ACGTN") for _ in range(n))
        full = gt + "A" * (G - n)
        (d / f"{prefix}_gt_ref_msa.fasta").write_text(f">gt\n{full}\n>ref\n{full}\n>a\n{asm + 'N' * (G - n)}\n")
    return rows


def _root(tmp_path):
    root = tmp_path / "OUT"
    files = {
        ("real_current", "real"): [("R1", "R1_sub1", 1, ()), ("R1", "R1_sub5", 2, ()), ("R2", "R2_sub1", 3, (0,))],
        ("real_ont", "ont"): [("O1", "O1_sub5", 4, ()), ("O2", "O2_sub5", 5, (1,))],
        ("sim_art", "sim_art"): [("EPI_ISL_1", "EPI_ISL_1_err_artMSv3.simulated_1x_cov", 6, ())],
    }
    for (folder, ds), units in files.items():
        lines = []
        for unit, prefix, seed, empty in units:
            lines += _unit(root, folder, ds, unit, prefix, 40, seed, empty)
        (root / folder).mkdir(parents=True, exist_ok=True)
        (root / folder / st.MLE_FILE).write_text(HEADER + "".join(lines))
    return root


def test_means_leave_out_empty_sa_settings(tmp_path):
    root = _root(tmp_path)
    data = {"real": rf.score_dataset(str(root), "real")}
    pm = rf.panel_means(data["real"][("-", "1")], st.DATASETS["real"][3])
    assert pm["n"] == 2
    m0, n_in, n_out, cr0 = pm["SA"][0]
    assert (n_in, n_out) == (1, 1)          # R2's min_coverage 0 assembly is empty
    r1 = data["real"][("-", "1")]["R1"]["SA"][0]
    assert math.isclose(m0["cr"], r1["cr"]) and math.isclose(cr0, r1["cr"] / 2)
    _, n_in, n_out, _ = pm["SA"][3]
    assert (n_in, n_out) == (2, 0)
    # the placed SA equals the call file's SA column
    with open(root / "real_current" / st.MLE_FILE) as fh:
        rows = [r for r in csv.DictReader(fh) if r["sample"] == "R1_sub1"]
    C = sum(r["SA"] != "N" for r in rows)
    assert math.isclose(data["real"][("-", "1")]["R1"]["SA"][3]["cr"], C / G)


def test_main_without_drawing(tmp_path, monkeypatch):
    root, out = _root(tmp_path), tmp_path / "figs"
    drawn = []
    monkeypatch.setattr(rf, "draw_figure", lambda panels, depths, metric, filename, err_scale, grouped=False,
                        sa_labels=False:
                        drawn.append((os.path.basename(filename), [p[0] for p in panels], depths, metric, grouped)))
    rf.main(["--root", str(root), "--out", str(out)])
    names = [d[0] for d in drawn]
    assert names == ["revised_real_acc_1v5.pdf", "revised_sim_acc_1v5.pdf"]   # the main figures only
    assert drawn[0][1] == ["real", "ont"] and drawn[1][1] == ["sim_art"]   # no GENOMICON-Seq file in this OUT
    lines = list(csv.DictReader(open(out / "revised_figures_coords_1v5.csv")))
    ont_sa1 = [r for r in lines if r["dataset"] == "ont" and r["depth_label"] == "5" and r["method"] == "SA"
               and r["setting_or_threshold"] == "1"][0]
    assert (ont_sa1["n_units_in_mean"], ont_sa1["n_left_out"]) == ("1", "1")
    assert not [r for r in lines if r["dataset"] == "sim_custom"]
    assert (out / "revised_figures_captions_1v5.txt").read_text().startswith("revised_real_*_1v5.pdf")
    # second run reads the cache
    monkeypatch.setattr(rf, "score_dataset", lambda *a: (_ for _ in ()).throw(AssertionError("re-read")))
    rf.main(["--root", str(root), "--out", str(out)])
    # every depth in one line style: separate *_all files, the 1v5 ones untouched
    drawn.clear()
    rf.main(["--root", str(root), "--out", str(out), "--depths", "all"])
    assert [d[0] for d in drawn] == ["revised_real_err_called_all.pdf", "revised_sim_err_called_all.pdf"]
    assert drawn[0][2] == st.DEPTHS and drawn[0][4] is True
    assert (out / "revised_figures_coords_all.csv").exists() and (out / "revised_figures_coords_1v5.csv").exists()


def test_labels_stay_inside_close_and_apart():
    """Labels of SA points at the top edge and on top of each other end up inside the axes, apart, and within
    about one label height of their point; a moved label shows its leader line. Error-axis ticks are readable
    numbers (in-memory Agg figure, nothing written)."""
    mpl = pytest.importorskip("matplotlib")
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(3.4, 3.2))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.05)                    # matplotlib's default 5% margin above the highest point
    pts = [(0.95, 1.0), (0.95, 0.995), (0.5, 0.5)]
    labels = [(ax.annotate(f"mincov={i}", p, xytext=(4, 2), textcoords="offset points", fontsize=5,
                           arrowprops=dict(arrowstyle="-")), *p) for i, p in enumerate(pts)]
    rf._place_labels(ax, labels)
    fig.canvas.draw()
    inner = ax.get_window_extent()
    from matplotlib.text import Text
    renderer = fig.canvas.get_renderer()
    boxes = [Text.get_window_extent(a, renderer) for a, _, _ in labels]   # the text only, not its leader line
    px_per_pt = fig.dpi / 72.0
    for (a, x, y), b in zip(labels, boxes):
        assert b.x0 >= inner.x0 - 1 and b.x1 <= inner.x1 + 1 and b.y0 >= inner.y0 - 1 and b.y1 <= inner.y1 + 1
        qx, qy = ax.transData.transform((x, y))
        assert abs(qy - (b.y0 + b.y1) / 2) <= 16 * px_per_pt          # within about one label height
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            assert not boxes[i].overlaps(boxes[j])
    assert labels[2][0].arrow_patch.get_visible() is False             # the free label stays in its default spot
    assert any(a.arrow_patch.get_visible() for a, _, _ in labels[:2])  # the crowded ones moved, with a leader
    ax.set_yscale("symlog", linthresh=1)
    ax.set_ylim(0, 25)
    rf._error_ticks(ax)
    assert [t.get_text() for t in ax.get_yticklabels()] == ["0", "0.2", "0.5", "1", "2", "5", "10", "20"]
    plt.close(fig)


def test_crowded_sa_points_keep_their_own_labels():
    """SA points of one depth almost on one spot each keep their own label, with leader lines, apart, inside
    the axes and off every SA marker (in-memory Agg figure, nothing written)."""
    mpl = pytest.importorskip("matplotlib")
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.text import Text
    fig, ax = plt.subplots(figsize=(3.4, 3.2))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.05)
    pts = [(0.9, 0.95), (0.901, 0.951), (0.902, 0.949), (0.5, 0.5)]
    labels = [(ax.annotate(f"mincov={i}", p, xytext=(4, 2), textcoords="offset points", fontsize=5,
                           arrowprops=dict(arrowstyle="-")), *p) for i, p in enumerate(pts)]
    radius = 3.5
    rf._place_labels(ax, labels, markers=pts, radius=radius)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    inner = ax.get_window_extent()
    boxes = [Text.get_window_extent(a, renderer) for a, _, _ in labels]
    assert all(a.get_visible() for a, _, _ in labels)
    assert sum(a.arrow_patch.get_visible() for a, _, _ in labels[:3]) >= 2   # the crowd is tied by leader lines
    r = radius * fig.dpi / 72.0
    for b in boxes:
        assert b.x0 >= inner.x0 - 1 and b.x1 <= inner.x1 + 1 and b.y0 >= inner.y0 - 1 and b.y1 <= inner.y1 + 1
        for x, y in pts:
            mx, my = ax.transData.transform((x, y))
            assert b.x1 <= mx - r or b.x0 >= mx + r or b.y1 <= my - r or b.y0 >= my + r
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            assert not boxes[i].overlaps(boxes[j])
    plt.close(fig)


def test_threshold_colorbar_runs_from_no_threshold_to_most_stringent():
    mpl = pytest.importorskip("matplotlib")
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    fig = plt.figure()
    rf._threshold_colorbar(fig, (0.17, 0.63, 0.17))
    cax = fig.axes[-1]
    fig.canvas.draw()
    ticks = sorted(zip(cax.get_yticks(), [t.get_text() for t in cax.get_yticklabels()]))
    assert ticks[0][1] == "1-1e-15" and ticks[-1][1] == "0"          # bottom most stringent, top no threshold
    plt.close(fig)


def test_all_layout_one_row_per_depth():
    """--depths all: one row per depth, Illumina left of ONT; each row is one group (shared axes)."""
    panels = [("real", [0, 1, 2, 3], {}), ("ont", [1, 2, 3], {})]
    cells, nrows, ncols = rf._cells(panels, list(rf.st.DEPTHS), grouped=True)
    assert (nrows, ncols) == (6, 2)
    assert [(c[0], c[3], c[5], c[6], c[7]) for c in cells][:4] == [
        ("real", ["0.8"], 0, 0, 0), ("ont", ["0.8"], 0, 1, 0), ("real", ["1"], 1, 0, 1), ("ont", ["1"], 1, 1, 1)]
    assert cells[-1][:1] + (cells[-1][3], cells[-1][5]) == ("ont", ["20"], 5)
    assert cells[1][4] == "Long reads (ONT), 0.8x"
    cells, nrows, ncols = rf._cells(panels, ["1", "5"], grouped=False)
    assert (nrows, ncols) == (1, 2) and cells[1][3] == ["1", "5"] and {c[7] for c in cells} == {0}


def test_draw_both_layouts(tmp_path):
    """Smoke test: both layouts draw (with and without SA text labels) from the synthetic OUT."""
    pytest.importorskip("matplotlib")
    root, out = _root(tmp_path), tmp_path / "figs"
    out.mkdir()
    data = rf.load_data(str(root), str(out), ["real", "ont"], False)
    for depths, grouped in ((["1", "5"], False), (list(rf.st.DEPTHS), True)):
        panels = rf.build_panels(data, ["real", "ont"], depths)
        for labels in (False, True):
            f = out / f"t_{grouped}_{labels}.pdf"
            rf.draw_figure(panels, depths, "acc", str(f), grouped=grouped, sa_labels=labels)
            assert f.stat().st_size > 0
    rf.draw_figure(panels, list(rf.st.DEPTHS), "err_called", str(out / "t_err.pdf"), grouped=True)


def test_axes_shared_only_within_a_depth(tmp_path, monkeypatch):
    """In *_all, the two panels of one row (the same depth) share their axes; rows do not."""
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt
    root, out = _root(tmp_path), tmp_path / "figs"
    out.mkdir()
    data = rf.load_data(str(root), str(out), ["real", "ont"], False)
    depths = list(rf.st.DEPTHS)
    panels = rf.build_panels(data, ["real", "ont"], depths)
    figs = []
    monkeypatch.setattr(plt, "close", lambda fig: figs.append(fig))
    rf.draw_figure(panels, depths, "acc", str(out / "t.pdf"), grouped=True)
    axes = [a for a in figs[0].axes if a.get_title()]
    strip = lambda t: t.rsplit(" (", 1)[0] if t.endswith(" realized)") else t   # drop " (<r>x realized)"
    by_title = {strip(a.get_title()): a for a in axes}
    ill1, ont1 = by_title["Short reads (Illumina), 1x"], by_title["Long reads (ONT), 1x"]
    ill5 = by_title["Short reads (Illumina), 5x"]
    assert ill1.get_title().endswith("x realized)")   # panels with data show their realized depth
    assert ill1.get_shared_y_axes().joined(ill1, ont1)
    assert not ill1.get_shared_y_axes().joined(ill1, ill5)


def test_depth_labels_mid_curve_and_short_error_label(tmp_path, monkeypatch):
    """1v5 depth labels sit near the middle of each curve's call-rate span; *_all uses 'Errors per 10kbp'."""
    assert rf._mid_point([0.1, 0.2, 0.5, 0.9], [1, 2, 3, 4]) == (0.5, 3)
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt
    root, out = _root(tmp_path), tmp_path / "figs"
    out.mkdir()
    data = rf.load_data(str(root), str(out), ["real", "ont"], False)
    figs = []
    monkeypatch.setattr(plt, "close", lambda fig: figs.append(fig))
    depths = list(rf.st.DEPTHS)
    rf.draw_figure(rf.build_panels(data, ["real", "ont"], depths), depths, "err_called", str(out / "a.pdf"),
                   grouped=True)
    assert {a.get_ylabel() for a in figs[0].axes if a.get_ylabel()} - {"PP threshold"} == {"Errors per 10kbp"}
    rf.draw_figure(rf.build_panels(data, ["real", "ont"], ["1", "5"]), ["1", "5"], "acc", str(out / "b.pdf"))
    texts = [t.get_text() for a in figs[1].axes for t in a.texts]
    depth_texts = [t for t in texts if t.endswith("x") and t[:-1].replace(".", "").isdigit()]
    assert len(depth_texts) >= 4 and all("." in t for t in depth_texts)   # every PP curve, as realized depth


def test_match_by_realized_depth():
    """ONT's 1v5 curves take the labels whose realized depth is nearest Illumina's at 1x and 5x."""
    def unit(realized):
        m = {k: 0.5 for k in rf.METRIC_KEYS}
        return {"SA": {s: m for s in (0, 1, 2, 3)}, "PP": [m] * rf.N_THRESHOLDS, "realized": realized}
    data = {"real": {("-", d): {"r": unit(r)} for d, r in (("1", 1.13), ("5", 5.58), ("3", 3.36))},
            "ont": {("-", d): {"o": unit(r)} for d, r in (("1", 0.55), ("3", 1.64), ("5", 2.7), ("10", 5.41))}}
    panels = dict((p[0], p[2]) for p in rf.build_panels(data, ["real", "ont"], ["1", "5"], match=True))
    assert [panels["real"][d]["label"] for d in ("1", "5")] == ["1", "5"]
    assert [panels["ont"][d]["label"] for d in ("1", "5")] == ["3", "10"]
    assert rf._depth_text(panels["ont"]["5"]) == "5.4x"
    plain = dict((p[0], p[2]) for p in rf.build_panels(data, ["real", "ont"], ["1", "5"]))
    assert [plain["ont"][d]["label"] for d in ("1", "5")] == ["1", "5"]


def test_labels_keep_off_the_curves():
    """Labels anchored on curves end up beside them, not on top of them."""
    pytest.importorskip("matplotlib")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.text import Text
    fig, ax = plt.subplots(figsize=(3.4, 3.2))
    curves = [([0.1, 0.3, 0.5, 0.7, 0.9], [0.1, 0.3, 0.5, 0.7, 0.9]),
              ([0.1, 0.3, 0.5, 0.7, 0.9], [0.2, 0.35, 0.5, 0.65, 0.8])]
    for xs, ys in curves:
        ax.plot(xs, ys)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    fig.canvas.draw()
    labs = [(ax.annotate(t, (0.5, 0.5), xytext=(4, 2), textcoords="offset points", fontsize=7,
                         arrowprops=dict(arrowstyle="-")), 0.5, 0.5) for t in ("1x", "5x")]
    rf._place_labels(ax, labs, lines=curves)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    k = 72.0 / fig.dpi
    pts = [[tuple(v * k for v in ax.transData.transform(p)) for p in zip(xs, ys)] for xs, ys in curves]
    boxes = []
    for ann, _, _ in labs:
        e = Text.get_window_extent(ann, renderer)
        box = (e.x0 * k, e.y0 * k, e.x1 * k, e.y1 * k)
        assert not rf._line_hits(box, pts), ann.get_text()
        assert ann.arrow_patch.get_visible()          # moved off its point, so it has a leader line
        boxes.append(box)
    a, b = boxes
    assert a[2] <= b[0] or b[2] <= a[0] or a[3] <= b[1] or b[3] <= a[1]
    plt.close(fig)
