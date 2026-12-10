"""paper/depth_categories.py and coverage_data.summarize_depth_categories on small synthetic inputs."""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "paper"))
import coverage_data  # noqa: E402
import depth_categories  # noqa: E402
import summarize_depth_categories  # noqa: E402


def _write(path, header, rows):
    with open(path, "w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def test_real_table(tmp_path):
    # Run A, 6 sites: depths at 1x = 0,1,2,3,4,9 ; at full = 10 everywhere
    p = tmp_path / "real.txt"
    _write(p, ["Run", "pos", "avg_depth_1x", "avg_depth_full"],
           [("A", i + 1, d, 10) for i, d in enumerate([0, 1, 2, 3, 4, 9])])
    id_cols, depth_cols, rows = coverage_data.summarize_depth_categories(str(p))
    assert id_cols == ["Run"] and depth_cols == ["avg_depth_1x", "avg_depth_full"]
    assert [r["depth"] for r in rows] == ["1x", "full"]
    r1 = rows[0]
    assert r1["n_sites"] == 6
    assert r1["mean_depth"] == pytest.approx(19 / 6)
    assert r1["median_depth"] == 2.5  # middle of 0 1 2 | 3 4 9
    assert [r1[f"pct_depth_{n}"] for n in ("0", "1", "2", "3", "4plus")] == \
        pytest.approx([100 / 6, 100 / 6, 100 / 6, 100 / 6, 200 / 6])
    assert rows[1]["pct_depth_4plus"] == 100 and rows[1]["median_depth"] == 10


def test_sim_table_keeps_error_rates_apart(tmp_path):
    p = tmp_path / "sim.txt"
    _write(p, ["sample_id", "error_rate", "pos", "avg_depth_5x", "avg_depth_1x"],
           [("E", "beta0.001", 1, 5, 1), ("E", "beta0.001", 2, 6, 2), ("E", "beta0.001", 3, 7, 0),
            ("E", "beta0.007", 1, 1, 0), ("E", "beta0.007", 2, 1, 0), ("E", "beta0.007", 3, 1, 1)])
    id_cols, _, rows = coverage_data.summarize_depth_categories(str(p))
    assert id_cols == ["sample_id", "error_rate"]
    got = {(r["error_rate"], r["depth"]): r for r in rows}
    assert [(r["error_rate"], r["depth"]) for r in rows] == \
        [("beta0.001", "1x"), ("beta0.001", "5x"), ("beta0.007", "1x"), ("beta0.007", "5x")]
    assert got[("beta0.001", "5x")]["median_depth"] == 6 and got[("beta0.001", "5x")]["pct_depth_4plus"] == 100
    assert got[("beta0.007", "1x")]["pct_depth_0"] == pytest.approx(200 / 3)
    assert got[("beta0.007", "5x")]["pct_depth_1"] == 100


def test_other_top(tmp_path):
    p = tmp_path / "real.txt"
    _write(p, ["Run", "pos", "avg_depth_1x"], [("A", 1, 4), ("A", 2, 5), ("A", 3, 7)])
    _, _, rows = coverage_data.summarize_depth_categories(str(p), top=5)
    assert depth_categories.depth_category_names(5)[-1] == "5plus"
    assert rows[0]["pct_depth_4"] == pytest.approx(100 / 3)
    assert rows[0]["pct_depth_5plus"] == pytest.approx(200 / 3)


def test_pileup_counts_reads_as_phylobc_does(tmp_path):
    # genome of 8 positions; 2 and 7 absent from the pileup (depth 0)
    lines = [
        ("1", "A", "1", "^].", "I"),            # read start + mapping quality: 1 read
        ("3", "C", "2", ".,$", "II"),           # read end: 2 reads
        ("4", "G", "3", ".-1Cc,", "III"),        # deletion annotation -1C; 'c' is a read: 3 reads
        ("5", "T", "4", ".+2AG.,,", "IIII"),    # insertion annotation +2AG: 4 reads
        ("6", "A", "0", "*", "*"),              # all bases filtered: depth 0, not one read
        ("8", "G", "5", "..*..", "IIIII"),      # '*' is a read with a deletion here: 5 reads
    ]
    p = tmp_path / "S_sub1_piledup.txt"
    p.write_text("".join("\t".join(("MN908947.3",) + l) + "\n" for l in lines))
    counts, n_col4 = depth_categories.pileup_depth_counts(str(p), genome_length=8)
    assert counts == {0: 3, 1: 1, 2: 1, 3: 1, 4: 1, 5: 1}
    assert n_col4 == 0
    s = depth_categories.summarize_counts(counts)
    assert s["n_sites"] == 8 and s["mean_depth"] == pytest.approx(15 / 8)
    assert s["pct_depth_0"] == pytest.approx(37.5) and s["pct_depth_4plus"] == pytest.approx(25)


def test_pileup_col4_mismatch_is_reported(tmp_path):
    p = tmp_path / "x_piledup.txt"
    p.write_text("MN908947.3\t1\tA\t3\t..\tII\n")  # column 4 says 3, two bases shown
    counts, n_col4 = depth_categories.pileup_depth_counts(str(p), genome_length=1)
    assert counts == {2: 1} and n_col4 == 1


def test_parse_label():
    assert summarize_depth_categories.parse_label("SRR26069290_sub0.8") == ("SRR26069290", "", "0.8x")
    assert summarize_depth_categories.parse_label("SRR26069290") == ("SRR26069290", "", "full")
    assert summarize_depth_categories.parse_label("EPI_ISL_18106665_err_artMSv3.simulated_0.2x_cov") == \
        ("EPI_ISL_18106665", "artMSv3", "0.2x")


def test_depth_categories_does_not_need_plotting_libraries():
    import subprocess
    code = ("import sys; sys.path.insert(0, %r); import depth_categories, summarize_depth_categories; "
            "print('matplotlib' in sys.modules)") % os.path.join(os.path.dirname(__file__), "..", "paper")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout.strip()
    assert out == "False"
