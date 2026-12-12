"""paper/amplicons.py and paper/amplicon_depth.py on small synthetic inputs."""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "paper"))
import amplicon_depth  # noqa: E402
import amplicons  # noqa: E402

# three tiled amplicons, v2-style names and pools, one alternative primer
BED = """\
MN908947.3\t0\t5\tnCoV-2019_1_LEFT\tnCoV-2019_1\t+
MN908947.3\t30\t35\tnCoV-2019_1_RIGHT\tnCoV-2019_1\t-
MN908947.3\t20\t25\tnCoV-2019_2_LEFT\tnCoV-2019_2\t+
MN908947.3\t22\t27\tnCoV-2019_2_LEFT_alt1\tnCoV-2019_2\t+
MN908947.3\t55\t60\tnCoV-2019_2_RIGHT\tnCoV-2019_2\t-
MN908947.3\t45\t50\tnCoV-2019_3_LEFT\tnCoV-2019_1\t+
MN908947.3\t75\t80\tnCoV-2019_3_RIGHT\tnCoV-2019_1\t-
"""


def _bed(tmp_path, text=BED, name="scheme.bed"):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_read_scheme_inserts_and_unique_parts(tmp_path):
    a = amplicons.read_scheme(_bed(tmp_path))
    assert [x.number for x in a] == [1, 2, 3]
    assert [x.pool for x in a] == ["1", "2", "1"]
    # inserts (1-based): after the left primer(s) to before the right primer(s); amplicon 2's
    # alternative left primer ends at 27, so its insert starts at 28
    assert [(x.insert_start, x.insert_end) for x in a] == [(6, 30), (28, 55), (51, 75)]
    # unique parts: inserts minus the neighbours' inserts
    assert [(x.unique_start, x.unique_end) for x in a] == [(6, 27), (31, 50), (56, 75)]


def test_read_scheme_v5_names_and_errors(tmp_path):
    v5 = "MN908947.3\t47\t78\tSARS-CoV-2_1_LEFT\t1\t+\tACGT\nMN908947.3\t419\t447\tSARS-CoV-2_1_RIGHT\t1\t-\tACGT\n"
    a = amplicons.read_scheme(_bed(tmp_path, v5, "v5.bed"))
    assert a == [amplicons.Amplicon(1, "1", 79, 419, 79, 419)]
    with pytest.raises(ValueError, match="lacks a LEFT or RIGHT"):
        amplicons.read_scheme(_bed(tmp_path, v5.splitlines()[0] + "\n", "half.bed"))
    with pytest.raises(ValueError, match="primer name"):
        amplicons.read_scheme(_bed(tmp_path, "MN908947.3\t1\t5\tprimer1\t1\t+\n", "bad.bed"))


def test_amplicon_depth_end_to_end(tmp_path):
    bed = _bed(tmp_path)
    # depth 2 on positions 1-40, 0 on 41-60 (amplicon 2's second half and 3's start), 5 on 61-80
    lines = [f"MN908947.3\t{p}\tA\t{d}\t{'.' * d}\t{'I' * d}\n" for p, d in
             [(p, 2) for p in range(1, 41)] + [(p, 5) for p in range(61, 81)]]
    pile = tmp_path / "S1_sub1_piledup.txt"
    pile.write_text("".join(lines))
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("Run,ubam_path,primer_scheme\nS1,/x.bam,scheme.bed\n")
    out = tmp_path / "amp.tsv"
    amplicon_depth.main(["--pileups", str(pile), "--out", str(out), "--scheme-map", str(sheet),
                         "--bed-dir", str(tmp_path), "--genome-length", "80"])
    rows = [l.split("\t") for l in out.read_text().splitlines()]
    head, body = rows[0], rows[1:]
    r = [dict(zip(head, b)) for b in body]
    assert [x["amplicon"] for x in r] == ["1", "2", "3"]
    assert r[0]["sample"] == "S1_sub1" and r[0]["run"] == "S1" and r[0]["depth"] == "1x" and r[0]["scheme"] == "scheme.bed"
    assert float(r[0]["mean_depth"]) == 2 and float(r[0]["pct_depth_2"]) == 100
    # amplicon 2: insert 28-55 = 13 sites at 2 (28-40) and 15 at 0 (41-55)
    assert float(r[1]["mean_depth"]) == pytest.approx(26 / 28, abs=1e-4)
    assert float(r[1]["pct_depth_0"]) == pytest.approx(100 * 15 / 28, abs=1e-4)
    # its unique part 31-50: 10 sites at 2, 10 at 0
    assert float(r[1]["unique_mean_depth"]) == pytest.approx(1.0)
    # amplicon 3: insert 51-75 = 10 at 0 (51-60), 15 at 5
    assert float(r[2]["mean_depth"]) == pytest.approx(75 / 25)


def test_amplicon_depth_needs_a_scheme(tmp_path):
    pile = tmp_path / "S9_sub1_piledup.txt"
    pile.write_text("MN908947.3\t1\tA\t1\t.\tI\n")
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("Run,primer_scheme\nS1,scheme.bed\n")
    with pytest.raises(SystemExit, match="no primer scheme for run S9"):
        amplicon_depth.main(["--pileups", str(pile), "--out", str(tmp_path / "o.tsv"),
                             "--scheme-map", str(sheet), "--bed-dir", str(tmp_path)])
