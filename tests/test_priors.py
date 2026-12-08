"""Tests for tronko prior formatting (phylobc format-priors) on generated data."""

import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from phylobc.priors import FORMATTED_HEADER, format_priors, read_priors

REPO = Path(__file__).resolve().parent.parent
ENV = {**os.environ, "PYTHONPATH": os.pathsep.join(filter(None, [str(REPO / "src"), os.environ.get("PYTHONPATH")]))}


def _raw_lines(n, seed=0):
    rng = random.Random(seed)
    lines = []
    for _ in range(n):
        p = [rng.random() for _ in range(4)]
        t = sum(p)
        lines.append("\t".join(f"{x / t:.6f}" for x in p))
    return lines


def _write_raw(path, n, seed=0):
    path.write_text("\n".join(_raw_lines(n, seed)) + "\n")
    return path


def test_small_file_format(tmp_path):
    raw = tmp_path / "raw.txt"
    raw.write_text("1.000000\t0.000000\t0.000000\t0.000000\n0.25\t0.25\t0.25\t0.25\n")
    out = tmp_path / "s.PP.txt"
    assert format_priors(raw, out) == 2
    assert out.read_text() == (
        "position        PP_A    PP_C    PP_G    PP_T\n"
        "   1\t1.000000\t0.000000\t0.000000\t0.000000\n"
        "   2\t0.25\t0.25\t0.25\t0.25\n"
    )


@pytest.mark.skipif(shutil.which("nl") is None, reason="needs the nl utility")
def test_matches_preprint_shell_step(tmp_path):
    """Same bytes as step0's: echo "<header>"; nl -w4 -s $'\\t' <raw> (incl. positions >= 10000)."""
    raw = _write_raw(tmp_path / "raw.txt", 10_050)
    numbered = subprocess.run(["nl", "-w4", "-s", "\t", str(raw)], capture_output=True, text=True, check=True).stdout
    out = tmp_path / "s.PP.txt"
    format_priors(raw, out)
    assert out.read_text() == FORMATTED_HEADER + "\n" + numbered


def test_read_back(tmp_path):
    raw = _write_raw(tmp_path / "raw.txt", 5)
    out = tmp_path / "s.PP.txt"
    format_priors(raw, out)
    priors = read_priors(out)
    assert sorted(priors) == [1, 2, 3, 4, 5]
    first = [float(x) for x in _raw_lines(5)[0].split("\t")]
    assert list(priors[1][:4]) == first and priors[1][4] == 0


def test_rejects_already_formatted(tmp_path):
    raw = _write_raw(tmp_path / "raw.txt", 3)
    once = tmp_path / "once.txt"
    format_priors(raw, once)
    with pytest.raises(ValueError, match="already formatted"):
        format_priors(once, tmp_path / "twice.txt")
    assert not (tmp_path / "twice.txt").exists()


@pytest.mark.parametrize("bad_line,match", [
    ("0.1\t0.2\t0.7", "expected 4"),
    ("   1\t0.1\t0.2\t0.3\t0.4", "expected 4"),
    ("0.1\t0.2\tx\t0.7", "non-numeric"),
])
def test_rejects_malformed_lines(tmp_path, bad_line, match):
    raw = tmp_path / "raw.txt"
    raw.write_text("0.25\t0.25\t0.25\t0.25\n" + bad_line + "\n")
    with pytest.raises(ValueError, match=match):
        format_priors(raw, tmp_path / "out.txt")
    assert not (tmp_path / "out.txt").exists()


def test_never_writes_over_its_input(tmp_path):
    raw = _write_raw(tmp_path / "raw.txt", 3)
    before = raw.read_text()
    with pytest.raises(ValueError, match="different file"):
        format_priors(raw, raw)
    assert raw.read_text() == before


def test_cli(tmp_path):
    raw = _write_raw(tmp_path / "raw.txt", 3)
    cmd = [sys.executable, "-m", "phylobc", "format-priors", "--raw", str(raw)]
    ok = subprocess.run([*cmd, "--out", str(tmp_path / "s.PP.txt")], env=ENV, capture_output=True, text=True)
    assert ok.returncode == 0 and "3 positions" in ok.stdout
    bad = subprocess.run([*cmd, "--out", str(raw)], env=ENV, capture_output=True, text=True)
    assert bad.returncode == 1 and "different file" in bad.stderr
