"""Checks for analysis/indel_fix_impact helpers."""

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "analysis" / "indel_fix_impact" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


common = _load("_common")


@pytest.mark.parametrize("bases, old, new", [
    (".-1tt,,", ".,,", ".t,,"),          # read after a deletion marker swallowed by the old regex
    (".+2AGA,", ".,", ".A,"),            # same for insertions
    (".+1A*,", ".,", ".*,"),             # old insertion regex also swallowed '*'
    (".-1A*,", ".*,", ".*,"),            # ...the deletion regex did not
    ("^].$,", ".,", ".,"),               # markers only: no difference
    (".-12ACGTACGTACGT,", ".,", ".,"),   # exact-length multi-digit indel: no difference
])
def test_old_vs_new_parser(bases, old, new):
    cb = common.load_call_bases()
    assert common.old_strip(bases) == old
    assert cb.strip_read_markers(bases) == new


def test_subsequence_map():
    scan = _load("scan_pileups")
    assert scan.subsequence_map(".,,", ".t,,") == [0, 2, 3]
    assert scan.subsequence_map("x", ".,") is None
