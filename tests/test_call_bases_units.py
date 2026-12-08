"""Unit tests for individual functions in src/phylobc/call_bases.py."""

import importlib.util
from pathlib import Path

import pytest

_PATH = Path(__file__).resolve().parent.parent / "src" / "phylobc" / "call_bases.py"
_spec = importlib.util.spec_from_file_location("call_bases", _PATH)
call_bases = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(call_bases)


@pytest.mark.parametrize(
    "bases,expected",
    [
        ("", ""),
        (".,.,", ".,.,"),
        ("AcGt*", "AcGt*"),
        # read start: ^ plus one mapping-quality character, which may itself
        # be a special character
        ("^I.^!,", ".,"),
        ("^$.^^,^+.^-,", ".,.,"),
        # read end
        (".$,$", ".,"),
        ("^I.$", "."),
        # insertions / deletions followed by a match
        ("..+2AG..", "...."),
        (".-1C..", "..."),
        # ... followed by a read whose base is a letter: only N bases belong
        # to the annotation
        (".+2AGt..", ".t.."),
        (".-1Gg..", ".g.."),
        (".-1tt,,", ".t,,"),
        # multi-digit lengths, and annotation bases that are not ACGTN
        (".-12ACGTACGTACGTa", ".a"),
        (".+1*.", ".."),
        (".+3NnR,", ".,"),
        # annotation at the very end
        (".,-2AC", ".,"),
    ],
)
def test_strip_read_markers(bases, expected):
    assert call_bases.strip_read_markers(bases) == expected


def test_strip_read_markers_rejects_indel_without_length():
    with pytest.raises(ValueError):
        call_bases.strip_read_markers(".+A.")


@pytest.mark.parametrize("read", ["*", "N", "n"])
def test_uninformative_reads(read):
    assert call_bases.get_q("A", read, 0.001) == [1] * 5


@pytest.mark.parametrize("read,base_idx", [(".", 0), (",", 0), ("C", 1), ("g", 2), ("T", 3)])
def test_informative_reads(read, base_idx):
    e = 0.001
    q = call_bases.get_q("A", read, e)
    assert q[base_idx] == 1 - e
    assert all(q[i] == e / 3 for i in range(4) if i != base_idx)
    assert q[4] == 0
