"""Unit tests for individual functions in scripts/call_bases.py."""

import importlib.util
from pathlib import Path

import pytest

_PATH = Path(__file__).resolve().parent.parent / "scripts" / "call_bases.py"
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
