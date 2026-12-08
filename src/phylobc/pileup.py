"""Pileup read strings and per-read likelihoods."""

import numpy as np

# Order of the likelihood, prior and posterior vectors; index 4 ('-') is a placeholder.
BASES = ['A','C','G','T','-']


def strip_read_markers(match_str):
    """Reduce a pileup read-bases string to one character per read.

    Removes read-start markers (^ plus the mapping-quality character, which
    can be any character), read-end markers ($), and insertion/deletion
    annotations. An annotation is +N or -N followed by exactly N bases, so
    the parser reads the length rather than matching letters: in '.-1Gg' the
    deleted base is 'G' and 'g' is the next read.
    """
    reads = []
    i = 0
    n = len(match_str)
    while i < n:
        c = match_str[i]
        if c == '^':  # read start; the next character is its mapping quality
            i += 2
        elif c == '$':  # read end
            i += 1
        elif c == '+' or c == '-':  # indel annotation: +N/-N then N bases
            j = i + 1
            while j < n and match_str[j].isdigit():
                j += 1
            if j == i + 1:
                raise ValueError(f"indel marker without a length in pileup bases: {match_str!r}")
            i = j + int(match_str[i + 1:j])
        else:
            reads.append(c)
            i += 1
    return ''.join(reads)


def get_other_match(m,e):
    # probs             A       C       G       T       -
    match m:
        case 'R': #     X               X
            return [(1-e)/2, e/2    , (1-e)/2, e/2    ,  0]
        case 'Y': #             X               X
            return [e/2    , (1-e)/2, e/2    , (1-e)/2,  0]
        case 'S': #             X       X
            return [e/2    , (1-e)/2, (1-e)/2, e/2    ,  0]
        case 'W': #     X                       X
            return [(1-e)/2, e/2    , e/2    , (1-e)/2,  0]
        case 'K': #                     X       X
            return [e/2    , e/2    , (1-e)/2, (1-e)/2,  0]
        case 'M': #     X       X
            return [(1-e)/2, (1-e)/2, e/2    , e/2    ,  0]
        case 'B': #             X       X       X
            return [e      , (1-e)/3, (1-e)/3, (1-e)/3,  0]
        case 'D': #     X               X       X
            return [(1-e)/3, e      , (1-e)/3, (1-e)/3,  0]
        case 'H': #     X       X               X
            return [(1-e)/3, (1-e)/3, e      , (1-e)/3,  0]
        case 'V': #     X       X       X
            return [(1-e)/3, (1-e)/3, (1-e)/3, e      ,  0]

def get_q(ref, m, e):
    qualities = [e/3]*4 + [0]
    if m==',' or m=='.':
        m = ref
    if m.upper() in BASES:
        qualities[BASES.index(m.upper())] = 1-e
        return qualities
    elif m=='*' or m=='N' or m=='n': # deletion placeholder or unknown base (either strand): uninformative
        return [1]*5
    elif m.upper() in ['R','Y','S','W','K','M','B','D','H','V']:
        return get_other_match(m.upper(),e)
    return [np.nan]*5


def read_likelihoods(ref_base, match_str, phred_list):
    """Per-read likelihood rows (A, C, G, T, -) for one position's reads."""
    return np.array([get_q(ref_base, m, pow(10, -(ord(p) - 33) / 10.0)) for m, p in zip(match_str, phred_list)], dtype='float')
