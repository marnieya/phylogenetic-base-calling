"""Tronko prior (PP) files.

print-PP (tronko) writes one line per reference position with four
tab-separated probabilities (A, C, G, T) and no position or header.
format_priors adds both; read_priors reads the formatted file (and the
corrected files written by error_estimate, which have the same columns).
"""

import os

import numpy as np

from phylobc.fileio import atomic_write

# Header and position format of the preprint's formatting step
# (step0: echo "<header>"; nl -w4 -s $'\t'), kept byte-for-byte.
FORMATTED_HEADER = "position        PP_A    PP_C    PP_G    PP_T"
N_BASES = 4


def format_priors(raw_path, out_path):
    """Write a formatted copy of a raw print-PP file: header + 1-based position column.

    Refuses to write over its input, and rejects input that is already
    formatted or whose lines are not four numbers.
    """
    if os.path.exists(out_path) and os.path.samefile(raw_path, out_path):
        raise ValueError(f"{out_path}: output must be a different file from the input")
    with open(raw_path) as f:
        lines = f.read().splitlines()
    if lines and lines[0].lstrip().startswith("position"):
        raise ValueError(f"{raw_path}: already formatted (starts with a header)")
    for n, line in enumerate(lines, start=1):
        fields = line.split('\t')
        if len(fields) != N_BASES:
            raise ValueError(f"{raw_path}, line {n}: expected {N_BASES} tab-separated probabilities, found {len(fields)} fields")
        try:
            [float(x) for x in fields]
        except ValueError:
            raise ValueError(f"{raw_path}, line {n}: non-numeric probability in {line!r}")
    with atomic_write(out_path) as f:
        f.write(FORMATTED_HEADER + '\n')
        for pos, line in enumerate(lines, start=1):
            f.write(f"{pos:>4}\t{line}\n")
    return len(lines)


def read_priors(path):
    """Read a tronko PP file into {pos: array([A, C, G, T, 0])}."""
    priors = {}
    with open(path) as f:
        next(f)
        for line in f:
            (pos,prior_A,prior_C,prior_G,prior_T) = (float(i) for i in str.split(line.strip("\n"), '\t'))
            priors[int(pos)] = np.array([prior_A,prior_C,prior_G,prior_T,0],dtype='float64')
    return priors
