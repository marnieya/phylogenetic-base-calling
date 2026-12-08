"""Tronko prior (PP) files."""

import numpy as np


def read_priors(path):
    """Read a tronko PP file into {pos: array([A, C, G, T, 0])}."""
    priors = {}
    with open(path) as f:
        next(f)
        for line in f:
            (pos,prior_A,prior_C,prior_G,prior_T) = (float(i) for i in str.split(line.strip("\n"), '\t'))
            priors[int(pos)] = np.array([prior_A,prior_C,prior_G,prior_T,0],dtype='float64')
    return priors
