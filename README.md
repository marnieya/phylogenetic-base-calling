# phylogenetic-base-calling

Phylogenetically informed base calling: uses a phylogenetic placement of an assembly (tronko priors) together with the reads to call bases at positions where the standard assembly is uncertain.

The code is being reorganized into an installable tool and Snakemake workflows; the layout below is the target, and some folders are not filled yet.

## Layout

```
src/phylobc/          the tool (installable package)
src/error_estimate/   error_estimate.c: corrects tronko priors for sequencing error (docs/error_estimate.md)
paper/                code for the paper's evaluation and figures; not part of the installed package
scripts/legacy/       the shell scripts used for the 2026 preprint, kept for provenance
tests/                pytest suite
docs/                 tool documentation
```

## Install

```
pip install -e ".[test]"
gcc -O2 -o src/error_estimate/error_estimate src/error_estimate/error_estimate.c -lm
```

## Tests

```
pytest
```

The regression test compares output on a real sample to known-good output. Real data is not in the repo: the test reads it from `$PHYLOBC_REGRESSION_DATA` and is skipped when that is unset.
