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

## Priors

```
phylobc format-priors --raw <print-PP output> --out <prefix>.PP.txt
```

Adds the header row and the 1-based position column to a raw tronko `print-PP` file (four tab-separated probabilities per line), the format `phylobc call` and `error_estimate` read. It writes a new file and never edits the raw one; already formatted input is rejected. The corrected priors come from `error_estimate` (see `docs/error_estimate.md`), run on the formatted file.

## Base calling

```
phylobc call --pileup <sample>_piledup.txt --msa <indexing_msa>.fasta \
             --priors <prefix>.PP.txt --corrected-priors corrected.<prefix>.PP.txt \
             --label <sample> --out-prefix <dir>/<sample>_prob_calls
```

Writes one complete call file per prior-scaling condition (default `MLE,0.001,0.0`; set with `--conditions`): `<out-prefix>_pr_scaling<condition>_precise.txt`, with a header row and the columns `sample,pos,n_reads,GT,SA,PR,LL,PP,PR_val,LL_val,PP_val`. The indexing MSA has 3 records for a subsample (ground truth, reference, subsample assembly) or 2 at full depth (ground truth, reference). A rerun replaces the files. Without installing, run `python -m phylobc call ...` with `src/` on `PYTHONPATH`.

## Tests

```
pytest
```

The regression test compares output on a real sample to known-good output. Real data is not in the repo: the test reads it from `$PHYLOBC_REGRESSION_DATA` and is skipped when that is unset.
