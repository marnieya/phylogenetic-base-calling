# Indel-fix impact analysis

Measures how much two `call_bases.py` fixes change the preprint results:

- **5922844**: pileup indel markers (e.g. `-1t`: "this read has a 1-base deletion, `t`,
  starting at the next position") are now removed by their declared length. The
  preprint-2026 regexes (`-[0-9]+[ACGTNacgtn]+`, `\+[0-9]+[ACGTNacgtn*#]+`) instead removed
  every letter in a row after the marker. So if the next read was itself a letter, i.e. a
  base that differs from the reference, that read was removed too: `.-1tt,,` (4 reads) became
  `.,,` (3 reads) instead of `.t,,`. Reads matching the reference (`.`/`,`) stopped the regex
  and were kept, so the only reads ever lost were non-reference bases (and, after an
  insertion, uninformative `*` reads). That biases the likelihoods toward the reference at
  positions right after an indel. Also, the shortened read string was still paired with the
  full quality string in order, so each read after a removed one was scored with the
  next read's quality.
- **0ade702**: a lowercase `n` read is now uninformative. In preprint-2026 it made every
  likelihood NaN; `np.nanargmax` then raised while writing the MLE file, so that
  pileup got partial MLE rows and no 0.001 / 0.0 rows.

"Before" is tag `preprint-2026` (62cdc85); "after" is the fixed code (default `HEAD`).

## Original vs revised: nothing is overwritten

| Version | Where | File names |
|---|---|---|
| original (preprint) | the cluster sample dirs and `all_calls_*` files | unchanged, **only read** |
| preprint-2026 re-run | `$OUT/recalls/preprint2026_rerun/<sample>_files/` | `..._precise__PREPRINT2026_RERUN.txt` |
| revised (fixed code) | `$OUT/recalls/revised/<sample>_files/` | `..._precise__REVISED.txt` |
| revised concatenated | `$OUT/revised_concat/{real,sim}/` | `all_calls_pr_scaling<c>_precise__REVISED.txt` (labels already in the original file) and `not_in_original_concat_pr_scaling<c>_precise__REVISED.txt` (re-called labels the original lacks) |

`call_bases.py` writes next to its inputs. `recall.py` therefore runs it in a staging
dir of symlinks to the original inputs, never linking the existing `*_prob_calls_*`
outputs, and creates each output file with exclusive create. It records size and mtime
of every original file before and after the run (`recalls/originals_untouched_check.txt`)
and exits with an error if any changed. It refuses to run if `$OUT/recalls/` already
exists, because `call_bases.py` appends.

## Steps (`run_ponderosa.sh [scan|recall|compare|summarize]`)

1. **scan**, `scan_pileups.py` (read-only, all pileups). A pileup is *in the analysis*
   if it is full depth, a real subsample depth listed in `SUB_DEPTHS` (default
   `sub0.8,sub1,sub3,sub5,sub10,sub20`), or simulated. Full depth is always included:
   its calls don't enter the ROC-like curves, but its PP calls are kept for later use. For every pileup position it
   compares old vs new parsing and records whether `call_bases.py` writes a row there
   (same MSA filters, GT != N). It also counts lowercase `n` reads at written positions
   (predicted crash) and the original row counts per condition. Two items that will
   not be changed are only measured. The first is written positions with only `*`/N reads
   where the gap-rule lookup `subsample_assembly[pos-1]` reads a different character than
   the aligned column (`..._gap_lookup_differs`), and where exactly one of the two is `-`,
   which is the only case that changes the output (`..._gap_rule_affected`). The second is
   whether the last reference position is covered.
   → `scan/pileup_summary.tsv`, `scan/position_diffs.tsv`
2. **recall**, `recall.py`. Re-calls pileups with both code versions. The default,
   `--select affected,missing`, covers two kinds: *affected* pileups (a written position
   parsed differently, or a predicted crash) and *missing* ones (callable, but with no rows
   in an original per-sample call file). Each run's output, including any error, is in a
   `.log` next to its call files; `--select all` re-calls everything.
   → `recalls/` (`runs.tsv` has the exit code and reason for each run), `code/` (the exact
   two `call_bases.py` files used; commits in `recalls/manifest.json`)
3. **compare**, `compare_calls.py`. Compares original vs revised per row. It also checks
   that the preprint-2026 re-run reproduces the originals, so differences can be
   attributed to the fixes.
   For missing pileups, `compare/missing_pileups.tsv` gives the exit codes, the last log
   line of each run (why it failed) and their row count in the original concatenated
   file. Labels not in the original concatenated file are kept out of
   `revised_concat/all_calls_*__REVISED.txt`, so the summary diff in step 4 measures only
   the fixes.
   → `compare/summary.md`, `compare/per_pileup.tsv`, `compare/rows_changed.tsv`,
   `compare/missing_pileups.tsv`, `revised_concat/`
4. **summarize**, `summarize_metrics.py`. Recomputes the paper's crossover and
   coordinate CSVs from the original and from the revised concatenated files, using
   the same functions as the figure scripts but without plotting, and diffs them.
   → `summaries/{original,revised}/*.csv`, `summaries/revised/diff_vs_original.tsv`.
   `summaries/original` should match `figures/preprint_2026/main_figures/*.csv` in the
   data dir.

## Running on ponderosa

```bash
cd <repo clone>; git fetch --tags; git checkout indel-fix-impact
mkdir -p /space/s1/marniella/phylogenetic-base-calling/metadata   # copy position_masks_metadata.csv
                                                                   # and position_regions_metadata.csv here
JOBS=16 PYTHON=python3 analysis/indel_fix_impact/run_ponderosa.sh scan
# look at scan/pileup_summary.tsv, then
JOBS=16 analysis/indel_fix_impact/run_ponderosa.sh recall compare summarize
```

When steps run on different days, set `OUT` explicitly, because the default includes the date.

## Preprint calls vs the 2026 revision's re-calls (`compare_revision.py`)

The revision re-called every preprint unit with the refactored `phylobc` (branch `repo-layout`,
`paper/revision_reruns/run.sh call real_current sim_custom`, then `concat`). Besides the indel fix measured
above, that re-call restricts `error_estimate` to positions with a prior (the 16 real full-depth and 14
simulated units without corrected priors in the preprint now have calls) and includes custom-simulation units
re-assembled or placed for the revision. `compare_revision.py` compares the two sets of concatenated call files
row by row; `summarize_metrics.py` recomputes the paper's summary CSVs from each, with the preprint's figure code.

```bash
OLD_REAL=<preprint>/sra_raw_read_results_bed_dupest      # all_calls_pr_scaling<c>_precise.txt (only read)
OLD_SIM=<preprint>/gisaid_sim_read_results
NEW=<reruns>                                             # run.sh OUT
META=<dir with position_masks_metadata.csv, position_regions_metadata.csv>
R=<output dir>
python3 compare_revision.py --old-real $OLD_REAL --new-real $NEW/real_current \
    --old-sim $OLD_SIM --new-sim $NEW/sim_custom --out $R
python3 summarize_metrics.py run --real-dir $OLD_REAL --sim-dir $OLD_SIM --suffix "" --metadata-dir $META --out $R/summaries/preprint
python3 summarize_metrics.py run --real-dir $R/same_labels/real --sim-dir $R/same_labels/sim --suffix "" --metadata-dir $META --out $R/summaries/revision_same_units
python3 summarize_metrics.py run --real-dir $NEW/real_current --sim-dir $NEW/sim_custom --suffix "" --metadata-dir $META --out $R/summaries/revision_all
python3 summarize_metrics.py diff $R/summaries/preprint $R/summaries/revision_same_units
python3 summarize_metrics.py diff $R/summaries/preprint $R/summaries/revision_all
```

- `$R/summary.md`, `summary_by_depth.tsv`: rows in both versions, identical rows, rows whose read count, GT, SA
  or PP call changed, calls that went correct -> wrong / wrong -> correct, rows in one version only;
  `labels.tsv`: which units each version has; `call_changes.tsv`: every changed call.
- `revision_same_units` vs `preprint`: the change for the same units. `revision_all` vs `preprint`: the numbers
  the revised paper will report (more units). Each `diff` writes `diff_vs_original.tsv` in the second folder.
- Units still waiting for priors (SRR27944758's redone subsamples, re-placed custom-simulation units) show as
  preprint-only until they are called; rerun after their tronko batches are imported.
- Memory: each condition's preprint file is held in memory (the simulated one has tens of millions of rows).
