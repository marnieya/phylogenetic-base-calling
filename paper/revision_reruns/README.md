# Re-runs for the preprint revision

`run.sh` runs the new assemblies, alignments and base calls needed for the revision, on one server (ponderosa), until the Snakemake workflow replaces it. It follows the preprint's shell scripts (`scripts/legacy/`) and uses `phylobc` and `error_estimate` from this repo. It only runs the depths used in the preprint figures.

The preprint's results folder is only read. Everything is written under `OUT`.

## Setup

```
cp config.example.sh config.sh        # fill in the paths; config.sh is not tracked
./run.sh preflight                    # checks tools, paths and inputs; builds error_estimate
```

Tools on `PATH` (or set in the config): `miniwdl`, `mafft`, `seqtk`, `samtools`, `make` and a C compiler, Python 3.10+ with numpy, `art_illumina` (ART 2.5.8 or later, for `-c`), and `fasterq-dump` (long reads).

## Stages

Run in this order. Each stage can be rerun: finished units are skipped and failed ones are retried. `JOBS` units run at a time. `LIMIT=2 ./run.sh <stage>` starts at most two units, for a trial.

| stage | what it does | output (under `OUT`) |
|---|---|---|
| `real-mincov` | Real subsamples (sub0.8, 1, 3, 5, 10, 20; from the preprint's subsample uBAMs) assembled with `min_coverage` 1 and 2, otherwise as in the preprint (`skip_mark_dupes=true`, primer BED). Indexing MSA: ground truth (the preprint's full-depth assembly) + reference + subsample assembly. For evaluating SA only: no pileup, priors or calls. `min_coverage` 3 is the preprint's existing assembly. Runs in `RESUB_SHEET` are skipped here. | `real_mincov/mincov<k>/<SRR>_files/` |
| `real-resub-full` | For the runs in `RESUB_SHEET` (`Run,primer_scheme`): the full-depth assembly re-run with the preprint's settings (`min_coverage=20`, `skip_mark_dupes=true`, primer BED), from the full-depth FASTQs. Its `outputs.json` gives the read counts (SRR27944758's preprint record holds a task's outputs, without the alignment statistics). Its FASTA is compared with the preprint ground truth (`comparison_with_preprint_gt.txt`), which stays the ground truth. | `real_resub/<SRR>_files/full/` |
| `real-resubsample` | For the same runs: the subsampling redone as for the 2026-03-18 subsample uBAMs, i.e. read counts from the re-run full-depth assembly's pipeline outputs (`get_subsample_n_reads.py`), `seqtk sample -s1000` on the full-depth FASTQs, then uBAMs. For SRR27944758, whose preprint subsamples came from the 03-09 uBAMs, which have about half the reads. | `real_resub/<SRR>_files/` |
| `real-resub-assemble` | Their assemblies at `min_coverage` 1 and 2 (SA only, into `real_mincov/`) and 3 (with pileup and indexing MSA; these go to tronko and get calls, replacing the preprint's subsamples of that run). | `real_resub/<SRR>_files/`, `real_mincov/mincov<k>/` |
| `real-current` | One folder for the current real dataset: per run, links to its min_coverage-3 subsamples at every label in `REAL_ALL_DEPTHS` (from `real_resub/` for the runs in `RESUB_SHEET`, otherwise the preprint's) and its full-depth files and ground truth (the preprint's). Links only. `sources.tsv` lists where each label comes from, or `missing`. Input for `../aggregate_depth.py` and `../summarize_depth_categories.py`. | `real_current/<SRR>_files/`, `real_current/sources.tsv` |
| `sim-art-simulate` | ART (`-ss MSv3`) reads from the 70 GISAID genomes at `SIM_DEPTHS` (default the real paper labels 0.8, 1, 3, 5, 10, 20×; the preprint's custom simulation used 0.2–5×), in the custom simulation's layout: 215 bp pairs, 480 bp fragments (50 bp between mates), depth × length / 430 pairs. The seed comes from the sample label, so reruns give the same reads. N masking off (`-nf 0`, `ART_MASK_N`): with ART's default, windows holding an N get no reads (45 of the 70 genomes have N runs), so it writes fewer reads than asked and the depth drops around each N run. | `sim_art/<EPI>_files/fastq/` |
| `sim-art-assemble` | uBAM, assembly as for the custom simulation (`aligner=bwa min_coverage=0`), pileup, indexing MSA. | `sim_art/<EPI>_files/` |
| `sim-gs-trial [EPI] [D]` | One GENOMICON-Seq simulation and assembly (default: first genome, 1×) under `sim_gs_trial/<time>/`, outside the stage state. Prints the target and written read pairs, the pileup depth distribution and the called bases. Use it to check how `NUM_READS` maps to depth before the full run (`GS_DEPTH_SCALE`; `NUM_READS` counts reads, `GS_READS_PER_UNIT` 1). The pipeline runs in two passes so the mutation tables can be copied before its cleanup deletes them. | `sim_gs_trial/` |
| `sim-gs-simulate` | GENOMICON-Seq v1.2.4 (Docker `GS_IMAGE`, Snakefile and config template from `GS_REPO`), amplicon mode: PCR of the ARTIC v5.3.2 pools (`GS_PRIMER_BED`, one reaction per pool) on each of the 70 genomes, a linear genome with almost no mutations (`GS_MUTATION_RATE` 1e-6 per base per copy: the pipeline needs at least one mutated copy; about 30 mutations over the 1000 genome copies, each in one copy, so 0.1% of templates at each mutated site; tables kept with the reads), then InSilicoSeq reads with the MiSeq model (300 bp; this InSilicoSeq has no NextSeq model, and NovaSeq's 150 bp reads leave the middle of each ~400 bp amplicon uncovered, because GENOMICON-Seq sequences whole amplicons without fragmenting them). `NUM_READS` per reaction = target pairs × 2 / `GS_READS_PER_UNIT` / pools × `GS_DEPTH_SCALE`, target pairs = depth × length / (2 × 300), × `GS_DEPTH_SCALE` 2.1 so the pileup mean is near the label (calibrated on a 10× trial). The pools' reads are joined into one pair of FASTQs. Labels `<EPI>_err_gsmiseq.simulated_<d>x_cov`. | `sim_gs/<EPI>_files/fastq/` (+ `.genomicon_config.yml`, `.genomicon_params.tsv`) |
| `sim-gs-assemble` | uBAM, assembly with `aligner=bwa min_coverage=0 skip_mark_dupes=true` and primer trimming with the same BED (the reads contain primers), pileup, indexing MSA. | `sim_gs/<EPI>_files/` |
| `long-download` | Long-read runs from `LONG_SHEET` (`sample_id,sra,platform,primer_bed`; template: `long_read_samples.example.csv`). | `long_read/<id>_files/fastq/` |
| `long-full` | Full-depth assembly (`aligner=minimap2`, `min_coverage=20` as for the real full depth, primer BED), pileup, 2-record MSA. This is the ground truth. | `long_read/<id>_files/` |
| `long-subsample` | Subsamples at the real-data depths (`seqtk sample -s1000`, read count from the full-depth assembly), assembly with `min_coverage=3`, pileup, indexing MSA. | `long_read/<id>_files/` |
| `tronko-batch [NAME [DATASET...]]` | One FASTA of the assemblies still without priors (redone real subsamples, ART and long-read), each named by its sample label, plus a manifest. Assemblies with no called bases are listed separately, not placed. Datasets to include: `real_resub`, `sim_art`, `sim_gs`, `long_read` (default all), e.g. `tronko-batch batch1 real_resub sim_art` while another dataset is still running. | `tronko_batches/NAME.{fasta,tsv,no_bases.txt}` |
| *(Bridges-2, by hand)* | `tronko-assign` + `print-PP` on the batch FASTA (job templates: data dir `notes/tronko_jobs/`). Copy the `<label>.PP.txt` files back to the server. | |
| `tronko-import DIR` | Sorts the `print-PP` files into the unit folders. Never replaces a file that is already there. Each file must be raw print-PP output of 29,891 lines (`TRONKO_PP_ROWS`) of four tab-separated numbers, as for the 2023-08-14 database (Wuhan-Hu-1 without its poly-A tail); others are not imported. | `<unit folder>/tronko_PP/raw/` |
| `call` | `phylobc format-priors`, `error_estimate` (log with ε kept), `phylobc call` (all three prior-scaling conditions). | `<unit folder>/tronko_PP/`, `<unit folder>/calls/` |
| `concat` | One call file per dataset and condition, with one header. | `real_resub/`, `sim_art/`, `sim_gs/`, `long_read/`: `all_calls_pr_scaling<c>_precise.txt` |
| `status` | Finished and failed units per stage, with log paths. | |

Only one run of a stage at a time: a second `./run.sh <stage>` refuses to start while the first is running (`status` marks it as running); different stages can run side by side. Logs: `OUT/logs/<stage>/<unit>.log`. Markers: `OUT/state/<stage>/<unit>.{done,failed}`. The miniwdl run folders are kept under `.../runs/` unless `KEEP_RUN_DIRS=0`. A leftover run folder from a failed attempt is renamed `*.failed.<time>`, not deleted.

## Notes

- The ART sample labels (`<EPI>_err_artMSv3.simulated_<d>x_cov`) follow the custom simulation's pattern, so the paper code reads them with `error_rate = artMSv3`.
- `REAL_SUB_SHEET` must list the uBAMs the preprint's final subsample assemblies were made from: the 2026-03-18 batch (`subsample_ubam_paths_20260318.csv`, with absolute paths). The 2026-03-09 batch has about half the reads. `preflight` counts how many uBAMs still exist, and checks that `get_subsample_n_reads.py` reproduces the read count of the sheet's first depth-20 uBAM, i.e. that redone subsamples follow the same procedure.
- Not yet checked on the server: that `fastq_to_ubam.wdl` accepts a single FASTQ (long reads), and the long-read pileup settings. `samtools mpileup` runs with its defaults, as in the preprint, including a minimum base quality of 13.
- Tested locally end to end on a toy genome, with stand-ins for miniwdl, ART, samtools and fasterq-dump.
