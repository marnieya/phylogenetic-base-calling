# Legacy scripts (2026 preprint)

The shell scripts document how the data for the 2026 preprint was produced. They are not meant to be run as a pipeline and still use the paths of that time (e.g. `scripts/call_bases.py`, now the `phylobc call` command, which takes explicit input and output paths; the plotting and coverage scripts are now in `paper/`). The exact preprint code is at the `preprint-2026` tag.

```
step0_run_all_steps.sh                # outlines how the shell scripts fit together
├─ step1_sra_to_fastq.sh              # download/prepare real SRA reads
├─ step1_gisaid_to_fastq.sh           # simulate reads from GISAID genomes
├─ step2_fastq_to_ubam.sh             # fastq -> UBAM (real, simulated, and sub20 replicates)
├─ get_subsample_n_reads.py           # read counts for each subsampling depth (now in paper/)
├─ step3_call_bases_from_pileup.sh
│   └─ call_bases.py                  # per-position base calling from pileups (now `phylobc call`)
├─ plot_main_figures.py, plot_supp_figures.py   (now in paper/)
└─ aggregate_coverage.sh              (now in paper/)
```

`plot_roc.py`, `plot_roc_simulated.py` and `probgen_plot_roc.py` are the earlier all-in-one plotting scripts. They are not imported by the current code.
