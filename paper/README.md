# Paper code

Evaluation and figure code for the paper. Not part of the installed `phylobc` package. The modules import each other by name, so run them from this folder.

```
get_subsample_n_reads.py               # read counts for each subsampling depth
python aggregate_depth.py {real|sim|all} <dir>   # per-position depth tables from the pileups
python summarize_depth_categories.py --pileups ... --out T   # per sample: % sites at 0/1/2/3/4+ reads
python amplicon_depth.py --pileups ... --out T (--bed B | --scheme-map S --bed-dir D)   # per sample and amplicon
python plot_main_figures.py            # main ROC-like curves and coverage figures
python plot_supp_figures.py            # supplemental figures
```

### Module dependencies

```
plot_main_figures.py  ─┬─> roc_real_data.py ─┬─> compare_nucleotides.py
plot_supp_figures.py  ─┤                     └─> plot_common.py
                        ├─> roc_sim_data.py  ───> compare_nucleotides.py, plot_common.py
                        ├─> coverage_data.py ───> plot_common.py
                        └─> plot_main_figures.py   (plot_supp_figures.py only)
```
