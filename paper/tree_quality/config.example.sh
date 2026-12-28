# Copy to config.sh (not tracked by git) and fill in. Sourced by run.sh.

# Everything new is written here (not in the preprint's results).
OUT=/space/s1/marniella/phylobc-preprint-2026-revisions/reruns

# Wuhan-Hu-1 reference, the coordinate frame of the priors and the calls.
REF_FASTA=/path/to/phylogenetic-base-calling/SARS_CoV_2_Wuhan_ref_genome.fasta

# Unaligned sequences the benchmark draws from (.fasta, .fasta.gz or .fasta.zst).
# Options: the Nextstrain open (GenBank) bulk download sequences.fasta.zst, or a GISAID download.
# Its companion metadata (Pango lineage, Nextstrain clade, dates) is needed for the later
# clade-scheme stages, not for the benchmark.
POOL_FASTA=/path/to/sequences.fasta.zst

# Benchmark grid
# BENCH_NS="100 500 1000 5000"      # sequences per draw
# BENCH_SEEDS="1"                   # add seeds (e.g. "1 2 3") for spread at a given N
# BENCH_THREADS=4
# BENCH_MIN_LEN=29000               # pool filter: minimum sequence length
# BENCH_MAX_AMBIG=0.05              # pool filter: maximum fraction of N
# BENCH_RAXML_MAX_N=1000            # above this raxml-ng is skipped (it is the expensive step)
# BENCH_FORCE_RAXML=0               # 1: run raxml-ng at every N anyway

# Tools (names on PATH or full paths)
PYTHON=python3
# SEQTK=seqtk
# MAFFT=mafft
# NEXTCLADE=nextclade
# FAMSA=famsa
# FASTTREE=FastTree
# RAXML_NG=raxml-ng
# IQTREE=iqtree2

# --- subsets -------------------------------------------------------------
# The pool's metadata table (.tsv, .tsv.gz or .tsv.zst): strain/accession, date, Pango lineage,
# Nextstrain clade. Run `./run.sh meta-header` first if you are not sure of its columns.
# METADATA_TSV=/space/s1/marniella/stochastic-mutation-mapping/usher_tree/public-2026-03-16.metadata.tsv

# One Pango lineage per line: the Omicron lineages of our samples (34 of them). Kept outside the
# repository with the rest of the sample-derived files.
# OUR_LINEAGES=/path/to/omicron_lineages.txt

# INDEX_MAX_PER_GROUP=200000        # candidates kept per group
# SCHEMES="all one none"            # Omicron representation levels; subsets use BENCH_NS and BENCH_SEEDS
# INDEX_MAX_PER_GROUP=50000         # candidates kept per group (uniform random sample of the group)
# INDEX_SEED=1                      # seed of that sample

# --- R3.2 distances ------------------------------------------------------
# One run id per line: the Omicron samples. Kept outside the repository.
# R32_SAMPLES=/path/to/omicron_samples.txt
# Holds <run>_files/<run>.fasta, the full-depth ground truth (the preprint's results folder).
# R32_GT_DIR=/path/to/phylogenetic-base-calling/sra_raw_read_results_bed_dupest
# R32_CUTOFF=2023-08-14             # the reference database's date
# R32_PER_LINEAGE=200               # candidates kept per lineage
# The calls to score at those sites: the concatenated "_precise" files from the re-run script
# (OUT/<dataset>/all_calls_pr_scaling<condition>_precise.txt). Space separated for more than one.
# R32_CALLS="/path/to/reruns/real_current/all_calls_pr_scalingMLE_precise.txt"
# R32_SUBSAMPLE=sub5                # which depth to score
# R32_THRESHOLD_DELTA=1e-5          # PP threshold as 1 - delta
# R32_MIN_COVERED=0.9               # candidates below this fraction of unambiguous bases are not searched
# R32_DATE_FIELD=date_submitted     # the cutoff applies to the deposit date; needs metadata that records it

# --- databases -----------------------------------------------------------
# TREE_BUILDERS="fasttree raxml"    # tree builders tronko-build can use
# TREE_RAXML_MAX_N=1000             # above this many unique sequences, raxml-ng is skipped
# TREE_FORCE_RAXML=0                # 1: build with raxml-ng whatever the size
# RAXML_ARGS="--model GTR+G --search1 --tree pars{1}"
# DB_THREADS=8
# TRONKO_BUILD=/path/to/tronko-build
