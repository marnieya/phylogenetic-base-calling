# Copy to config.sh (not tracked by git) and fill in. Sourced by run.sh.

# Everything new is written here.
OUT=/path/to/phylobc-preprint-2026-revisions/reruns

# The preprint's results folder (only read)
ORIG_ROOT=/path/to/phylogenetic-base-calling
REAL_ORIG=$ORIG_ROOT/sra_raw_read_results_bed_dupest     # <SRR>_files/<SRR>.fasta = ground truth
SIM_ORIG=$ORIG_ROOT/gisaid_sim_read_results              # <EPI>_files/<EPI>.fasta = ground truth
REF_FASTA=$ORIG_ROOT/SARS_CoV_2_Wuhan_ref_genome.fasta
REF_MSA=$ORIG_ROOT/Wuhan_Hu_reference_MSA.fasta
PRIMER_DIR=$ORIG_ROOT                                    # folder of the primer BED files named in the sheets

# Broad viral-pipelines WDL workflows (assemble_refbased.wdl, fastq_to_ubam.wdl)
WDL_DIR=/path/to/viral-pipelines/pipes/WDL/workflows

# Sample lists
REAL_SUB_SHEET=/path/to/subsample_ubam_paths_20260318.csv          # Run,ubam_path,primer_scheme (absolute paths)
RESUB_SHEET=/path/to/resubsample_runs.csv                          # Run,primer_scheme: subsampling redone
# REAL_FASTQ_DIR=$REAL_ORIG                                        # full-depth FASTQs, if not in REAL_ORIG
SIM_GENOMES=/path/to/GISAID_Genomes_230814-230919_inputs.csv        # the 70 genomes: EPI_ISL_...,strain
ONT_SHEET=/path/to/ont_samples.csv                                 # see ont_samples.example.csv

# GENOMICON-Seq: a clone of github.com/Rounge-lab/GENOMICON-Seq checked out at v1.2.4 (Snakefile_ampliseq,
# config_ampliseq.yml); the image is pulled with: docker pull --platform linux/amd64 mimsto86/genomicon-seq:v1.2.4
GS_REPO=/path/to/GENOMICON-Seq
# GS_DEPTH_SCALE=2.1      # calibrated on the 10x MiSeq trial (pileup mean / label)
# GS_READS_PER_UNIT=1     # NUM_READS counts reads (checked in the first sim-gs-trial)
# GS_NCORE=4

# Tools (names on PATH or full paths)
PYTHON=python3            # 3.10 or later, with numpy
# MINIWDL=miniwdl
# ART=art_illumina
# FASTERQ_DUMP=fasterq-dump
# ARTIC=artic             # ARTIC field bioinformatics >= 1.12 (Clair3); models: artic_get_models
# ARTIC_THREADS=4
# ARTIC_MODEL_DIR=

# Load on the server
JOBS=5                    # units at a time
# MAFFT_THREADS=4
# MINIWDL_TASK_CONCURRENCY=10
# KEEP_RUN_DIRS=1         # 0: delete miniwdl run folders after their outputs are collected
