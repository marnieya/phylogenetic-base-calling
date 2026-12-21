#!/usr/bin/env bash
# Re-runs for the revision of the 2026 preprint. See README.md in this folder.
#
#   ./run.sh <stage> [arguments]
#
# Stages, in order (each one can be rerun; finished units are skipped):
#   preflight                 check tools, paths and inputs; build error_estimate
#   real-mincov               real subsamples assembled at min_coverage 1 and 2 (SA only) + indexing MSAs
#   real-resub-full           full-depth assembly of the runs in RESUB_SHEET re-run (read-count statistics; GT check)
#   real-resubsample          redo the subsampling of the runs in RESUB_SHEET (03-18 procedure) + uBAMs
#   real-resub-assemble       their assemblies at min_coverage 1, 2 (SA only) and 3 (+ pileup, for tronko and calls)
#   real-current              one folder of links to each real run's current files and priors (all labels + full)
#   custom-sim-link           sim_custom/: links to the preprint custom-simulation units (1680); units.tsv says what is missing
#   custom-sim-simulate       custom-simulation reads at CUSTOM_SIM_NEW_DEPTHS (10 20), the preprint's simulator and
#                             per-site error-rate files; then custom-sim-link again, custom-sim-assemble
#   custom-sim-assemble       the custom-simulation units without an assembly, from their reads (bwa, min_coverage=0)
#   sim-art-simulate          ART MiSeq reads from the 70 GISAID genomes at SIM_DEPTHS (the real paper labels)
#   sim-art-assemble          uBAM + assembly (bwa, min_coverage=0) + pileup + indexing MSA
#   sim-gs-trial [EPI] [D]    one GENOMICON-Seq simulation + assembly, outside the stage state; prints read counts and depth
#   sim-gs-simulate           GENOMICON-Seq amplicon reads (ARTIC v5.3.2 PCR, InSilicoSeq MiSeq) at SIM_DEPTHS
#   sim-gs-assemble           uBAM + assembly (bwa, min_coverage=0, primer trimming) + pileup + indexing MSA
#   sim-mincov [DATASET..]    the simulations (sim_custom sim_art sim_gs) at SIM_MINCOVS (1 2 3), SA only
#   mincov-check              called sites per unit across min_coverage 0-3 (real and simulated): never increase
#   ont-download              ONT runs of ONT_SHEET, merged per specimen
#   paired-illumina-download  the Illumina runs of paired specimens, merged per mate (mates checked in step)
#   ont-full                  ONT full depth: ARTIC pipeline (Clair3), min depth 20 (ground truth) + pileup + MSA
#   ont-subsample             ONT subsamples at ONT_SUB_DEPTHS: ARTIC pipeline, min depth 3 + pileup + MSA
#   ont-mincov                the ONT subsamples at ARTIC minimum depths ONT_MINCOVS (1 2), SA only
#   trim-check                re-run a sample of empty sim-mincov assemblies: A/C/G/T before/after viral-ngs's trimming
#   trim-span-test            re-run the units where a stricter min_coverage gave more called sites: where the called
#                             sites lie before trimming, and what viral-ngs's trimming step did (Q5)
#   aligner-test              bwa vs minimap2 on simulated reads, mates as given and read 2 reverse-complemented:
#                             mapped, proper pairs, same-strand pairs; and assemble_refbased with each (R1.21)
#   paired-illumina-full      Illumina full depth of paired specimens (assemble_refbased, min_coverage 20) + pileup
#   paired-illumina-subsample their subsamples (03-18 read counts), min_coverage 3 + pileup + MSA
#   paired-gt-check           per specimen, both full-depth consensuses: pass if <= 16 internal Ns and >= 95% called
#   paired-xgt                MSAs against the other platform's full-depth consensus (independent ground truth)
#   tronko-batch [NAME [DS..]] one FASTA of new assemblies to place with tronko (DS: real_resub sim_art sim_gs real_ont real_illumina_paired)
#   tronko-import DIR         sort print-PP outputs copied back from Bridges-2 into the unit folders
#   call [DATASET..]          format priors, error_estimate (positions with a prior only), phylobc call
#   concat                    one call file per dataset and prior-scaling condition
#   manifest                  per dataset, depth and setting: assemblies expected, with called bases, empty, placed
#   status                    finished / failed units per stage
#
# The original results are only read. Everything is written under $OUT.

set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)

die() { echo "error: $*" >&2; exit 1; }
log() { echo "[$(date '+%F %T')] $*" >&2; }

CONFIG=${CONFIG:-$HERE/config.sh}
[ -f "$CONFIG" ] || die "no config: copy $HERE/config.example.sh to $CONFIG and edit it (or set CONFIG=/path/to/config.sh)"
# shellcheck source=/dev/null
. "$CONFIG"

# ---------------------------------------------------------------------------
# Settings (defaults; override in the config)

: "${JOBS:=5}"                          # units run in parallel
: "${LIMIT:=0}"                         # >0: start at most this many units (trial run)
: "${MAFFT_THREADS:=4}"
: "${MINIWDL_TASK_CONCURRENCY:=10}"
: "${KEEP_RUN_DIRS:=1}"                 # 0: delete a unit's miniwdl run folders once its outputs are collected
: "${PYTHON:=python3}"
: "${MINIWDL:=miniwdl}"
: "${ART:=art_illumina}"
: "${FASTERQ_DUMP:=fasterq-dump}"
: "${MAFFT:=mafft}"
: "${SEQTK:=seqtk}"
: "${SAMTOOLS:=samtools}"
: "${BWA:=bwa}"                          # aligner-test only (direct alignments outside viral-ngs)
: "${MINIMAP2:=minimap2}"                # aligner-test only

# Depths used by the preprint figures
: "${REAL_SUB_DEPTHS:=0.8 1 3 5 10 20}"
: "${SIM_DEPTHS:=0.8 1 3 5 10 20}"
: "${CUSTOM_SIM_DEPTHS:=0.2 0.5 0.8 1 2 3 4 5}"            # the preprint's custom simulation
: "${CUSTOM_SIM_NEW_DEPTHS:=10 20}"      # custom simulation, depths added in the revision (custom-sim-simulate)
: "${CUSTOM_PLACE_DEPTHS:=0.8 1 3 5 10 20}"   # custom-simulation depths that get tronko priors (the real paper labels)
: "${CUSTOM_SIM_SCRIPT:=/space/s1/marniella/lenore-scripts/simulate_paired_end_reads_fastq_error.pl}"
: "${CUSTOM_SIM_READ_LEN:=215}"          # as the preprint (scripts/legacy/step1_gisaid_to_fastq.sh): read length 215,
: "${CUSTOM_SIM_INSERT:=50}"             # insert argument 50, read pairs = depth x genome length / 430
: "${PERL:=perl}"
: "${CUSTOM_SIM_ERRORS:=beta0.001 beta0.004 beta0.007}"         # new simulations (ART, GENOMICON-Seq) at the real paper labels
: "${ONT_SUB_DEPTHS:=${REAL_SUB_DEPTHS}}"   # ONT and paired-Illumina subsamples: the real paper labels

# Every real subsample label (the coverage figures use all of them; the base calls use REAL_SUB_DEPTHS)
: "${REAL_ALL_DEPTHS:=0.2 0.5 0.8 1 2 3 4 5 10 15 20}"

# Real data: extra min_coverage settings for the SA curve (3 already exists)
: "${MINCOVS:=1 2}"
: "${REAL_SUB_ASSEMBLY_ARGS:=skip_mark_dupes=true}"
# Runs whose subsampling is redone (RESUB_SHEET: Run,primer_scheme), at min_coverage 1, 2 and 3
: "${RESUB_MINCOVS:=1 2 3}"
: "${REAL_FULL_MINCOV:=20}"              # full-depth real assemblies, as in the preprint
: "${REAL_FASTQ_DIR:=${REAL_ORIG:-}}"     # full-depth FASTQs: <SRR>_files/fastq/<SRR>_{1,2}.fastq

# ART: one MiSeq v3 profile; read layout of the custom simulation (215 bp pairs, 50 bp between mates)
: "${ART_PROFILE:=MSv3}"
: "${ART_READ_LEN:=215}"
: "${ART_FRAG_MEAN:=480}"
: "${ART_FRAG_SD:=1}"
# ART's default (-nf 1) masks every read-length window holding an N: no reads there, fewer reads than -c asks
# for, and low depth around each N run of the 45 genomes that have them. 0 = no masking: reads cover the whole
# genome and carry N where the genome has N (those positions are N in the ground truth too).
: "${ART_MASK_N:=0}"
: "${SIM_ASSEMBLY_ARGS:=aligner=bwa min_coverage=0}"   # as for the custom simulation

# GENOMICON-Seq (amplicon mode, Docker image; Snakefile and config template from a clone of the repo)
: "${DOCKER:=docker}"
: "${GS_IMAGE:=mimsto86/genomicon-seq:v1.2.4}"
: "${GS_REPO:=}"                        # clone of github.com/Rounge-lab/GENOMICON-Seq, checked out at v1.2.4
: "${GS_PRIMER_BED:=ARTIC_v5.3.2_nCoV-2019.primer.bed}"   # in PRIMER_DIR; column 5 = pool, 7 = sequence
: "${GS_ERROR_MODEL:=miseq}"            # InSilicoSeq model (this version has HiSeq, NovaSeq, MiSeq): MiSeq = 300 bp reads,
                                        # which cover the ~400 bp amplicons end to end. GENOMICON-Seq sequences whole
                                        # amplicons (no tagmentation), so NovaSeq's 150 bp left the middle ~90 bp of every
                                        # amplicon without reads (trials 2026-12-11).
: "${GS_READ_LEN:=300}"                 # read length of that model, for the read count
: "${GS_DEPTH_SCALE:=2.1}"              # multiplies NUM_READS: the 10x MiSeq trial gave pileup mean 4.8 (mates overlap on
                                        # ~400 bp amplicons; primer trimming), so x2.1 puts the pileup mean near the label
: "${GS_READS_PER_UNIT:=1}"             # reads per unit of NUM_READS: 1, it counts reads (trial 2026-12-11: 2 x 50 -> 50 pairs)
: "${GS_NCORE:=4}"                     # cores each pipeline step uses (config NCORE)
# Snakemake jobs inside a unit: 1. The pipeline's merging_fastas_and_cleanup step writes temp_fasta.fasta(.gz) in the
# shared working folder, so the two PCR reactions' steps clash when they run at once (seen with -j 4: "already
# exists; not overwritten", "file size changed while zipping", missing output). The README also uses -j 1.
: "${GS_SNAKEMAKE_JOBS:=1}"
: "${GS_MUT_RULE:=defining_seq_and_mut}"   # the pipeline's mutation rule; its tables are copied after it runs
# The pipeline needs at least one mutated genome copy: with MUTATION_RATE 0 the mutation step writes empty
# tables and fragmentation stops ("Expecting a single value"). The rate is per base per genome copy (trial at 1e-5:
# 286 mutations, 262 of 1000 copies mutated, each mutation in one copy). 1e-6: ~30 single-copy mutations (each at
# 0.1% of templates), ~3% of copies mutated, P(none) ~e^-30. The mutation tables are kept with the reads.
: "${GS_MUTATION_RATE:=1e-6}"
: "${GS_DOCKER_USER:=1}"                # 1: run the container as the current user (files in OUT stay yours)
: "${GS_CONFIG:=}"                      # extra config overrides, "KEY=value;KEY=value" (e.g. FRAGMENT_LENGTH=250:550)
: "${SIM_MINCOVS:=1 2 3}"                 # sim-mincov; the placed simulation assemblies are min_coverage 0
: "${GS_ASSEMBLY_ARGS:=aligner=bwa min_coverage=0 skip_mark_dupes=true}"   # + trim_coords_bed = the primer BED

# ONT (ARTIC field bioinformatics, v1.12: Clair3; medaka was removed in 1.5.1). The sample sheet gives each
# specimen's runs, primer scheme, Clair3 model and read-length window (ont_samples.example.csv).
: "${ARTIC:=artic}"
: "${ARTIC_THREADS:=4}"
: "${ARTIC_MODEL_DIR:=}"                # --model-dir, if the Clair3 models are not in the artic environment
: "${ARTIC_EXTRA_ARGS:=}"
: "${ONT_FULL_MINDEPTH:=20}"            # coverage mask of the full-depth (ground-truth) consensus, as min_coverage 20
: "${ONT_SUB_MINDEPTH:=3}"              # subsamples, as min_coverage 3 for the real Illumina subsamples
: "${ALIGNER_TEST_N:=5}"                 # aligner-test: genomes (seeded draw from SIM_GENOMES)
: "${ALIGNER_TEST_DEPTHS:=1 5}"          # aligner-test: depths of the direct alignments (all three simulators have them)
: "${ALIGNER_TEST_PIPE_DEPTH:=5}"        # aligner-test: depth of the assemble_refbased runs (custom simulation)
: "${TRIM_CHECK_N:=5}"                    # trim-check: assemblies re-run per dataset/group and setting
: "${ONT_MINCOVS:=1 2}"                  # ont-mincov: other ARTIC minimum depths for the SA curve (SA only). Not 0:
                                         # ARTIC masks sites below the minimum depth, so 0 masks nothing (sites without
                                         # reads would keep the reference base); 1 = every site with a read
: "${GT_MAX_INTERNAL_N:=16}"            # paired-gt-check: most Ns allowed between the first and last called base of a
                                        # full-depth consensus (the preprint's Illumina ground truths had at most 16)
: "${GT_MIN_CALLED:=0.95}"              # ... and least share of the genome called (preprint ground truths: median 0.994)
: "${SUBSAMPLE_SEED:=1000}"             # seqtk sample seed, as in the preprint

export OMP_NUM_THREADS=1
export MINIWDL__SCHEDULER__TASK_CONCURRENCY=$MINIWDL_TASK_CONCURRENCY

STATE=${OUT:-}/state
LOGS=${OUT:-}/logs
ERROR_ESTIMATE=${ERROR_ESTIMATE:-$REPO/src/error_estimate/error_estimate}
CONDITIONS="MLE 0.001 0.0"

require() {
    local v
    for v in "$@"; do
        eval "[ -n \"\${$v:-}\" ]" || die "set $v in $CONFIG"
    done
}

phylobc() { PYTHONPATH="$REPO/src${PYTHONPATH:+:$PYTHONPATH}" "$PYTHON" -m phylobc "$@"; }

in_list() { case " $2 " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }

# ---------------------------------------------------------------------------
# Running units in parallel, with per-unit logs and done/failed markers

throttle() {
    while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do
        if [ "${BASH_VERSINFO[0]}" -gt 4 ] || { [ "${BASH_VERSINFO[0]}" -eq 4 ] && [ "${BASH_VERSINFO[1]}" -ge 3 ]; }; then
            wait -n || true
        else
            sleep 1
        fi
    done
}

_run_one() {
    set +e
    local stage=$1 fn=$2 unit=$3
    local log="$LOGS/$stage/$unit.log"
    ( set -euo pipefail; "$fn" "$unit" ) >"$log" 2>&1 </dev/null
    local rc=$?
    if [ $rc -eq 0 ]; then
        touch "$STATE/$stage/$unit.done"
    else
        echo "$rc" >"$STATE/$stage/$unit.failed"
        log "FAILED $stage $unit (exit $rc): $log"
    fi
}

# run_units STAGE FUNCTION < unit list
# lock_stage STAGE: only one run of a stage at a time. Two runs would start the same unfinished units and
# rename each other's miniwdl folders. A lock left by a run that was killed (its process is gone) is taken over.
lock_stage() {
    local lock="$STATE/$1.lock" pid
    if ! mkdir "$lock" 2>/dev/null; then
        pid=$(cat "$lock/pid" 2>/dev/null || true)
        if [ -n "$pid" ] && kill -0 "$pid" 2>/dev/null; then
            die "$1 is already running (process $pid, started $(date -r "$lock/pid" '+%F %T' 2>/dev/null || echo '?')); see '$0 status'"
        fi
        log "taking over the lock of an earlier $1 run that is no longer running (process ${pid:-?})"
        rm -rf "$lock"
        mkdir "$lock" || die "could not lock $1"
    fi
    echo $$ >"$lock/pid"
    LOCK_DIR=$lock
    trap 'rm -rf "$LOCK_DIR"' EXIT
}

run_units() {
    local stage=$1 fn=$2 unit n_started=0 n_skipped=0 n_failed=0 started=""
    mkdir -p "$STATE/$stage" "$LOGS/$stage"
    lock_stage "$stage"
    while IFS= read -r unit; do
        [ -n "$unit" ] || continue
        if [ -e "$STATE/$stage/$unit.done" ]; then
            n_skipped=$((n_skipped + 1)); continue
        fi
        if [ "$LIMIT" -gt 0 ] && [ "$n_started" -ge "$LIMIT" ]; then
            continue
        fi
        rm -f "$STATE/$stage/$unit.failed"
        throttle
        _run_one "$stage" "$fn" "$unit" &
        started="$started $unit"
        n_started=$((n_started + 1))
    done
    wait
    for unit in $started; do
        if [ -e "$STATE/$stage/$unit.failed" ]; then n_failed=$((n_failed + 1)); fi
    done
    log "$stage: started $n_started, failed $n_failed, already done $n_skipped"
    [ "$n_failed" -eq 0 ]
}

# ---------------------------------------------------------------------------
# Shared steps

# the single file matching DIR/GLOB
one_file() {
    local dir=$1 glob=$2 f n=0 found=""
    for f in "$dir"/$glob; do
        [ -e "$f" ] || continue
        found=$f; n=$((n + 1))
    done
    [ "$n" -eq 1 ] || die "expected one $glob in $dir, found $n"
    echo "$found"
}

# copy SRC to DEST through a temporary file
copy_to() { cp -L "$1" "$2.tmp.$$" && mv "$2.tmp.$$" "$2"; }

# run_miniwdl RUN_DIR WDL [inputs...]; a leftover folder from a failed run is moved aside, not deleted
run_miniwdl() {
    local rundir=$1 wdl=$2; shift 2
    if [ -e "$rundir" ]; then
        mv "$rundir" "$rundir.failed.$(date +%Y%m%d_%H%M%S)"
    fi
    mkdir -p "$(dirname "$rundir")"
    "$MINIWDL" run "$wdl" "$@" --dir "$rundir/."
}

cleanup_rundirs() {
    [ "$KEEP_RUN_DIRS" = 0 ] || return 0
    local d
    for d in "$@"; do rm -rf "$d"; done
}

# collect_assembly RUN_DIR DEST PREFIX [pileup]
# copies the assembly, coverage table and outputs.json; with "pileup" also the BAM and its pileup
collect_assembly() {
    local rundir=$1 dest=$2 prefix=$3 with_pileup=${4:-}
    local fasta cov bam
    mkdir -p "$dest"
    fasta=$(one_file "$rundir/out/assembly_fasta" "*.fasta")
    copy_to "$fasta" "$dest/$prefix.fasta"
    cov=$(one_file "$rundir/out/align_to_ref_merged_coverage_tsv" "*.txt")
    copy_to "$cov" "$dest/$prefix.coverage_plot.txt"
    copy_to "$rundir/outputs.json" "$dest/${prefix}_assembly_outputs.json"
    if [ "$with_pileup" = pileup ]; then
        bam=$(one_file "$rundir/out/align_to_ref_merged_aligned_trimmed_only_bam" "*.bam")
        copy_to "$bam" "$dest/$prefix.bam"
        "$SAMTOOLS" mpileup -f "$REF_FASTA" "$dest/$prefix.bam" >"$dest/${prefix}_piledup.txt.tmp.$$"
        mv "$dest/${prefix}_piledup.txt.tmp.$$" "$dest/${prefix}_piledup.txt"
    fi
}

# build_msa OUT GROUND_TRUTH [SUBSAMPLE_ASSEMBLY]
# ground truth + reference (+ subsample assembly), aligned as in the preprint
build_msa() {
    local out=$1 gt=$2 sub=${3:-} expected=2 n
    local tmp="$out.tmp.$$"
    {
        "$SEQTK" seq "$gt"
        "$SEQTK" seq "$REF_MSA"
        if [ -n "$sub" ]; then "$SEQTK" seq "$sub"; fi
    } >"$tmp.in"
    if [ -n "$sub" ]; then expected=3; fi
    "$MAFFT" --thread "$MAFFT_THREADS" --maxiterate 1001 --preservecase --globalpair "$tmp.in" | "$SEQTK" seq >"$tmp"
    n=$(grep -c '^>' "$tmp" || true)
    [ "$n" -eq "$expected" ] || die "$out: expected $expected records after alignment, found $n"
    mv "$tmp" "$out"
    rm -f "$tmp.in"
}

# number of A/C/G/T in a FASTA's sequences
n_called_bases() { "$SEQTK" seq "$1" | awk 'NR % 2 == 0' | tr -cd 'ACGTacgt' | wc -c | tr -d ' '; }

fastq_to_ubam() {   # fastq_to_ubam RUN_DIR NAME PLATFORM FASTQ_1 [FASTQ_2]
    local rundir=$1 name=$2 platform=$3 fq1=$4 fq2=${5:-}
    local args="FastqToUBAM.fastq_1=$fq1"
    if [ -n "$fq2" ]; then args="$args FastqToUBAM.fastq_2=$fq2"; fi
    # shellcheck disable=SC2086
    run_miniwdl "$rundir" "$WDL_DIR/fastq_to_ubam.wdl" $args \
        FastqToUBAM.library_name="$name" FastqToUBAM.sample_name="$name" \
        FastqToUBAM.platform_name="$platform" \
        FastqToUBAM.additional_picard_options="QUALITY_FORMAT=Standard"
    one_file "$rundir/out/unmapped_bam" "*.bam" >/dev/null
}

# ---------------------------------------------------------------------------
# 1) Real subsamples at other min_coverage settings (SA curve)

# subsample prefixes (<SRR>_sub<d>) at the preprint depths, from the subsample uBAM sheet
real_sub_prefixes() {
    awk -F, 'NR > 1 { n = split($2, p, "/"); sub(/\.bam$/, "", p[n]); print p[n] }' "$REAL_SUB_SHEET" |
        while IFS= read -r prefix; do
            if in_list "${prefix##*_sub}" "$REAL_SUB_DEPTHS"; then echo "$prefix"; fi
        done
}

real_sheet_field() {   # real_sheet_field PREFIX COLUMN (2 = uBAM, 3 = primer BED)
    awk -F, -v p="$1" -v c="$2" 'NR > 1 { n = split($2, a, "/"); if (a[n] == p ".bam") { print $c; exit } }' "$REAL_SUB_SHEET"
}

real_mincov_units() {
    local prefix mc resub
    resub=$(resub_runs | tr '\n' ' ')
    real_sub_prefixes | while IFS= read -r prefix; do
        if in_list "${prefix%%_sub*}" "$resub"; then continue; fi
        for mc in $MINCOVS; do echo "$prefix.mincov$mc"; done
    done
}

# assemble_real_sub PREFIX MIN_COVERAGE UBAM PRIMER_BED RUN_DIR DEST [pileup] [GROUND_TRUTH]
# a real subsample assembled as in the preprint, with its indexing MSA against the ground truth (default: the
# preprint's, REAL_ORIG/<SRR>_files/<SRR>.fasta)
assemble_real_sub() {
    local prefix=$1 mc=$2 ubam=$3 bed=$4 rundir=$5 dest=$6 with_pileup=${7:-} gt=${8:-}
    local srr=${prefix%%_sub*}
    [ -f "$ubam" ] || die "uBAM not found: $ubam"
    [ -f "$PRIMER_DIR/$bed" ] || die "primer BED not found: $PRIMER_DIR/$bed"
    # shellcheck disable=SC2086
    run_miniwdl "$rundir" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" \
        min_coverage="$mc" $REAL_SUB_ASSEMBLY_ARGS trim_coords_bed="$PRIMER_DIR/$bed"
    collect_assembly "$rundir" "$dest" "$prefix" "$with_pileup"
    build_msa "$dest/${prefix}_gt_ref_msa.fasta" "${gt:-$REAL_ORIG/${srr}_files/$srr.fasta}" "$dest/$prefix.fasta"
    echo "called bases: $(n_called_bases "$dest/$prefix.fasta")"
    cleanup_rundirs "$rundir"
}

real_mincov_unit() {
    local unit=$1
    local prefix=${unit%.mincov*} mc=${unit##*.mincov}
    local srr=${prefix%%_sub*}
    assemble_real_sub "$prefix" "$mc" "$(real_sheet_field "$prefix" 2)" "$(real_sheet_field "$prefix" 3)" \
        "$OUT/real_mincov/runs/${prefix}_mincov$mc" "$OUT/real_mincov/mincov$mc/${srr}_files"
}

# ---------------------------------------------------------------------------
# 1b) Runs whose subsampling is redone: read counts from the full-depth assembly's
#     pipeline outputs (get_subsample_n_reads.py), as for the 03-18 subsample uBAMs

resub_runs() { if [ -n "${RESUB_SHEET:-}" ]; then awk -F, 'NR > 1 && $1 != "" { print $1 }' "$RESUB_SHEET" | tr -d '\r'; fi; }

resub_bed() { awk -F, -v r="$1" 'NR > 1 && $1 == r { print $2; exit }' "$RESUB_SHEET" | tr -d '\r'; }

seq_of() { awk '!/^>/ { gsub(/[ \r]/, ""); printf "%s", toupper($0) }' "$1"; }

# The preprint's assembly_outputs.json of a run in RESUB_SHEET may lack the workflow's alignment statistics
# (SRR27944758's holds the refine_assembly_with_aligned_reads task's outputs). Re-run its full-depth assembly
# with the preprint's settings: its outputs.json gives the read counts; its FASTA is compared with the
# preprint's ground truth, which stays the ground truth.
resub_full_unit() {
    local srr=$1 dir runs r1 r2 bed gt ubam
    dir="$OUT/real_resub/${srr}_files/full"
    runs="$OUT/real_resub/runs"
    r1="$REAL_FASTQ_DIR/${srr}_files/fastq/${srr}_1.fastq"
    r2="$REAL_FASTQ_DIR/${srr}_files/fastq/${srr}_2.fastq"
    gt="$REAL_ORIG/${srr}_files/$srr.fasta"
    bed=$(resub_bed "$srr")
    for f in "$r1" "$r2" "$gt" "$PRIMER_DIR/$bed"; do [ -f "$f" ] || die "not found: $f"; done
    fastq_to_ubam "$runs/${srr}_full_ubam" "$srr" ILLUMINA "$r1" "$r2"
    ubam=$(one_file "$runs/${srr}_full_ubam/out/unmapped_bam" "*.bam")
    # shellcheck disable=SC2086
    run_miniwdl "$runs/${srr}_full_assembly" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" \
        min_coverage="$REAL_FULL_MINCOV" $REAL_SUB_ASSEMBLY_ARGS trim_coords_bed="$PRIMER_DIR/$bed"
    collect_assembly "$runs/${srr}_full_assembly" "$dir" "$srr"
    "$PYTHON" "$REPO/paper/get_subsample_n_reads.py" 1 "$dir/${srr}_assembly_outputs.json" >/dev/null \
        || die "the re-run's outputs.json does not give a read count"
    local a b
    a=$(seq_of "$dir/$srr.fasta"); b=$(seq_of "$gt")
    if [ "$a" = "$b" ]; then
        echo "identical to the preprint ground truth (${#a} bp)" | tee "$dir/comparison_with_preprint_gt.txt"
    else
        "$PYTHON" - "$a" "$b" <<'PY' | tee "$dir/comparison_with_preprint_gt.txt"
import sys
a, b = sys.argv[1], sys.argv[2]
msg = f"DIFFERS from the preprint ground truth: re-run {len(a)} bp, preprint {len(b)} bp"
if len(a) == len(b):
    d = [i + 1 for i, (x, y) in enumerate(zip(a, b)) if x != y]
    msg += f"; {len(d)} positions differ (first: {d[:10]})"
print(msg)
PY
    fi
    cleanup_rundirs "$runs/${srr}_full_ubam" "$runs/${srr}_full_assembly"
}

resub_subsample_units() {
    local run d
    resub_runs | while IFS= read -r run; do
        [ -e "$STATE/real-resub-full/$run.done" ] || continue
        for d in $REAL_SUB_DEPTHS; do echo "${run}_sub$d"; done
    done
}

resub_subsample_unit() {
    local prefix=$1
    local srr=${prefix%_sub*} d=${prefix##*_sub}
    local dir json r1 r2 n_pairs ubam
    dir="$OUT/real_resub/${srr}_files"
    json="$OUT/real_resub/${srr}_files/full/${srr}_assembly_outputs.json"
    r1="$REAL_FASTQ_DIR/${srr}_files/fastq/${srr}_1.fastq"
    r2="$REAL_FASTQ_DIR/${srr}_files/fastq/${srr}_2.fastq"
    for f in "$json" "$r1" "$r2"; do [ -f "$f" ] || die "not found: $f"; done
    mkdir -p "$dir/fastq"
    n_pairs=$("$PYTHON" "$REPO/paper/get_subsample_n_reads.py" "$d" "$json")
    "$SEQTK" sample -s"$SUBSAMPLE_SEED" "$r1" "$n_pairs" >"$dir/fastq/${prefix}_1.fq.tmp.$$"
    "$SEQTK" sample -s"$SUBSAMPLE_SEED" "$r2" "$n_pairs" >"$dir/fastq/${prefix}_2.fq.tmp.$$"
    mv "$dir/fastq/${prefix}_1.fq.tmp.$$" "$dir/fastq/${prefix}_1.fq"
    mv "$dir/fastq/${prefix}_2.fq.tmp.$$" "$dir/fastq/${prefix}_2.fq"
    fastq_to_ubam "$OUT/real_resub/runs/${prefix}_ubam" "$prefix" ILLUMINA \
        "$dir/fastq/${prefix}_1.fq" "$dir/fastq/${prefix}_2.fq"
    ubam=$(one_file "$OUT/real_resub/runs/${prefix}_ubam/out/unmapped_bam" "*.bam")
    copy_to "$ubam" "$dir/$prefix.unmapped.bam"
    printf 'prefix\tdepth\tread_pairs\tseed\tsource\n%s\t%s\t%s\t%s\t%s\n' \
        "$prefix" "$d" "$n_pairs" "$SUBSAMPLE_SEED" "$json" >"$dir/fastq/${prefix}.subsample_params.tsv"
    echo "read pairs: $n_pairs"
    cleanup_rundirs "$OUT/real_resub/runs/${prefix}_ubam"
}

resub_assemble_units() {
    local prefix mc
    resub_subsample_units | while IFS= read -r prefix; do
        [ -e "$STATE/real-resubsample/$prefix.done" ] || continue
        for mc in $RESUB_MINCOVS; do echo "$prefix.mincov$mc"; done
    done
}

# min_coverage 3 replaces the preprint subsample (pileup, priors, calls); 1 and 2 join real_mincov (SA only)
resub_assemble_unit() {
    local unit=$1
    local prefix=${unit%.mincov*} mc=${unit##*.mincov}
    local srr=${prefix%%_sub*} dir
    dir="$OUT/real_resub/${srr}_files"
    if [ "$mc" = 3 ]; then
        assemble_real_sub "$prefix" "$mc" "$dir/$prefix.unmapped.bam" "$(resub_bed "$srr")" \
            "$OUT/real_resub/runs/${prefix}_mincov$mc" "$dir" pileup
    else
        assemble_real_sub "$prefix" "$mc" "$dir/$prefix.unmapped.bam" "$(resub_bed "$srr")" \
            "$OUT/real_resub/runs/${prefix}_mincov$mc" "$OUT/real_mincov/mincov$mc/${srr}_files"
    fi
}

# ---------------------------------------------------------------------------
# 2-3) ART simulation and its assemblies

sim_genomes() { awk -F, '$1 ~ /^EPI_ISL_/ { print $1 }' "$SIM_GENOMES"; }

sim_prefix() { echo "${1}_err_art${ART_PROFILE}.simulated_${2}x_cov"; }   # sim_prefix EPI DEPTH

sim_units() {
    local epi d
    sim_genomes | while IFS= read -r epi; do
        for d in $SIM_DEPTHS; do sim_prefix "$epi" "$d"; done
    done
}

sim_parse() {   # sets epi, depth, dir for a sim prefix
    epi=${1%%_err_*}
    depth=${1##*.simulated_}; depth=${depth%x_cov}
    dir="$OUT/sim_art/${epi}_files"
}

sim_simulate_unit() {
    local prefix=$1 epi depth dir genome len n_pairs seed tmpd r1 r2 f n
    sim_parse "$prefix"
    genome="$SIM_ORIG/${epi}_files/$epi.fasta"
    [ -f "$genome" ] || die "genome not found: $genome"
    mkdir -p "$dir/fastq"
    len=$("$SEQTK" seq "$genome" | awk 'NR == 2 { print length($0); exit }')
    # read pairs as in the custom simulation: depth x length / (2 x read length), truncated
    n_pairs=$(awk -v d="$depth" -v L="$len" -v rl="$ART_READ_LEN" 'BEGIN { printf "%d", d * L / (2 * rl) }')
    [ "$n_pairs" -gt 0 ] || die "0 read pairs for depth $depth, genome length $len"
    seed=$(printf '%s' "$prefix" | cksum | awk '{ print $1 % 2147483647 }')
    tmpd=$(mktemp -d "$dir/fastq/.art.XXXXXX")
    "$ART" -ss "$ART_PROFILE" -i "$genome" -p -l "$ART_READ_LEN" -m "$ART_FRAG_MEAN" -s "$ART_FRAG_SD" \
        -c "$n_pairs" -nf "$ART_MASK_N" -rs "$seed" -na -o "$tmpd/${prefix}_read"
    r1="$tmpd/${prefix}_read1.fq"; r2="$tmpd/${prefix}_read2.fq"
    [ -s "$r1" ] && [ -s "$r2" ] || die "ART did not write $r1 and $r2"
    for f in "$r1" "$r2"; do
        n=$(( $(wc -l <"$f") / 4 ))
        [ "$n" -eq "$n_pairs" ] || die "$f: expected $n_pairs reads, ART wrote $n"
    done
    mv "$r1" "$dir/fastq/${prefix}_read1.fq"
    mv "$r2" "$dir/fastq/${prefix}_read2.fq"
    rm -rf "$tmpd"
    printf 'prefix\tgenome_length\tdepth\tread_pairs\tread_length\tfragment_mean\tfragment_sd\tprofile\tmask_N\tseed\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$prefix" "$len" "$depth" "$n_pairs" "$ART_READ_LEN" "$ART_FRAG_MEAN" "$ART_FRAG_SD" "$ART_PROFILE" "$ART_MASK_N" "$seed" \
        >"$dir/fastq/${prefix}.art_params.tsv"
}

sim_assemble_units() {
    local prefix
    sim_units | while IFS= read -r prefix; do
        if [ -e "$STATE/sim-art-simulate/$prefix.done" ]; then echo "$prefix"; fi
    done
}

sim_assemble_unit() {
    local prefix=$1 epi depth dir runs ubam
    sim_parse "$prefix"
    runs="$OUT/sim_art/runs"
    fastq_to_ubam "$runs/${prefix}_ubam" "$prefix" ILLUMINA \
        "$dir/fastq/${prefix}_read1.fq" "$dir/fastq/${prefix}_read2.fq"
    ubam=$(one_file "$runs/${prefix}_ubam/out/unmapped_bam" "*.bam")
    # shellcheck disable=SC2086
    run_miniwdl "$runs/${prefix}_assembly" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" $SIM_ASSEMBLY_ARGS
    collect_assembly "$runs/${prefix}_assembly" "$dir" "$prefix" pileup
    build_msa "$dir/${prefix}_gt_ref_msa.fasta" "$SIM_ORIG/${epi}_files/$epi.fasta" "$dir/$prefix.fasta"
    echo "called bases: $(n_called_bases "$dir/$prefix.fasta")"
    cleanup_rundirs "$runs/${prefix}_ubam" "$runs/${prefix}_assembly"
}

# ---------------------------------------------------------------------------
# 3b) GENOMICON-Seq: PCR of the ARTIC pools on each genome, then InSilicoSeq reads; same genomes and depths
#     as ART. Labels <EPI>_err_gs<model>.simulated_<d>x_cov. Each unit runs the pipeline in its own folder
#     (the container's working directory), with the genome, the primer tables and the config.

GS_ROOT=${OUT:-}/sim_gs

gs_prefix() { echo "${1}_err_gs${GS_ERROR_MODEL}.simulated_${2}x_cov"; }   # gs_prefix EPI DEPTH

gs_units() {
    local epi d
    sim_genomes | while IFS= read -r epi; do
        for d in $SIM_DEPTHS; do gs_prefix "$epi" "$d"; done
    done
}

gs_parse() {   # sets epi, depth, dir for a GENOMICON-Seq prefix
    epi=${1%%_err_*}
    depth=${1##*.simulated_}; depth=${depth%x_cov}
    dir="$GS_ROOT/${epi}_files"
}

gs_n_pools() { awk -F'\t' 'NF >= 7 { print $5 }' "$PRIMER_DIR/$GS_PRIMER_BED" | sort -u | wc -l | tr -d ' '; }

# gs_primer_tables DIR: all_primers.csv (name,F_R,seq), primer_set_<pool>.csv (name) and primer_names.csv
# (bed_name,genomicon_name) from the primer BED. GENOMICON-Seq requires names ending in -F or -R
# (primer_binding_fragments) and splits names at "_", so SARS-CoV-2_1_LEFT -> SARS-CoV-2-1-F (direction from
# the strand column).
gs_primer_tables() {
    local d=$1 bed="$PRIMER_DIR/$GS_PRIMER_BED" i=0 pool
    awk -F'\t' -v OFS=, 'NF >= 7 {
            n = $4; gsub(/_(LEFT|RIGHT)/, "", n); gsub(/_/, "-", n)
            print $4, n "-" ($6 == "-" ? "R" : "F"), ($6 == "-" ? "R" : "F"), toupper($7), $5
        }' "$bed" >"$d/.primers.tmp"
    awk -F, 'BEGIN { print "bed_name,genomicon_name" } { print $1 "," $2 }' "$d/.primers.tmp" >"$d/primer_names.csv"
    awk -F, 'BEGIN { print "name,F_R,seq" } { print $2 "," $3 "," $4 }' "$d/.primers.tmp" >"$d/all_primers.csv"
    [ "$(cut -d, -f2 "$d/.primers.tmp" | sort | uniq -d | wc -l)" -eq 0 ] || die "primer names not unique after renaming"
    for pool in $(cut -d, -f5 "$d/.primers.tmp" | sort -u); do
        i=$((i + 1))
        awk -F, -v p="$pool" 'BEGIN { print "name" } $5 == p { print $2 }' "$d/.primers.tmp" >"$d/primer_set_$i.csv"
    done
    rm -f "$d/.primers.tmp"
}

# gs_config TEMPLATE OUT KEY=value...: the template with those top-level keys replaced (comments kept)
gs_config() {
    local template=$1 out=$2; shift 2
    "$PYTHON" - "$template" "$out" "$@" <<'PY'
import re, sys
template, out, pairs = sys.argv[1], sys.argv[2], sys.argv[3:]
values = dict(p.split("=", 1) for p in pairs)
lines, seen = [], set()
for line in open(template):
    m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*:", line)
    if m and m.group(1) in values:
        key = m.group(1)
        v = values[key]
        lines.append(f"{key}: {v if v.lstrip('-').isdigit() and key in ('NUM_SAMPLES', 'FRAG_REPLICATES', 'NCORE', 'NUM_PCR', 'AMPLICON_LENGTH', 'MAX_AMPLICON_LENGTH') else chr(34) + v + chr(34)}\n")
        seen.add(key)
    else:
        lines.append(line)
missing = set(values) - seen
if missing:
    sys.exit(f"keys not in the config template: {sorted(missing)}")
open(out, "w").writelines(lines)
PY
}

# gs_snakemake WORK_DIR [docker user args] -- [snakemake args]: the pipeline in WORK_DIR (the container's
# working directory), to the end or as the extra arguments say (e.g. --until RULE)
gs_snakemake() {
    local work=$1; shift
    local dargs=()
    while [ $# -gt 0 ] && [ "$1" != -- ]; do dargs+=("$1"); shift; done
    shift
    "$DOCKER" run --rm --platform linux/amd64 ${dargs[@]+"${dargs[@]}"} \
        -e HOME=/usr/src/app/pipeline -e XDG_CACHE_HOME=/usr/src/app/pipeline/.cache \
        -e PATH="/opt/venv/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin" \
        --entrypoint /opt/venv/bin/python -v "$work":/usr/src/app/pipeline -w /usr/src/app/pipeline "$GS_IMAGE" \
        /opt/venv/bin/snakemake -j "$GS_SNAKEMAKE_JOBS" -p -s ./Snakefile_ampliseq --configfile ./config.yml "$@"
}

# gs_simulate PREFIX ROOT: runs GENOMICON-Seq for one unit; reads to ROOT/<EPI>_files/fastq/
gs_simulate() {
    local prefix=$1 GS_ROOT=$2 epi gname depth dir genome len n_pools num_reads target_pairs seed work uid=() p r f n_pairs extra=() n_mut_files read_len_obs
    gs_parse "$prefix"
    genome="$SIM_ORIG/${epi}_files/$epi.fasta"
    [ -f "$genome" ] || die "genome not found: $genome"
    [ -f "$GS_REPO/Snakefile_ampliseq" ] && [ -f "$GS_REPO/config_ampliseq.yml" ] || die "GS_REPO must hold Snakefile_ampliseq and config_ampliseq.yml"
    mkdir -p "$dir/fastq"
    len=$("$SEQTK" seq "$genome" | awk 'NR == 2 { print length($0); exit }')
    n_pools=$(gs_n_pools)
    [ "$n_pools" -gt 0 ] || die "no primers with pool and sequence in $PRIMER_DIR/$GS_PRIMER_BED"
    # target read pairs = depth x length / (2 x read length), split evenly over the PCR reactions
    target_pairs=$(awk -v d="$depth" -v L="$len" -v rl="$GS_READ_LEN" 'BEGIN { printf "%d", d * L / (2 * rl) }')
    num_reads=$(awk -v t="$target_pairs" -v n="$n_pools" -v u="$GS_READS_PER_UNIT" -v s="$GS_DEPTH_SCALE" \
        'BEGIN { x = t * 2 / u / n * s; printf "%d", (x == int(x)) ? x : int(x) + 1 }')
    [ "$num_reads" -gt 0 ] || die "NUM_READS 0 for depth $depth"
    seed=$(printf '%s' "$prefix" | cksum | awk '{ print $1 % 2147483647 }')
    work="$GS_ROOT/runs/${prefix}_gs"
    if [ -e "$work" ]; then mv "$work" "$work.failed.$(date +%Y%m%d_%H%M%S)"; fi
    mkdir -p "$work/input_data_ampliseq"
    cp "$GS_REPO/Snakefile_ampliseq" "$work/"
    if [ -d "$GS_REPO/scripts" ]; then cp -R "$GS_REPO/scripts" "$work/"; fi
    # one-line FASTA named after the EPI id without underscores: the pipeline names its database and tables after
    # the record, and fragmentation.R takes the genome name as the text before the first "_" (EPI_ISL_1 -> EPI)
    gname=${epi//_/}
    { echo ">$gname"; "$SEQTK" seq "$genome" | awk 'NR == 2 { print toupper($0) }'; } >"$work/input_data_ampliseq/$gname.fa"
    "$SAMTOOLS" faidx "$work/input_data_ampliseq/$gname.fa"
    gs_primer_tables "$work/input_data_ampliseq"
    if [ -n "$GS_CONFIG" ]; then IFS=';' read -r -a extra <<<"$GS_CONFIG"; fi
    gs_config "$GS_REPO/config_ampliseq.yml" "$work/config.yml" \
        NUM_SAMPLES=1 FRAG_REPLICATES=1 NCORE="$GS_NCORE" SEED="$seed" \
        OUTPUT_DIRECTORY=/usr/src/app/pipeline/Output_data_ampliseq INPUT_DIRECTORY=input_data_ampliseq \
        FASTA_FILE="$gname.fa" CIRCULAR=N MUTATION_RATE="$GS_MUTATION_RATE" PRIMERS=all_primers.csv NUM_PCR="$n_pools" \
        NUM_READS="$num_reads" ERROR_MODEL="$GS_ERROR_MODEL" ${extra[@]+"${extra[@]}"}
    if [ "$GS_DOCKER_USER" = 1 ]; then uid=(--user "$(id -u):$(id -g)"); fi
    # in two runs: up to the mutation step, to copy its tables (the pipeline deletes them at the end), then the rest
    gs_snakemake "$work" ${uid[@]+"${uid[@]}"} -- --until "$GS_MUT_RULE"
    # the mutations put into the genome copies (positions, copies), kept for checking the evaluation
    n_mut_files=0
    while IFS= read -r f; do
        cp "$f" "$dir/fastq/${prefix}.$(basename "$f")"; n_mut_files=$((n_mut_files + 1))
    done < <(find "$work/Output_data_ampliseq/sample_1" -maxdepth 3 \( -name '*_mutations_table.csv' -o -name '*_sample_table.csv' \) -type f)
    if [ "$n_mut_files" -eq 0 ]; then echo "warning: no mutation tables found under $work/Output_data_ampliseq/sample_1"; fi
    gs_snakemake "$work" ${uid[@]+"${uid[@]}"} --
    # both PCR reactions' reads into one pair of FASTQs (gzip members concatenate)
    for r in 1 2; do
        : >"$dir/fastq/${prefix}_R$r.fastq.gz.tmp"
        for p in $(seq 1 "$n_pools"); do
            f="$work/Output_data_ampliseq/sample_1/generated_reads/tech_replicate_1_PCR_${p}_R$r.fastq.gz"
            [ -s "$f" ] || die "GENOMICON-Seq wrote no $f"
            cat "$f" >>"$dir/fastq/${prefix}_R$r.fastq.gz.tmp"
        done
        mv "$dir/fastq/${prefix}_R$r.fastq.gz.tmp" "$dir/fastq/${prefix}_R$r.fastq.gz"
    done
    n_pairs=$(( $(gzip -dc "$dir/fastq/${prefix}_R1.fastq.gz" | wc -l) / 4 ))
    read_len_obs=$(gzip -dc "$dir/fastq/${prefix}_R1.fastq.gz" | awk 'NR % 4 == 2 { n++; s += length($0); if (length($0) > m) m = length($0) } END { if (n) printf "%.0f/%d", s / n, m; else print "NA" }')
    cp "$work/config.yml" "$dir/fastq/${prefix}.genomicon_config.yml"
    cp "$work/input_data_ampliseq/primer_names.csv" "$dir/fastq/${prefix}.genomicon_primer_names.csv"
    {
        printf 'prefix\tgenome_length\tdepth\ttarget_pairs\tNUM_READS_per_PCR\tPCR_reactions\tread_pairs_written\tread_length_setting\tread_length_mean_max_R1\tmodel\tdepth_scale\treads_per_unit\tmutation_rate\tseed\timage\n'
        printf '%s\t' "$prefix" "$len" "$depth" "$target_pairs" "$num_reads" "$n_pools" "$n_pairs" "$GS_READ_LEN" "$read_len_obs" \
            "$GS_ERROR_MODEL" "$GS_DEPTH_SCALE" "$GS_READS_PER_UNIT" "$GS_MUTATION_RATE" "$seed"
        printf '%s\n' "$GS_IMAGE"
    } >"$dir/fastq/${prefix}.genomicon_params.tsv"
    echo "read pairs: target $target_pairs, written $n_pairs (NUM_READS $num_reads per PCR reaction x $n_pools)"
    cleanup_rundirs "$work"
}

# gs_assemble PREFIX ROOT
gs_assemble() {
    local prefix=$1 GS_ROOT=$2 epi depth dir runs ubam
    gs_parse "$prefix"
    runs="$GS_ROOT/runs"
    fastq_to_ubam "$runs/${prefix}_ubam" "$prefix" ILLUMINA \
        "$dir/fastq/${prefix}_R1.fastq.gz" "$dir/fastq/${prefix}_R2.fastq.gz"
    ubam=$(one_file "$runs/${prefix}_ubam/out/unmapped_bam" "*.bam")
    # shellcheck disable=SC2086
    run_miniwdl "$runs/${prefix}_assembly" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" $GS_ASSEMBLY_ARGS \
        trim_coords_bed="$PRIMER_DIR/$GS_PRIMER_BED"
    collect_assembly "$runs/${prefix}_assembly" "$dir" "$prefix" pileup
    build_msa "$dir/${prefix}_gt_ref_msa.fasta" "$SIM_ORIG/${epi}_files/$epi.fasta" "$dir/$prefix.fasta"
    echo "called bases: $(n_called_bases "$dir/$prefix.fasta")"
    cleanup_rundirs "$runs/${prefix}_ubam" "$runs/${prefix}_assembly"
}

gs_simulate_unit() { gs_simulate "$1" "$OUT/sim_gs"; }
gs_assemble_unit() { gs_assemble "$1" "$OUT/sim_gs"; }

gs_assemble_units() {
    local prefix
    gs_units | while IFS= read -r prefix; do
        if [ -e "$STATE/sim-gs-simulate/$prefix.done" ]; then echo "$prefix"; fi
    done
}

# sim-gs-trial [EPI] [DEPTH]: one unit under sim_gs_trial/<time>/, not recorded in the stage state
stage_gs_trial() {
    local epi=${1:-} d=${2:-1} root prefix pile
    [ -n "$epi" ] || epi=$(sim_genomes | sed -n 1p)
    root="$OUT/sim_gs_trial/$(date +%Y%m%d_%H%M%S)"
    prefix=$(gs_prefix "$epi" "$d")
    mkdir -p "$root"
    log "GENOMICON-Seq trial: $prefix in $root (output in $root/trial.log)"
    # not inside "if !": bash turns errexit off in a condition, even with set -e in the subshell
    local rc=0
    set +e
    ( set -euo pipefail; gs_simulate "$prefix" "$root"; gs_assemble "$prefix" "$root" ) >"$root/trial.log" 2>&1 </dev/null
    rc=$?
    set -e
    if [ "$rc" -ne 0 ]; then
        echo "--- trial failed; the errors in $root/trial.log:"
        grep -n -B12 -A3 "Error in rule\|^error:" "$root/trial.log" | head -60 || tail -n 30 "$root/trial.log"
        die "trial failed; full output in $root/trial.log"
    fi
    log "GENOMICON-Seq trial finished"
    pile="$root/${epi}_files/${prefix}_piledup.txt"
    "$PYTHON" "$REPO/paper/summarize_depth_categories.py" --top 5 --pileups "$pile" --out "$root/depth.tsv" >/dev/null
    echo "--- reads"; cat "$root/${epi}_files/fastq/${prefix}.genomicon_params.tsv"
    echo "--- pileup depth (target: $d)"; cat "$root/depth.tsv"
    echo "--- mutation tables (first lines)"
    for f in "$root/${epi}_files/fastq/${prefix}".*_table.csv; do [ -f "$f" ] && { echo "$(basename "$f"): $(($(wc -l <"$f") - 1)) rows"; head -3 "$f"; }; done
    echo "--- assembly vs ground truth (indexing MSA)"
    "$SEQTK" seq "$root/${epi}_files/${prefix}_gt_ref_msa.fasta" | awk 'NR % 2 == 0' | "$PYTHON" -c '
import sys
gt, ref, asm = [l.strip().upper() for l in sys.stdin][:3]
acgt, gap = set("ACGT"), "-"
cols = [(g, a) for g, a in zip(gt, asm) if g != gap or a != gap]
n_gt = sum(g != gap for g, _ in cols)
n_acgt = sum(a in acgt for _, a in cols)
n_n = sum(a == "N" for _, a in cols)
n_gap = sum(a == gap for _, a in cols)
n_other = len(cols) - n_acgt - n_n - n_gap
both = [(g, a) for g, a in cols if g in acgt and a in acgt]
print("ground-truth sites", n_gt, "; assembly ACGT", n_acgt, ", N", n_n, ", other IUPAC", n_other, ", gap", n_gap)
print("where both are ACGT:", len(both), "sites,", sum(g != a for g, a in both), "differ")
'

}

# ---------------------------------------------------------------------------
# 4) ONT (ARTIC pipeline) and the Illumina runs of specimens sequenced on both platforms.
#    ONT_SHEET columns (header names): label, dataset, specimen, ont_runs (';'-separated), illumina_runs (';',
#    empty if unpaired), illumina_label, artic_scheme (name/length/version from the primer-scheme index, or
#    bed:<file in PRIMER_DIR> with REF_FASTA), clair3_model, min_length, max_length, illumina_primer_bed, chemistry.
#    label = the specimen's first ONT run; illumina_label = its first Illumina run. Folders: real_ont/<label>_files,
#    real_illumina_paired/<illumina_label>_files. Each specimen's runs on one platform are merged.

ont_labels() { awk -F, 'NR > 1 && $1 != "" { print $1 }' "$ONT_SHEET" | tr -d '\r'; }

ont_field() {   # ont_field LABEL COLUMN_NAME
    awk -F, -v l="$1" -v c="$2" 'NR == 1 { for (i = 1; i <= NF; i++) { gsub(/\r/, "", $i); h[$i] = i }; next }
        $1 == l { if (c in h) { v = $h[c]; gsub(/\r/, "", v); print v }; exit }' "$ONT_SHEET"
}

paired_labels() {   # ONT label <TAB> Illumina label, for specimens with Illumina runs
    local l il
    ont_labels | while IFS= read -r l; do
        il=$(ont_field "$l" illumina_label)
        if [ -n "$il" ]; then printf '%s\t%s\n' "$l" "$il"; fi
    done
}

ont_dir() { echo "$OUT/real_ont/${1}_files"; }
pil_dir() { echo "$OUT/real_illumina_paired/${1}_files"; }

# fetch_runs OUTDIR RUN... : fasterq-dump each run into OUTDIR. Default split mode (--split-3): paired runs give
# <run>_1.fastq and <run>_2.fastq in step, and reads whose mate is missing go to <run>.fastq (not used for paired
# runs). --split-files would put those reads into _1/_2 and put the mates out of step.
fetch_runs() {
    local outdir=$1 run; shift
    mkdir -p "$outdir"
    for run in "$@"; do
        "$FASTERQ_DUMP" --skip-technical --outdir "$outdir" "$run"
    done
}

ont_download_unit() {
    local l=$1 dir il idir tmpd runs ilruns r f n
    dir=$(ont_dir "$l")
    IFS=';' read -r -a runs <<<"$(ont_field "$l" ont_runs)"
    [ "${#runs[@]}" -gt 0 ] && [ -n "${runs[0]}" ] || die "no ONT runs for $l"
    mkdir -p "$dir/fastq"
    tmpd=$(mktemp -d "$dir/fastq/.download.XXXXXX")
    fetch_runs "$tmpd" "${runs[@]}"
    : >"$dir/fastq/$l.fastq.tmp"
    for r in "${runs[@]}"; do
        n=0
        for f in "$tmpd/$r".fastq "$tmpd/${r}_1.fastq"; do [ -f "$f" ] && { cat "$f" >>"$dir/fastq/$l.fastq.tmp"; n=1; }; done
        [ "$n" = 1 ] || die "fasterq-dump wrote no FASTQ for $r"
    done
    gzip -c "$dir/fastq/$l.fastq.tmp" >"$dir/fastq/$l.fastq.gz.tmp" && mv "$dir/fastq/$l.fastq.gz.tmp" "$dir/fastq/$l.fastq.gz"
    rm -rf "$tmpd" "$dir/fastq/$l.fastq.tmp"
    echo "ONT reads: $(( $(gzip -dc "$dir/fastq/$l.fastq.gz" | wc -l) / 4 )) from ${runs[*]}"
}

pil_download_units() {
    local l il
    paired_labels | while IFS="$(printf '\t')" read -r l il; do echo "$il"; done
}

# the Illumina runs of a paired specimen, merged per mate; both mate files must have the same number of reads
pil_download_unit() {
    local il=$1 l idir tmpd ilruns r m n1 n2
    l=$(ont_label_of "$il"); idir=$(pil_dir "$il")
    IFS=';' read -r -a ilruns <<<"$(ont_field "$l" illumina_runs)"
    [ "${#ilruns[@]}" -gt 0 ] && [ -n "${ilruns[0]}" ] || die "no Illumina runs for $il"
    mkdir -p "$idir/fastq"
    tmpd=$(mktemp -d "$idir/fastq/.download.XXXXXX")
    fetch_runs "$tmpd" "${ilruns[@]}"
    for m in 1 2; do
        : >"$idir/fastq/${il}_$m.fastq.tmp"
        for r in "${ilruns[@]}"; do
            [ -f "$tmpd/${r}_$m.fastq" ] || die "no mate $m for Illumina run $r (single-end?)"
            cat "$tmpd/${r}_$m.fastq" >>"$idir/fastq/${il}_$m.fastq.tmp"
        done
    done
    n1=$(( $(wc -l <"$idir/fastq/${il}_1.fastq.tmp") / 4 )); n2=$(( $(wc -l <"$idir/fastq/${il}_2.fastq.tmp") / 4 ))
    [ "$n1" -eq "$n2" ] || die "mate files differ: $n1 vs $n2 reads"
    for m in 1 2; do mv "$idir/fastq/${il}_$m.fastq.tmp" "$idir/fastq/${il}_$m.fastq"; done
    for r in "${ilruns[@]}"; do
        if [ -f "$tmpd/$r.fastq" ]; then echo "$r: $(( $(wc -l <"$tmpd/$r.fastq") / 4 )) reads without a mate, not used"; fi
    done
    rm -rf "$tmpd"
    echo "Illumina read pairs: $n1 from ${ilruns[*]}"
}

# artic_scheme_args LABEL: the primer-scheme arguments of artic minion
artic_scheme_args() {
    local sch name len ver
    sch=$(ont_field "$1" artic_scheme)
    case "$sch" in
        bed:*) printf -- '--bed %s --ref %s' "$PRIMER_DIR/${sch#bed:}" "$REF_FASTA" ;;
        */*/*) name=${sch%%/*}; len=${sch#*/}; len=${len%%/*}; ver=${sch##*/}
               printf -- '--scheme-name %s --scheme-length %s --scheme-version %s' "$name" "$len" "$ver" ;;
        *) die "$1: artic_scheme must be name/length/version or bed:<file>, not '$sch'" ;;
    esac
}

# artic_minion LABEL PREFIX READS MIN_DEPTH RUN_DIR: artic minion in RUN_DIR (a leftover folder is moved aside);
# checks that it wrote a consensus and that the scheme's reference is REF_FASTA
artic_minion() {
    local l=$1 prefix=$2 reads=$3 mindepth=$4 rdir=$5 model a b
    if [ -e "$rdir" ]; then mv "$rdir" "$rdir.failed.$(date +%Y%m%d_%H%M%S)"; fi
    mkdir -p "$rdir/tmp"
    model=$(ont_field "$l" clair3_model)
    [ -n "$model" ] || die "$l: no clair3_model in the sheet (the SRA read headers carry no basecall model)"
    # TMPDIR inside the run folder: artic keeps Clair3's work in <tmp>/artic_clair3_<id> and clears it first, so two
    # runs of the same reads in a shared /tmp (seen with ont-mincov: "Directory not empty") break each other
    # shellcheck disable=SC2046,SC2086
    ( cd "$rdir" && TMPDIR="$rdir/tmp" "$ARTIC" minion --threads "$ARTIC_THREADS" --min-depth "$mindepth" --model "$model" \
        ${ARTIC_MODEL_DIR:+--model-dir "$ARTIC_MODEL_DIR"} $(artic_scheme_args "$l") $ARTIC_EXTRA_ARGS \
        --read-file "$reads" "$prefix" )
    [ -s "$rdir/$prefix.consensus.fasta" ] || die "artic wrote no $prefix.consensus.fasta"
    # positions are only comparable if the scheme's reference is REF_FASTA (Wuhan-Hu-1)
    if [ -f "$rdir/$prefix.reference.fasta" ]; then
        a=$(seq_of "$rdir/$prefix.reference.fasta"); b=$(seq_of "$REF_FASTA")
        [ "$a" = "$b" ] || die "the primer scheme's reference differs from REF_FASTA (${#a} vs ${#b} bp)"
    fi
}

# run_artic LABEL PREFIX READS MIN_DEPTH DEST: artic minion in its own folder; collects the consensus, the
# primer-trimmed BAM and its pileup into DEST as PREFIX.fasta, PREFIX.bam, PREFIX_piledup.txt
run_artic() {
    local l=$1 prefix=$2 reads=$3 mindepth=$4 dest=$5 rdir f
    rdir="$OUT/real_ont/runs/${prefix}_artic"
    artic_minion "$l" "$prefix" "$reads" "$mindepth" "$rdir"
    mkdir -p "$dest"
    copy_to "$rdir/$prefix.consensus.fasta" "$dest/$prefix.fasta"
    copy_to "$rdir/$prefix.primertrimmed.rg.sorted.bam" "$dest/$prefix.bam"
    "$SAMTOOLS" mpileup -f "$REF_FASTA" "$dest/$prefix.bam" >"$dest/${prefix}_piledup.txt.tmp.$$"
    mv "$dest/${prefix}_piledup.txt.tmp.$$" "$dest/${prefix}_piledup.txt"
    for f in summary.tsv amplicons.tsv coverage_mask.txt minion.log.txt; do
        if [ -f "$rdir/$prefix.$f" ]; then copy_to "$rdir/$prefix.$f" "$dest/$prefix.artic.$f"; fi
    done
    echo "called bases: $(n_called_bases "$dest/$prefix.fasta")"
    cleanup_rundirs "$rdir"
}

ont_full_units() {
    local l
    ont_labels | while IFS= read -r l; do
        if [ -e "$STATE/ont-download/$l.done" ]; then echo "$l"; fi
    done
}

ont_full_unit() {
    local l=$1 dir lo hi stats
    dir=$(ont_dir "$l")
    lo=$(ont_field "$l" min_length); hi=$(ont_field "$l" max_length)
    [ -n "$lo" ] && [ -n "$hi" ] || die "$l: no min_length/max_length in the sheet"
    # read-length window of the scheme (as artic guppyplex --min-length/--max-length); kept for the subsamples
    stats=$("$PYTHON" - "$dir/fastq/$l.fastq.gz" "$dir/fastq/$l.filtered.fastq.gz" "$lo" "$hi" <<'PY'
import gzip, sys
src, dst, lo, hi = sys.argv[1], sys.argv[2] + ".tmp", int(sys.argv[3]), int(sys.argv[4])
n_in = n = bases = 0
with gzip.open(src, "rt") as f, gzip.open(dst, "wt") as out:
    while True:
        rec = [f.readline() for _ in range(4)]
        if not rec[0]:
            break
        n_in += 1
        L = len(rec[1].rstrip("\n"))
        if lo <= L <= hi:
            out.write("".join(rec)); n += 1; bases += L
import os
os.replace(dst, sys.argv[2])
print(n_in, n, bases, round(bases / n) if n else 0)
PY
)
    read -r n_in n_kept bases mean_len <<<"$stats"
    [ "$n_kept" -gt 0 ] || die "$l: no reads within $lo-$hi bp"
    run_artic "$l" "$l" "$dir/fastq/$l.filtered.fastq.gz" "$ONT_FULL_MINDEPTH" "$dir"
    build_msa "$dir/${l}_pwise_msa.fasta" "$dir/$l.fasta"
    printf 'label\treads\treads_in_window\twindow\tbases_in_window\tmean_length\tscheme\tclair3_model\tmin_depth\tartic_version\n%s\t%s\t%s\t%s-%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$l" "$n_in" "$n_kept" "$lo" "$hi" "$bases" "$mean_len" "$(ont_field "$l" artic_scheme)" "$(ont_field "$l" clair3_model)" \
        "$ONT_FULL_MINDEPTH" "$("$ARTIC" -v 2>&1 | tail -1)" >"$dir/fastq/$l.read_params.tsv"
}

ont_subsample_units() {
    local l d
    ont_labels | while IFS= read -r l; do
        [ -e "$STATE/ont-full/$l.done" ] || continue
        for d in $ONT_SUB_DEPTHS; do echo "${l}_sub$d"; done
    done
}

# ONT subsample: depth x consensus length / mean read length (of the reads in the length window) reads,
# seqtk sample -s SUBSAMPLE_SEED; ARTIC with min depth 3
ont_subsample_unit() {
    local prefix=$1 l=${1%_sub*} d=${1##*_sub} dir mean_len glen n
    dir=$(ont_dir "$l")
    mean_len=$(awk -F'\t' 'NR == 2 { print $6 }' "$dir/fastq/$l.read_params.tsv")
    glen=$("$SEQTK" seq "$dir/$l.fasta" | awk 'NR == 2 { print length($0) }')
    n=$(awk -v d="$d" -v g="$glen" -v m="$mean_len" 'BEGIN { x = d * g / m; printf "%d", (x == int(x)) ? x : int(x) + 1 }')
    [ "$n" -gt 0 ] || die "0 reads for $prefix"
    "$SEQTK" sample -s"$SUBSAMPLE_SEED" "$dir/fastq/$l.filtered.fastq.gz" "$n" | gzip -c >"$dir/fastq/$prefix.fastq.gz.tmp"
    mv "$dir/fastq/$prefix.fastq.gz.tmp" "$dir/fastq/$prefix.fastq.gz"
    printf 'prefix\tdepth\treads\tmean_length\tgenome_length\tseed\n%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$prefix" "$d" "$n" "$mean_len" "$glen" "$SUBSAMPLE_SEED" >"$dir/fastq/$prefix.subsample_params.tsv"
    run_artic "$l" "$prefix" "$dir/fastq/$prefix.fastq.gz" "$ONT_SUB_MINDEPTH" "$dir"
    build_msa "$dir/${prefix}_gt_ref_msa.fasta" "$dir/$l.fasta" "$dir/$prefix.fasta"
}

# ONT subsamples at the other minimum depths (ONT_MINCOVS; ont-subsample made 3): the same reads through ARTIC,
# consensus + indexing MSA against the ONT full-depth consensus; no pileup, priors or calls.
# Output: ont_mincov/mincov<k>/<label>_files/
# one minimum depth after the other: two ARTIC runs of the same reads at once share a temporary folder
ont_mincov_units() {
    local l d mc
    for mc in $ONT_MINCOVS; do
        ont_labels | while IFS= read -r l; do
            for d in $ONT_SUB_DEPTHS; do
                if [ -e "$STATE/ont-subsample/${l}_sub$d.done" ]; then echo "${l}_sub$d.mincov$mc"; fi
            done
        done
    done
}

ont_mincov_unit() {
    local prefix=${1%.mincov*} mc=${1##*.mincov} l dir dest rdir n
    l=${prefix%_sub*}; dir=$(ont_dir "$l")
    dest="$OUT/ont_mincov/mincov$mc/${l}_files"
    rdir="$OUT/ont_mincov/runs/${prefix}_mincov$mc"
    [ -s "$dir/fastq/$prefix.fastq.gz" ] || die "reads not found: $dir/fastq/$prefix.fastq.gz"
    artic_minion "$l" "$prefix" "$dir/fastq/$prefix.fastq.gz" "$mc" "$rdir"
    mkdir -p "$dest"
    copy_to "$rdir/$prefix.consensus.fasta" "$dest/$prefix.fasta"
    n=$(n_called_bases "$dest/$prefix.fasta")
    echo "min depth $mc: called bases $n"
    if [ "$n" -eq 0 ]; then
        echo "min depth $mc: no called bases, no MSA (marker $prefix.no_called_bases)"
        : >"$dest/$prefix.no_called_bases"
    else
        build_msa "$dest/${prefix}_gt_ref_msa.fasta" "$dir/$l.fasta" "$dest/$prefix.fasta"
    fi
    cleanup_rundirs "$rdir"
}

# --- Illumina side of paired specimens: as the real runs (03-18 procedure)

pil_full_units() {
    local l il
    paired_labels | while IFS="$(printf '\t')" read -r l il; do
        if [ -e "$STATE/paired-illumina-download/$il.done" ]; then echo "$il"; fi
    done
}

ont_label_of() { awk -F, -v il="$1" 'NR == 1 { for (i = 1; i <= NF; i++) { gsub(/\r/, "", $i); h[$i] = i }; next }
    { v = $h["illumina_label"]; gsub(/\r/, "", v) } v == il { print $1; exit }' "$ONT_SHEET"; }

pil_full_unit() {
    local il=$1 l dir runs bed ubam
    l=$(ont_label_of "$il"); dir=$(pil_dir "$il"); runs="$OUT/real_illumina_paired/runs"
    bed=$(ont_field "$l" illumina_primer_bed)
    [ -f "$PRIMER_DIR/$bed" ] || die "Illumina primer BED not found: $PRIMER_DIR/$bed"
    fastq_to_ubam "$runs/${il}_full_ubam" "$il" ILLUMINA "$dir/fastq/${il}_1.fastq" "$dir/fastq/${il}_2.fastq"
    ubam=$(one_file "$runs/${il}_full_ubam/out/unmapped_bam" "*.bam")
    copy_to "$ubam" "$dir/$il.unmapped.bam"
    # shellcheck disable=SC2086
    run_miniwdl "$runs/${il}_full_assembly" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$dir/$il.unmapped.bam" reference_fasta="$REF_FASTA" \
        min_coverage="$REAL_FULL_MINCOV" $REAL_SUB_ASSEMBLY_ARGS trim_coords_bed="$PRIMER_DIR/$bed"
    collect_assembly "$runs/${il}_full_assembly" "$dir" "$il" pileup
    build_msa "$dir/${il}_pwise_msa.fasta" "$dir/$il.fasta"
    echo "called bases: $(n_called_bases "$dir/$il.fasta")"
    cleanup_rundirs "$runs/${il}_full_ubam" "$runs/${il}_full_assembly"
}

pil_subsample_units() {
    local l il d
    paired_labels | while IFS="$(printf '\t')" read -r l il; do
        [ -e "$STATE/paired-illumina-full/$il.done" ] || continue
        for d in $ONT_SUB_DEPTHS; do echo "${il}_sub$d"; done
    done
}

pil_subsample_unit() {
    local prefix=$1 il=${1%_sub*} d=${1##*_sub} l dir runs bed n_pairs ubam
    l=$(ont_label_of "$il"); dir=$(pil_dir "$il"); runs="$OUT/real_illumina_paired/runs"
    bed=$(ont_field "$l" illumina_primer_bed)
    n_pairs=$("$PYTHON" "$REPO/paper/get_subsample_n_reads.py" "$d" "$dir/${il}_assembly_outputs.json")
    "$SEQTK" sample -s"$SUBSAMPLE_SEED" "$dir/fastq/${il}_1.fastq" "$n_pairs" >"$dir/fastq/${prefix}_1.fq.tmp.$$"
    "$SEQTK" sample -s"$SUBSAMPLE_SEED" "$dir/fastq/${il}_2.fastq" "$n_pairs" >"$dir/fastq/${prefix}_2.fq.tmp.$$"
    mv "$dir/fastq/${prefix}_1.fq.tmp.$$" "$dir/fastq/${prefix}_1.fq"; mv "$dir/fastq/${prefix}_2.fq.tmp.$$" "$dir/fastq/${prefix}_2.fq"
    printf 'prefix\tdepth\tread_pairs\tseed\n%s\t%s\t%s\t%s\n' "$prefix" "$d" "$n_pairs" "$SUBSAMPLE_SEED" >"$dir/fastq/$prefix.subsample_params.tsv"
    fastq_to_ubam "$runs/${prefix}_ubam" "$prefix" ILLUMINA "$dir/fastq/${prefix}_1.fq" "$dir/fastq/${prefix}_2.fq"
    ubam=$(one_file "$runs/${prefix}_ubam/out/unmapped_bam" "*.bam")
    assemble_real_sub "$prefix" 3 "$ubam" "$bed" "$runs/${prefix}_assembly" "$dir" pileup "$dir/$il.fasta"
    cleanup_rundirs "$runs/${prefix}_ubam"
}

# paired-gt-check: per specimen of ONT_SHEET, the full-depth consensus of both platforms: internal Ns (between the
# first and last called base; ARTIC pads the genome ends with N) and share of the genome called; pass if both have
# at most GT_MAX_INTERNAL_N internal Ns and at least GT_MIN_CALLED of the genome called (an empty or partial
# consensus has no internal Ns). Writes <ONT_SHEET name>.gt_check.tsv in OUT.
stage_paired_gt_check() {
    local out list
    out="$OUT/$(basename "$ONT_SHEET" .csv).gt_check.tsv"
    list=$(mktemp "$OUT/.gt_check.XXXXXX")
    paired_labels | while IFS="$(printf '\t')" read -r l il; do
        printf '%s\t%s\t%s\t%s\t%s\n' "$l" "$il" "$(ont_field "$l" dataset)" "$(ont_dir "$l")/$l.fasta" "$(pil_dir "$il")/$il.fasta"
    done >"$list"
    "$PYTHON" - "$GT_MAX_INTERNAL_N" "$out" "$list" "$GT_MIN_CALLED" <<'PY'
import os, sys
from collections import Counter
maxn, out, listing, minc = int(sys.argv[1]), sys.argv[2], sys.argv[3], float(sys.argv[4])

def stats(path):
    if not os.path.exists(path):
        return None
    s = "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()
    return s.strip("N").count("N"), sum(s.count(c) for c in "ACGT") / 29903

rows, n_pass, n_pending = [], 0, 0
for line in open(listing):
    l, il, ds, of, iff = line.rstrip("\n").split("\t")
    o, i = stats(of), stats(iff)
    if o is None or i is None:
        status = "pending"; n_pending += 1
    else:
        status = "pass" if o[0] <= maxn and i[0] <= maxn and o[1] >= minc and i[1] >= minc else "fail"
        n_pass += status == "pass"
    cell = lambda x, k: "" if x is None else (str(x[0]) if k == 0 else f"{x[1]:.4f}")
    rows.append([l, il, ds, cell(o, 0), cell(o, 1), cell(i, 0), cell(i, 1), status])
with open(out, "w") as fh:
    fh.write("label\tillumina_label\tdataset\tont_internal_N\tont_called\tillumina_internal_N\tillumina_called\tstatus\n")
    fh.writelines("\t".join(r) + "\n" for r in rows)
c = Counter((r[2], r[7]) for r in rows)
print(f"paired-gt-check (internal N <= {maxn} and >= {minc:.0%} called, both platforms): {n_pass} pass, {len(rows) - n_pass - n_pending} fail, "
      f"{n_pending} pending (a full-depth consensus missing); " + ", ".join(f"{d} {st} {n}" for (d, st), n in sorted(c.items())))
print(f"  {out}")
PY
    rm -f "$list"
}

# paired-xgt: for every finished full-depth and subsample unit of a paired specimen, an MSA against the OTHER
# platform's full-depth consensus: <prefix>_xgt_ref_msa.fasta (ground truth, reference, this assembly).
# No done markers: rerun after more units finish; only missing MSAs are built, JOBS at a time.
paired_xgt_units() {
    local l il
    paired_labels | while IFS="$(printf '\t')" read -r l il; do
        if [ -e "$STATE/ont-full/$l.done" ] && [ -e "$STATE/paired-illumina-full/$il.done" ]; then echo "$l"; fi
    done
}

# one line per missing cross-platform MSA: OUT_MSA <TAB> GROUND_TRUTH <TAB> ASSEMBLY
xgt_jobs() {
    local l il od id d p
    paired_xgt_units | while IFS= read -r l; do
        il=$(ont_field "$l" illumina_label); od=$(ont_dir "$l"); id=$(pil_dir "$il")
        for p in "$l" $(for d in $ONT_SUB_DEPTHS; do echo "${l}_sub$d"; done); do
            if [ -s "$od/$p.fasta" ] && [ ! -e "$od/${p}_xgt_ref_msa.fasta" ]; then
                printf '%s\t%s\t%s\n' "$od/${p}_xgt_ref_msa.fasta" "$id/$il.fasta" "$od/$p.fasta"
            fi
        done
        for p in "$il" $(for d in $ONT_SUB_DEPTHS; do echo "${il}_sub$d"; done); do
            if [ -s "$id/$p.fasta" ] && [ ! -e "$id/${p}_xgt_ref_msa.fasta" ]; then
                printf '%s\t%s\t%s\n' "$id/${p}_xgt_ref_msa.fasta" "$od/$l.fasta" "$id/$p.fasta"
            fi
        done
    done
}

stage_paired_xgt() {
    local job_list out gt asm n=0 n_fail=0 unit_log
    mkdir -p "$LOGS/paired-xgt"
    job_list=$(mktemp "$OUT/.xgt_jobs.XXXXXX")
    xgt_jobs >"$job_list"
    log "paired-xgt: $(wc -l <"$job_list" | tr -d ' ') cross-platform MSAs to build ($(paired_xgt_units | wc -l | tr -d ' ') specimens with both full-depth consensuses), $JOBS at a time, mafft --thread $MAFFT_THREADS"
    while IFS="$(printf '\t')" read -r out gt asm; do
        throttle
        unit_log="$LOGS/paired-xgt/$(basename "$out" _xgt_ref_msa.fasta).log"
        ( set -euo pipefail; build_msa "$out" "$gt" "$asm" ) >"$unit_log" 2>&1 </dev/null &
        n=$((n + 1))
    done <"$job_list"
    wait
    while IFS="$(printf '\t')" read -r out gt asm; do
        if [ ! -s "$out" ]; then
            n_fail=$((n_fail + 1)); log "FAILED paired-xgt $(basename "$out"): $LOGS/paired-xgt/$(basename "$out" _xgt_ref_msa.fasta).log"
        fi
    done <"$job_list"
    rm -f "$job_list"
    log "paired-xgt: built $((n - n_fail)), failed $n_fail"
    [ "$n_fail" -eq 0 ]
}

# ---------------------------------------------------------------------------
# 1c) The current real dataset in one place: real_current/<SRR>_files/ holds links to each run's
#     min_coverage-3 subsamples (from real_resub/ for the runs in RESUB_SHEET, otherwise the preprint's)
#     and its full-depth files and ground truth (the preprint's). Links only: nothing is copied or moved.
#     sources.tsv says where each label comes from; a label missing at its source is listed as missing.

real_runs() {
    {
        awk -F, 'NR > 1 { n = split($2, p, "/"); sub(/_sub[^_]*\.bam$/, "", p[n]); print p[n] }' "$REAL_SUB_SHEET"
        resub_runs
    } | sort -u
}

# link_prior SRC_DIR DEST_DIR PREFIX: the formatted prior (tronko_PP/PREFIX.PP.txt) or, if there is none yet, the
# raw print-PP file (tronko_PP/raw/PREFIX.PP.txt); prints ok or missing
link_prior() {
    local src=$1 dest=$2 prefix=$3
    if [ -f "$src/tronko_PP/$prefix.PP.txt" ]; then
        mkdir -p "$dest/tronko_PP"; ln -sfn "$src/tronko_PP/$prefix.PP.txt" "$dest/tronko_PP/$prefix.PP.txt"; echo ok
    elif [ -f "$src/tronko_PP/raw/$prefix.PP.txt" ]; then
        mkdir -p "$dest/tronko_PP/raw"; ln -sfn "$src/tronko_PP/raw/$prefix.PP.txt" "$dest/tronko_PP/raw/$prefix.PP.txt"; echo ok
    else
        echo missing
    fi
}

# link_files SRC_DIR DEST_DIR GLOB [EXCLUDE_GLOB]: links the regular files of SRC_DIR matching GLOB
# (and not EXCLUDE_GLOB); prints how many
link_files() {
    local src=$1 dest=$2 pattern=$3 exclude=${4:-} f n=0
    for f in "$src"/$pattern; do
        [ -f "$f" ] || continue
        # shellcheck disable=SC2254
        if [ -n "$exclude" ]; then case "$(basename "$f")" in $exclude) continue ;; esac; fi
        ln -sfn "$f" "$dest/$(basename "$f")"
        n=$((n + 1))
    done
    echo "$n"
}

stage_real_current() {
    local cur="$OUT/real_current" resub run d src n pr n_missing=0 n_resub_runs=0 n_noprior=0
    resub=$(resub_runs | tr '\n' ' ')
    mkdir -p "$cur"
    find "$cur" -type l -delete    # old links only; their targets are untouched
    printf 'run\tlabel\tsource_dir\tstatus\tprior\n' >"$cur/sources.tsv"
    while IFS= read -r run; do
        mkdir -p "$cur/${run}_files"
        n=$(link_files "$REAL_ORIG/${run}_files" "$cur/${run}_files" "$run[._]*" "${run}_sub*")
        pr=$(link_prior "$REAL_ORIG/${run}_files" "$cur/${run}_files" "$run")
        [ "$pr" = ok ] || n_noprior=$((n_noprior + 1))
        if [ -f "$cur/${run}_files/${run}_piledup.txt" ]; then
            printf '%s\tfull\t%s\tok\t%s\n' "$run" "$REAL_ORIG/${run}_files" "$pr" >>"$cur/sources.tsv"
        else
            printf '%s\tfull\t%s\tmissing\t%s\n' "$run" "$REAL_ORIG/${run}_files" "$pr" >>"$cur/sources.tsv"
            n_missing=$((n_missing + 1))
        fi
        src="$REAL_ORIG/${run}_files"
        if in_list "$run" "$resub"; then src="$OUT/real_resub/${run}_files"; n_resub_runs=$((n_resub_runs + 1)); fi
        for d in $REAL_ALL_DEPTHS; do
            link_files "$src" "$cur/${run}_files" "${run}_sub$d[._]*" >/dev/null
            pr=$(link_prior "$src" "$cur/${run}_files" "${run}_sub$d")
            if in_list "$d" "$REAL_SUB_DEPTHS" && [ "$pr" != ok ]; then n_noprior=$((n_noprior + 1)); fi
            if [ -f "$src/${run}_sub${d}_piledup.txt" ]; then
                printf '%s\t%s\t%s\tok\t%s\n' "$run" "$d" "$src" "$pr" >>"$cur/sources.tsv"
            else
                printf '%s\t%s\t%s\tmissing\t%s\n' "$run" "$d" "$src" "$pr" >>"$cur/sources.tsv"
                n_missing=$((n_missing + 1))
            fi
        done
    done < <(real_runs)
    echo "real_current: $(real_runs | wc -l | tr -d ' ') runs ($n_resub_runs from real_resub), labels [$REAL_ALL_DEPTHS] + full"
    echo "  missing pileups: $n_missing (listed as missing in $cur/sources.tsv)"
    echo "  units without a prior (full depth and the call labels [$REAL_SUB_DEPTHS]): $n_noprior (column prior in sources.tsv; for runs in RESUB_SHEET, rerun real-current after tronko-import)"
    if [ "$n_missing" -gt 0 ]; then
        awk -F'\t' '$4 == "missing" { print "    " $1 " " $2 "  (" $3 ")" }' "$cur/sources.tsv" | sed -n '1,20p'
    fi
}

# ---------------------------------------------------------------------------
# 1d) The preprint's custom simulation in one place, with its gaps filled: sim_custom/<EPI>_files/ holds links to
#     each unit's preprint assembly, pileup, indexing MSA and prior (<prefix> = <EPI>_err_<beta>.simulated_<d>x_cov;
#     the assembly file is found by name, as in analysis/preprint_completeness). units.tsv: per unit, what exists.
#     Units without an assembly are re-assembled from their reads (custom-sim-assemble) and placed again, even if a
#     preprint prior exists (a prior belongs to the assembly that was placed). Nothing is written to SIM_ORIG.

custom_dir() { echo "$OUT/sim_custom/${1}_files"; }

stage_custom_sim_link() {
    local root="$OUT/sim_custom"
    mkdir -p "$root"
    find "$root" -maxdepth 3 -type l -delete    # old links only
    "$PYTHON" - "$SIM_ORIG" "$root" "$CUSTOM_SIM_ERRORS" "$CUSTOM_SIM_DEPTHS" "$(sim_genomes | tr '\n' ' ')" \
        "$CUSTOM_SIM_NEW_DEPTHS" <<'PY'
import glob, os, re, sys
orig, root, errors, depths = sys.argv[1], sys.argv[2], sys.argv[3].split(), sys.argv[4].split()
genomes = sys.argv[5].split()
new_depths = sys.argv[6].split()

def link(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.lexists(dst) and os.path.islink(dst):
        os.remove(dst)
    if not os.path.exists(dst):
        os.symlink(src, dst)

def find_assembly(d, g, e, dep):
    pat = re.compile(re.escape(g) + r".*" + re.escape(e) + r"[._].*(?<![0-9.])" + re.escape(dep) + r"x")
    c = [p for p in glob.glob(os.path.join(d, "*.fasta"))
         if not os.path.basename(p).endswith(("_msa.fasta", "_gt_ref.fasta", "_pwise.fasta")) and pat.search(os.path.basename(p))]
    return c[0] if len(c) == 1 else None

rows, counts = [], {}
for g in genomes:
    src, dst = os.path.join(orig, f"{g}_files"), os.path.join(root, f"{g}_files")
    os.makedirs(dst, exist_ok=True)
    if os.path.exists(os.path.join(src, f"{g}.fasta")):
        link(os.path.join(src, f"{g}.fasta"), os.path.join(dst, f"{g}.fasta"))
    for e in errors:
        for dep in new_depths:
            # depths added in the revision: reads and assembly only under OUT (custom-sim-simulate, -assemble)
            p = f"{g}_err_{e}.simulated_{dep}x_cov"
            reads = all(os.path.exists(os.path.join(dst, "fastq", f"{p}_read{m}.fq")) for m in (1, 2))
            if os.path.exists(os.path.join(dst, f"{p}_gt_ref_msa.fasta")):   # the assembly unit's last step
                status = "new_assembled"
            else:
                status = "new_needs_assembly" if reads else "new_no_reads"
            counts[status] = counts.get(status, 0) + 1
            rows.append((g, e, dep, p, status))
        for dep in depths:
            p = f"{g}_err_{e}.simulated_{dep}x_cov"
            asm = find_assembly(src, g, e, dep)
            reads = all(os.path.exists(os.path.join(src, "fastq", f"{p}_read{m}.fq")) for m in (1, 2))
            if os.path.exists(os.path.join(dst, f"{p}.fasta")) and not os.path.islink(os.path.join(dst, f"{p}.fasta")):
                status = "reassembled"            # made by custom-sim-assemble; keep it and do not link the old prior
            elif asm is None:
                status = "needs_assembly" if reads else "no_assembly_no_reads"
            else:
                link(asm, os.path.join(dst, f"{p}.fasta"))
                for suf in ("_piledup.txt", "_gt_ref_msa.fasta"):
                    if os.path.exists(os.path.join(src, p + suf)):
                        link(os.path.join(src, p + suf), os.path.join(dst, p + suf))
                pp = os.path.join(src, "tronko_PP", f"{p}.PP.txt")
                if os.path.exists(pp) and os.path.getsize(pp) > 0:
                    link(pp, os.path.join(dst, "tronko_PP", f"{p}.PP.txt")); status = "has_prior"
                else:
                    status = "needs_prior"
            counts[status] = counts.get(status, 0) + 1
            rows.append((g, e, dep, p, status))
with open(os.path.join(root, "units.tsv"), "w") as f:
    f.write("genome\terror_rate\tdepth\tprefix\tstatus\n")
    f.writelines("\t".join(r) + "\n" for r in rows)
print(f"sim_custom: {len(rows)} units: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
PY
}

# custom-sim-simulate: reads for the custom simulation at CUSTOM_SIM_NEW_DEPTHS, as the preprint made them
# (scripts/legacy/step1_gisaid_to_fastq.sh): the same simulator (CUSTOM_SIM_SCRIPT), the genome's own per-site
# error-rate file from the preprint (<EPI>_err_<beta>, read only), read length 215, insert argument 50, read pairs =
# depth x genome length / 430 (truncated). Runs in a temporary folder under OUT with links to the inputs, so nothing
# is written to SIM_ORIG. Output: sim_custom/<EPI>_files/fastq/<prefix>_read{1,2}.fq + <prefix>.sim_params.tsv.
custom_simulate_units() {
    local epi e d
    sim_genomes | while IFS= read -r epi; do
        for e in $CUSTOM_SIM_ERRORS; do
            for d in $CUSTOM_SIM_NEW_DEPTHS; do echo "${epi}_err_$e.simulated_${d}x_cov"; done
        done
    done
}

custom_simulate_unit() {
    local prefix=$1 epi beta depth dir genome errf len n_pairs seed tmpd r1 r2 f n
    epi=${prefix%%_err_*}; beta=${prefix#*_err_}; beta=${beta%%.simulated_*}
    depth=${prefix##*.simulated_}; depth=${depth%x_cov}
    dir=$(custom_dir "$epi")
    genome="$SIM_ORIG/${epi}_files/$epi.fasta"; errf="$SIM_ORIG/${epi}_files/${epi}_err_$beta"
    [ -s "$genome" ] || die "genome not found: $genome"
    [ -s "$errf" ] || die "per-site error-rate file not found: $errf"
    [ -f "$CUSTOM_SIM_SCRIPT" ] || die "simulator not found: $CUSTOM_SIM_SCRIPT"
    len=$("$SEQTK" seq "$genome" | awk 'NR == 2 { print length($0); exit }')
    n=$(wc -l <"$errf" | tr -d ' ')
    [ "$n" -eq "$len" ] || die "$errf has $n rates for $len sites (the simulator needs one per site)"
    n_pairs=$(awk -v d="$depth" -v L="$len" -v rl="$CUSTOM_SIM_READ_LEN" 'BEGIN { printf "%d", d * L / (2 * rl) }')
    mkdir -p "$dir/fastq"
    tmpd=$(mktemp -d "$dir/fastq/.sim.XXXXXX")
    ln -s "$genome" "$tmpd/$epi.fasta"; ln -s "$errf" "$tmpd/${epi}_err_$beta"
    # the simulator calls rand() without srand (the preprint's reads are not reproducible); seeded here from the
    # unit name, as for ART, by running the unchanged script under srand(seed). It writes
    # <error file>.simulated_<prefix>_read{1,2}.fq next to the error file, i.e. in tmpd
    seed=$(printf '%s' "$prefix" | cksum | awk '{ print $1 % 2147483647 }')
    ( cd "$tmpd" && "$PERL" -e 'srand(shift @ARGV); my $s = shift @ARGV; $0 = $s; do $s; die $@ if $@;' \
        "$seed" "$CUSTOM_SIM_SCRIPT" "$tmpd/$epi.fasta" "$tmpd/${epi}_err_$beta" "${depth}x_cov" \
        "$CUSTOM_SIM_READ_LEN" "$CUSTOM_SIM_INSERT" "$n_pairs" )
    r1=$(find "$tmpd" -maxdepth 1 -name '*read1.fq' | sed -n 1p); r2=$(find "$tmpd" -maxdepth 1 -name '*read2.fq' | sed -n 1p)
    if [ -z "$r1" ] || [ -z "$r2" ]; then
        die "the simulator wrote no *read1.fq / *read2.fq in $tmpd: $(ls "$tmpd" | tr '\n' ' ')"
    fi
    for f in "$r1" "$r2"; do
        n=$(( $(wc -l <"$f") / 4 ))
        [ "$n" -eq "$n_pairs" ] || die "$(basename "$f"): expected $n_pairs reads, found $n"
    done
    echo "simulator wrote $(basename "$r1"), $(basename "$r2"): $n_pairs pairs each"
    # the simulator ends the mates' names in _1 / _2, which Picard's FastqToSam rejects as different names; drop the
    # suffix, as the preprint did (scripts/legacy/step1_gisaid_to_fastq.sh: sed 's/_[1-2]$//')
    awk 'NR % 4 == 1 { sub(/_[12]$/, "") } { print }' "$r1" >"$dir/fastq/${prefix}_read1.fq"
    awk 'NR % 4 == 1 { sub(/_[12]$/, "") } { print }' "$r2" >"$dir/fastq/${prefix}_read2.fq"
    cmp -s <(awk 'NR % 4 == 1' "$dir/fastq/${prefix}_read1.fq") <(awk 'NR % 4 == 1' "$dir/fastq/${prefix}_read2.fq") ||
        die "mate names differ after dropping the _1/_2 suffix"
    rm -rf "$tmpd"
    printf 'prefix\tgenome_length\tdepth\tread_pairs\tread_length\tinsert_argument\terror_rate_file\tsimulator\tseed\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$prefix" "$len" "$depth" "$n_pairs" "$CUSTOM_SIM_READ_LEN" "$CUSTOM_SIM_INSERT" "$errf" "$CUSTOM_SIM_SCRIPT" "$seed" \
        >"$dir/fastq/$prefix.sim_params.tsv"
}

custom_assemble_units() {
    [ -f "$OUT/sim_custom/units.tsv" ] || die "run custom-sim-link first"
    awk -F'\t' 'NR > 1 && ($5 == "needs_assembly" || $5 == "reassembled" || $5 == "new_needs_assembly" ||
                         $5 == "new_assembled") { print $4 }' "$OUT/sim_custom/units.tsv"
}

# custom_reads PREFIX N: read file N (1, 2) of a custom-simulation unit: under OUT (depths added in the revision)
# if there, else the preprint's
custom_reads() {
    local epi=${1%%_err_*}
    if [ -s "$(custom_dir "$epi")/fastq/${1}_read$2.fq" ]; then echo "$(custom_dir "$epi")/fastq/${1}_read$2.fq"
    else echo "$SIM_ORIG/${epi}_files/fastq/${1}_read$2.fq"; fi
}

custom_assemble_unit() {
    local prefix=$1 epi dir runs ubam
    epi=${prefix%%_err_*}; dir=$(custom_dir "$epi"); runs="$OUT/sim_custom/runs"
    fastq_to_ubam "$runs/${prefix}_ubam" "$prefix" ILLUMINA "$(custom_reads "$prefix" 1)" "$(custom_reads "$prefix" 2)"
    ubam=$(one_file "$runs/${prefix}_ubam/out/unmapped_bam" "*.bam")
    # shellcheck disable=SC2086
    run_miniwdl "$runs/${prefix}_assembly" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" $SIM_ASSEMBLY_ARGS
    collect_assembly "$runs/${prefix}_assembly" "$dir" "$prefix" pileup
    build_msa "$dir/${prefix}_gt_ref_msa.fasta" "$SIM_ORIG/${epi}_files/$epi.fasta" "$dir/$prefix.fasta"
    echo "called bases: $(n_called_bases "$dir/$prefix.fasta")"
    cleanup_rundirs "$runs/${prefix}_ubam" "$runs/${prefix}_assembly"
}

# ---------------------------------------------------------------------------
# 3d) Simulations at other min_coverage values (SA only: assembly + indexing MSA; no pileup, priors or calls).
#     Same settings as each dataset's placed assemblies (min_coverage 0) except min_coverage. Output:
#     sim_mincov/<dataset>/mincov<k>/<EPI>_files/<prefix>.fasta, _gt_ref_msa.fasta, _assembly_outputs.json.
#     One unit per read set: one uBAM (an existing one from the dataset's runs/ is reused), then each min_coverage.

SIM_MINCOV_DATASETS="sim_custom sim_art sim_gs"

sim_mincov_units() {
    local only="${*:-$SIM_MINCOV_DATASETS}" ds prefix
    for ds in $only; do
        in_list "$ds" "$SIM_MINCOV_DATASETS" || die "unknown dataset: $ds (choose from: $SIM_MINCOV_DATASETS)"
        case "$ds" in
            sim_custom)
                [ -f "$OUT/sim_custom/units.tsv" ] || die "run custom-sim-link first"
                awk -F'\t' 'NR > 1 && $5 != "no_assembly_no_reads" && $5 != "new_no_reads" &&
                             $5 != "new_needs_assembly" { print $4 }' "$OUT/sim_custom/units.tsv" ;;
            sim_art) sim_units | while IFS= read -r prefix; do
                         if [ -e "$STATE/sim-art-assemble/$prefix.done" ]; then echo "$prefix"; fi; done ;;
            sim_gs)  gs_units | while IFS= read -r prefix; do
                         if [ -e "$STATE/sim-gs-assemble/$prefix.done" ]; then echo "$prefix"; fi; done ;;
        esac | while IFS= read -r prefix; do echo "${ds}__$prefix"; done
    done
}

# with_min_coverage ARGS K: ARGS with min_coverage set to K
with_min_coverage() {
    case " $1 " in
        *" min_coverage="*) echo "$1" | sed -E "s/(^| )min_coverage=[0-9]+/\1min_coverage=$2/" ;;
        *) echo "$1 min_coverage=$2" ;;
    esac
}

# sim_unit_inputs DS PREFIX: sets the caller's fq1, fq2 and args (assembly settings) for a simulated unit
sim_unit_inputs() {
    local epi=${2%%_err_*}
    case "$1" in
        sim_custom) fq1=$(custom_reads "$2" 1); fq2=$(custom_reads "$2" 2)
                    args=$SIM_ASSEMBLY_ARGS ;;
        sim_art)    fq1="$OUT/sim_art/${epi}_files/fastq/${2}_read1.fq"; fq2="$OUT/sim_art/${epi}_files/fastq/${2}_read2.fq"
                    args=$SIM_ASSEMBLY_ARGS ;;
        sim_gs)     fq1="$GS_ROOT/${epi}_files/fastq/${2}_R1.fastq.gz"; fq2="$GS_ROOT/${epi}_files/fastq/${2}_R2.fastq.gz"
                    args="$GS_ASSEMBLY_ARGS trim_coords_bed=$PRIMER_DIR/$GS_PRIMER_BED" ;;
        *) die "not a simulated dataset: $1" ;;
    esac
}

# sim_unit_ubam DS PREFIX RUNS_DIR: sets the caller's ubam (the dataset's own uBAM if kept, else one made from the
# reads in RUNS_DIR) and ubam_dir (the folder made, for clean-up; empty if reused). Needs fq1/fq2 set.
sim_unit_ubam() {
    local old
    old=$(ls "$OUT/$1/runs/${2}_ubam/out/unmapped_bam/"*.bam 2>/dev/null | sed -n 1p || true)
    if [ -n "$old" ] && [ -s "$old" ]; then
        ubam=$old; ubam_dir=""; echo "uBAM reused: $ubam"
    else
        ubam_dir="$3/${1}__${2}_ubam"
        [ -s "$fq1" ] && [ -s "$fq2" ] || die "reads not found: $fq1 / $fq2"
        fastq_to_ubam "$ubam_dir" "$2" ILLUMINA "$fq1" "$fq2"
        ubam=$(one_file "$ubam_dir/out/unmapped_bam" "*.bam")
    fi
}

sim_mincov_unit() {
    local ds=${1%%__*} prefix=${1#*__} epi fq1 fq2 args ubam="" ubam_dir="" mc dest rundir n
    epi=${prefix%%_err_*}
    sim_unit_inputs "$ds" "$prefix"
    for mc in $SIM_MINCOVS; do
        dest="$OUT/sim_mincov/$ds/mincov$mc/${epi}_files"
        # done in an earlier, interrupted run
        if [ -s "$dest/${prefix}_gt_ref_msa.fasta" ] || [ -e "$dest/$prefix.no_called_bases" ]; then continue; fi
        if [ -z "$ubam" ]; then sim_unit_ubam "$ds" "$prefix" "$OUT/sim_mincov/runs"; fi
        rundir="$OUT/sim_mincov/runs/${ds}__${prefix}_mincov$mc"
        # shellcheck disable=SC2046
        run_miniwdl "$rundir" "$WDL_DIR/assemble_refbased.wdl" \
            reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" $(with_min_coverage "$args" "$mc")
        collect_assembly "$rundir" "$dest" "$prefix"
        n=$(n_called_bases "$dest/$prefix.fasta")
        echo "min_coverage $mc: called bases $n"
        if [ "$n" -eq 0 ]; then
            # no site reaches min_coverage: SA calls nothing here, and MAFFT drops the empty record
            echo "min_coverage $mc: no called bases, no MSA (marker $prefix.no_called_bases)"
            : >"$dest/$prefix.no_called_bases"
        else
            build_msa "$dest/${prefix}_gt_ref_msa.fasta" "$SIM_ORIG/${epi}_files/$epi.fasta" "$dest/$prefix.fasta"
        fi
        cleanup_rundirs "$rundir"
    done
    if [ -n "$ubam_dir" ]; then cleanup_rundirs "$ubam_dir"; fi
}

# trim-check: re-run a sample of simulated assemblies that came out empty in sim-mincov, keeping the run folder long
# enough to count A/C/G/T in viral-ngs's consensus before its final trimming step (refined.fasta) and in the final
# assembly. List: TRIM_CHECK_LIST (dataset<TAB>prefix<TAB>min_coverage); if it does not exist, it is drawn from
# dropped_assemblies_check.tsv (check_dropped_assemblies.py): TRIM_CHECK_N per dataset/group and setting with sites
# that have enough reads, 2 per dataset/group and setting without (controls), and TRIM_CHECK_N of the units that are
# empty at min_coverage 2 but not at 3 (mincov_check.tsv). Output: trim_check.tsv. Writes nothing else.
trim_check_list() {
    local list=$1
    [ -s "$OUT/dropped_assemblies_check.tsv" ] || die "run check_dropped_assemblies.py first (no $OUT/dropped_assemblies_check.tsv)"
    "$PYTHON" - "$OUT" "$TRIM_CHECK_N" "$list" <<'PY'
import csv, random, sys
from collections import defaultdict
out, n, path = sys.argv[1], int(sys.argv[2]), sys.argv[3]
rng = random.Random(20261220)
groups = defaultdict(list)
for r in csv.DictReader(open(f"{out}/dropped_assemblies_check.tsv"), delimiter="\t"):
    ds = r["dataset"].split()[0]
    if not ds.startswith("sim_"):
        continue
    enough = r["sites_with_enough_reads"] not in ("", "0")
    groups[(r["dataset"], r["setting"], enough)].append((ds, r["prefix"], r["setting"]))
pick = []
for (d, mc, enough), units in sorted(groups.items()):
    units.sort()
    pick += rng.sample(units, min(len(units), n if enough else 2))
nonmono = []
for r in csv.DictReader(open(f"{out}/mincov_check.tsv"), delimiter="\t"):
    if r["called_mc2"] == "0" and r["called_mc3"] not in ("", "0"):
        nonmono.append((r["dataset"], r["prefix"], "2"))
nonmono.sort()
pick += [u for u in rng.sample(nonmono, min(len(nonmono), n)) if u not in pick]
with open(path, "w") as fh:
    fh.writelines("\t".join(u) + "\n" for u in pick)
print(f"trim-check list: {len(pick)} assemblies -> {path}")
PY
}

trim_check_units() {
    local ds prefix mc
    while IFS=$'\t' read -r ds prefix mc; do
        [ -n "$prefix" ] && echo "${ds}__${prefix}.mincov$mc"
    done <"$TRIM_CHECK_LIST"
}

trim_check_unit() {
    local id=$1 ds prefix mc fq1 fq2 args ubam="" ubam_dir="" rundir refined final n_ref n_fin
    ds=${id%%__*}; prefix=${id#*__}; mc=${prefix##*.mincov}; prefix=${prefix%.mincov*}
    sim_unit_inputs "$ds" "$prefix"
    sim_unit_ubam "$ds" "$prefix" "$OUT/trim_check/runs/mc$mc"   # per setting: two settings of a unit may run at once
    rundir="$OUT/trim_check/runs/$id"
    # shellcheck disable=SC2046
    run_miniwdl "$rundir" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" $(with_min_coverage "$args" "$mc")
    refined=$(find "$rundir" -name refined.fasta | sed -n 1p)   # the refine task's work folder (call name varies)
    final=$(one_file "$rundir/out/assembly_fasta" "*.fasta")
    [ -n "$refined" ] || die "no refined.fasta under $rundir"
    n_ref=$(n_called_bases "$refined"); n_fin=$(n_called_bases "$final")
    echo "min_coverage $mc: A/C/G/T before trimming $n_ref, after $n_fin"
    mkdir -p "$OUT/trim_check/results"
    printf '%s\t%s\t%s\t%s\t%s\n' "$ds" "$prefix" "$mc" "$n_ref" "$n_fin" >"$OUT/trim_check/results/$id.tsv"
    cleanup_rundirs "$rundir"
    if [ -n "$ubam_dir" ]; then cleanup_rundirs "$ubam_dir"; fi
}

# trim-span-test (analysis_requests.md Q5): the units of mincov_check.tsv where a stricter min_coverage gave more
# called sites (sim_custom, sim_gs). Each is re-run at both settings of every increasing step, run folder kept until
# measured. From refined.fasta (before viral-ngs's final trimming step) and the final assembly, per unit and setting:
# called sites, first/last called position, span, ambiguous fraction within the span, the most called sites in any
# 50-base window, final length and called sites. Then the trimming command of the run itself
# (fasta-trim-terminal-ambigs.pl, from the task's command file) is run again on refined.fasta in the task's image,
# as is and with --maxfrac 1.0 (that rule off): if the sequence survives with the rule off, --maxfrac dropped it.
# Output: trim_span_test.tsv under OUT; run folders removed unless KEEP_RUN_DIRS=1.
trim_span_units() {
    "$PYTHON" - "$OUT/mincov_check.tsv" <<'PY'
import csv, sys
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if r["dataset"] not in ("sim_custom", "sim_gs"):
        continue
    c = {k: r.get(f"called_mc{k}", "") for k in (1, 2, 3)}
    keep = set()
    for k in (1, 2):
        if c[k] != "" and c[k + 1] != "" and int(c[k + 1]) > int(c[k]):
            keep |= {k, k + 1}
    for k in sorted(keep):
        print(f"{r['dataset']}__{r['prefix']}.mincov{k}")
PY
}

# trim_span_measure REFINED FINAL: tab-separated measures (see the stage's header)
trim_span_measure() {
    "$PYTHON" - "$1" "$2" <<'PY'
import sys
def seq(p):
    try:
        return "".join(l.strip() for l in open(p) if not l.startswith(">"))
    except FileNotFoundError:
        return ""
ref, fin = seq(sys.argv[1]), seq(sys.argv[2])
called = [i for i, b in enumerate(ref) if b in "ACGTacgt"]
if called:
    first, last = called[0] + 1, called[-1] + 1
    span = last - first + 1
    amb = 1 - len(called) / span
    is_c = [1 if b in "ACGTacgt" else 0 for b in ref]
    w = sum(is_c[:50]); best = w
    for i in range(50, len(is_c)):
        w += is_c[i] - is_c[i - 50]; best = max(best, w)
else:
    first = last = span = best = 0; amb = 1.0
fc = sum(b in "ACGTacgt" for b in fin)
print("\t".join(map(str, [len(ref), len(called), first, last, span, f"{amb:.3f}", best, len(fin), fc])), end="")
PY
}

# trim_span_retrim CALL_DIR MAXFRAC: A/C/G/T after re-running the task's own trimming command on refined.fasta in the
# task's image, with --maxfrac set to MAXFRAC ("" = as run); "NA" if the command or image cannot be found
trim_span_retrim() {
    local calldir=$1 mf=$2 img cmd out
    img=$(grep -ho 'docker image :: tag: "[^"]*"' "$calldir"/*.log 2>/dev/null | sed -n '1s/.*tag: "\(.*\)"/\1/p')
    cmd=$(grep -ho 'fasta-trim-terminal-ambigs.pl[^|>;&]*' "$calldir/command" 2>/dev/null | sed -n 1p)
    if [ -z "$img" ] || [ -z "$cmd" ]; then echo NA; return; fi
    [ -n "$mf" ] && cmd=$(echo "$cmd" | sed -E "s/--maxfrac[ =][0-9.]+/--maxfrac $mf/")
    out=$(docker run --rm -v "$calldir:/mnt/miniwdl_task_container" -w /mnt/miniwdl_task_container/work "$img" \
          bash -c "$cmd" 2>/dev/null) || { echo NA; return; }
    printf '%s\n' "$out" | grep -v '^>' | tr -cd 'ACGTacgt' | wc -c | tr -d ' '
}

trim_span_unit() {
    local id=$1 ds prefix mc fq1 fq2 args ubam="" ubam_dir="" rundir refined final calldir m asis off
    ds=${id%%__*}; prefix=${id#*__}; mc=${prefix##*.mincov}; prefix=${prefix%.mincov*}
    sim_unit_inputs "$ds" "$prefix"
    sim_unit_ubam "$ds" "$prefix" "$OUT/trim_span_test/runs/mc$mc"   # per setting: both settings of a unit run at once
    rundir="$OUT/trim_span_test/runs/$id"
    # shellcheck disable=SC2046
    run_miniwdl "$rundir" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" $(with_min_coverage "$args" "$mc")
    refined=$(find "$rundir" -name refined.fasta | sed -n 1p)
    [ -n "$refined" ] || die "no refined.fasta under $rundir"
    final=$(one_file "$rundir/out/assembly_fasta" "*.fasta")
    calldir=$(dirname "$(dirname "$refined")")
    m=$(trim_span_measure "$refined" "$final")
    asis=$(trim_span_retrim "$calldir" ""); off=$(trim_span_retrim "$calldir" 1.0)
    echo "min_coverage $mc: length, called, first, last, span, ambiguous in span, best 50-window, final length, final called = $(echo "$m" | tr '\t' ' '); re-trim as run $asis, with --maxfrac 1.0 $off"
    mkdir -p "$OUT/trim_span_test/results"
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ds" "$prefix" "$mc" "$m" "$asis" "$off" >"$OUT/trim_span_test/results/$id.tsv"
    cleanup_rundirs "$rundir"
    if [ -n "$ubam_dir" ]; then cleanup_rundirs "$ubam_dir"; fi
}

stage_trim_span_test() {
    local rc=0 t
    [ -s "$OUT/mincov_check.tsv" ] || die "no $OUT/mincov_check.tsv: run mincov-check first"
    run_units trim-span-test trim_span_unit < <(trim_span_units) || rc=$?
    t=$(printf '\t')
    {
        printf 'dataset\tprefix\tmin_coverage\tlength\tcalled\tfirst_called\tlast_called\tspan\tambig_frac_in_span'
        printf '\tmax_called_in_50\tlen_after_trim\tcalled_after_trim\tretrim_as_run\tretrim_maxfrac_off\n'
        cat "$OUT"/trim_span_test/results/*.tsv 2>/dev/null || true
    } >"$OUT/trim_span_test.tsv"
    "$PYTHON" - "$OUT/trim_span_test.tsv" <<'PY'
import csv, sys
from collections import defaultdict
u = defaultdict(dict)
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    u[(r["dataset"], r["prefix"])][int(r["min_coverage"])] = r
summ = defaultdict(lambda: defaultdict(int))
for (ds, p), d in sorted(u.items()):
    for k in (1, 2):
        if k not in d or k + 1 not in d:
            continue
        lo, hi = d[k], d[k + 1]
        if int(hi["called_after_trim"]) <= int(lo["called_after_trim"]):
            continue
        s = summ[ds]; s["steps"] += 1
        # before trimming the stricter setting should never call more sites
        if int(hi["called"]) <= int(lo["called"]):
            s["monotone before trimming"] += 1
        if lo["called_after_trim"] == "0":
            s["empty at the lower setting"] += 1
            if float(lo["ambig_frac_in_span"]) > 0.9 and float(hi["ambig_frac_in_span"]) <= 0.9:
                s["ambiguous in span >0.9 at lower, <=0.9 at higher"] += 1
            if lo["retrim_maxfrac_off"] not in ("NA", "0"):
                s["kept at the lower setting with --maxfrac off"] += 1
            if lo["retrim_as_run"] == "0":
                s["re-trim as run reproduces the empty result"] += 1
        else:
            s["lower setting not empty"] += 1
            if int(hi["len_after_trim"]) > int(lo["len_after_trim"]):
                s["  of these, trimmed sequence longer at the higher setting"] += 1
for ds, s in summ.items():
    print(f"{ds}: {s.pop('steps')} increasing steps")
    for k, v in s.items():
        print(f"   {k}: {v}")
PY
    echo "  $OUT/trim_span_test.tsv"
    return "$rc"
}

# aligner-test (R1.21): why the custom simulation is aligned with bwa. The custom simulator writes read 2 from the
# same strand as read 1 (forward-forward pairs), and viral-ngs keeps only reads mapped in a proper pair
# (viral-pipelines issue #509). For a seeded sample of genomes, at ALIGNER_TEST_DEPTHS, for the custom simulation
# (beta 0.001 and 0.007), ART and GENOMICON-Seq:
#   A) direct alignments to REF_FASTA: bwa mem and minimap2 -ax sr, each with the mates as given ("asis") and with
#      read 2 reverse-complemented ("rc2"); per run: reads, mapped, proper pairs (flag 0x2), pairs with both mates
#      mapped, and of those on the same strand. Mate names are normalised (trailing _1/_2 or /1 /2 dropped).
#   B) assemble_refbased at ALIGNER_TEST_PIPE_DEPTH for the custom simulation (beta 0.001), the dataset's settings
#      with aligner=bwa, aligner=minimap2, and aligner=minimap2 on the rc2 reads: reads aligned, called length.
# Output: aligner_test.tsv (A) and aligner_test_pipeline.tsv (B) under OUT; work files under aligner_test/ (removed
# per unit unless KEEP_RUN_DIRS=1). BWA, MINIMAP2 and SAMTOOLS must run on the host (or set them to wrappers).
aligner_test_genomes() {
    "$PYTHON" -c 'import random, sys
g = sorted(l.split(",")[0] for l in open(sys.argv[1]) if l.startswith("EPI_ISL_"))
print("\n".join(sorted(random.Random(20261222).sample(g, min(len(g), int(sys.argv[2]))))))' "$SIM_GENOMES" "$ALIGNER_TEST_N"
}

aligner_test_units() {
    local epi d
    aligner_test_genomes | while IFS= read -r epi; do
        for d in $ALIGNER_TEST_DEPTHS; do
            echo "sim_custom__${epi}_err_beta0.001.simulated_${d}x_cov"
            echo "sim_custom__${epi}_err_beta0.007.simulated_${d}x_cov"
            echo "sim_art__$(sim_prefix "$epi" "$d")"
            echo "sim_gs__$(gs_prefix "$epi" "$d")"
        done
        echo "pipe__${epi}_err_beta0.001.simulated_${ALIGNER_TEST_PIPE_DEPTH}x_cov"
    done
}

# aligner_test_reads IN OUT [rc]: FASTQ (plain or .gz) with trailing _1/_2 or /1 /2 dropped from read names; with
# rc, each read reverse-complemented (quality reversed)
aligner_test_reads() {
    local cat=cat
    case "$1" in *.gz) cat="gzip -dc" ;; esac
    $cat "$1" | awk -v rc="${3:-}" '
        BEGIN { c["A"]="T"; c["C"]="G"; c["G"]="C"; c["T"]="A"; c["N"]="N"; c["a"]="t"; c["c"]="g"; c["g"]="c"; c["t"]="a"; c["n"]="n" }
        NR % 4 == 1 { sub(/(_[12]|\/[12])$/, ""); print; next }
        rc != "" && (NR % 4 == 2 || NR % 4 == 0) {
            o = ""; for (i = length($0); i > 0; i--) { b = substr($0, i, 1); o = o ((NR % 4 == 2) ? ((b in c) ? c[b] : "N") : b) }
            print o; next }
        { print }' >"$2"
}

# aligner_test_counts SAM: reads, mapped, proper, pairs both mapped, same-strand pairs (primary alignments only)
aligner_test_counts() {
    # flag bits by arithmetic (mawk has no and())
    "$SAMTOOLS" view -F 0x900 "$1" | awk -F'\t' '
        function bit(f, v) { return int(f / v) % 2 }
        { f = $2; n++; if (!bit(f, 4)) m++; if (bit(f, 2)) p++
          if (bit(f, 64) && !bit(f, 4) && !bit(f, 8)) { b++; if (bit(f, 16) == bit(f, 32)) ss++ } }
        END { printf "%d\t%d\t%d\t%d\t%d", n, m, p, b, ss }'
}

aligner_test_unit() {
    local id=$1 ds prefix depth work fq1 fq2 args ref r1 r2 r2rc orient aln sam row ubam rundir rd n called
    ds=${id%%__*}; prefix=${id#*__}; depth=${prefix##*.simulated_}; depth=${depth%x_cov}
    work="$OUT/aligner_test/$id"; ref="$OUT/aligner_test/ref/ref.fasta"
    rm -rf "$work"; mkdir -p "$work" "$OUT/aligner_test/results"
    if [ "$ds" = pipe ]; then
        sim_unit_inputs sim_custom "$prefix"
        aligner_test_reads "$fq1" "$work/r1.fq"; aligner_test_reads "$fq2" "$work/r2.fq"; aligner_test_reads "$fq2" "$work/r2rc.fq" rc
        : >"$work/rows.tsv"
        for aln in bwa minimap2 minimap2_rc2; do
            r2="$work/r2.fq"; [ "$aln" = minimap2_rc2 ] && r2="$work/r2rc.fq"
            fastq_to_ubam "$work/${aln}_ubam" "$prefix" ILLUMINA "$work/r1.fq" "$r2"
            ubam=$(one_file "$work/${aln}_ubam/out/unmapped_bam" "*.bam")
            rundir="$work/${aln}_assembly"
            # shellcheck disable=SC2046
            run_miniwdl "$rundir" "$WDL_DIR/assemble_refbased.wdl" reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" \
                $(echo "$args" | sed -E 's/(^| )aligner=[^ ]+//') aligner="${aln%_rc2}"
            rd=$("$PYTHON" -c 'import json, sys; d = json.load(open(sys.argv[1])); print(d.get("assemble_refbased.align_to_ref_merged_reads_aligned", ""))' "$rundir/outputs.json")
            called=$(n_called_bases "$(one_file "$rundir/out/assembly_fasta" "*.fasta")")
            n=$(( $(wc -l <"$work/r1.fq") / 4 * 2 ))
            echo "$aln: reads $n, reads aligned $rd, called bases $called"
            printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$prefix" "$depth" "$aln" "$n" "$rd" "$called" >>"$work/rows.tsv"
        done
        mv "$work/rows.tsv" "$OUT/aligner_test/results/$id.pipe.tsv"
    else
        sim_unit_inputs "$ds" "$prefix"
        [ -s "$fq1" ] && [ -s "$fq2" ] || die "reads not found: $fq1 / $fq2"
        aligner_test_reads "$fq1" "$work/r1.fq"; aligner_test_reads "$fq2" "$work/r2.fq"; aligner_test_reads "$fq2" "$work/r2rc.fq" rc
        : >"$work/rows.tsv"
        for orient in asis rc2; do
            r2="$work/r2.fq"; [ "$orient" = rc2 ] && r2="$work/r2rc.fq"
            for aln in bwa minimap2; do
                sam="$work/$aln.$orient.sam"
                if [ "$aln" = bwa ]; then "$BWA" mem -t 2 "$ref" "$work/r1.fq" "$r2" >"$sam" 2>"$work/$aln.$orient.log"
                else "$MINIMAP2" -ax sr -t 2 "$ref" "$work/r1.fq" "$r2" >"$sam" 2>"$work/$aln.$orient.log"; fi
                row=$(aligner_test_counts "$sam")
                echo "$aln $orient: reads, mapped, proper, pairs both mapped, same strand = $(echo "$row" | tr '\t' ' ')"
                printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ds" "$prefix" "$depth" "$aln" "$orient" "$row" >>"$work/rows.tsv"
            done
        done
        mv "$work/rows.tsv" "$OUT/aligner_test/results/$id.tsv"
    fi
    cleanup_rundirs "$work"
}

stage_aligner_test() {
    local rc=0 t
    mkdir -p "$OUT/aligner_test/ref"
    if [ ! -s "$OUT/aligner_test/ref/ref.fasta.bwt" ]; then
        cp "$REF_FASTA" "$OUT/aligner_test/ref/ref.fasta"
        "$BWA" index "$OUT/aligner_test/ref/ref.fasta" 2>"$OUT/aligner_test/ref/bwa_index.log"
    fi
    run_units aligner-test aligner_test_unit < <(aligner_test_units) || rc=$?
    t=$(printf '\t')
    {
        printf 'dataset\tprefix\tdepth\taligner\tread2\treads\tmapped\tproper_pairs_reads\tpairs_both_mapped\tpairs_same_strand\n'
        cat "$OUT"/aligner_test/results/*__*.tsv 2>/dev/null | grep -v "^$" | awk -F"$t" 'NF == 10' || true
    } >"$OUT/aligner_test.tsv"
    {
        printf 'prefix\tdepth\trun\treads\treads_aligned\tcalled_bases\n'
        cat "$OUT"/aligner_test/results/*.pipe.tsv 2>/dev/null || true
    } >"$OUT/aligner_test_pipeline.tsv"
    awk -F"$t" 'NR > 1 { k = $1 " " $3 "x " $4 " " $5; ds = $1; if ($2 ~ /beta0.001/) k = "sim_custom b0.001 " $3 "x " $4 " " $5
                         if ($2 ~ /beta0.007/) k = "sim_custom b0.007 " $3 "x " $4 " " $5
                         n[k]++; r[k] += $6; m[k] += $7; p[k] += $8; b[k] += $9; s[k] += $10 }
        END { for (k in n) printf "%-34s %d units: mapped %5.1f%%  proper %5.1f%%  same-strand pairs %5.1f%%\n", k, n[k],
              100 * m[k] / r[k], 100 * p[k] / r[k], b[k] ? 100 * s[k] / b[k] : 0 }' "$OUT/aligner_test.tsv" | sort
    awk -F"$t" 'NR > 1 { n[$3]++; r[$3] += $4; a[$3] += $5; c[$3] += $6 }
        END { for (k in n) printf "pipeline %-13s %d units: reads aligned %5.1f%%, mean called bases %d\n", k, n[k], 100 * a[k] / r[k], c[k] / n[k] }' \
        "$OUT/aligner_test_pipeline.tsv" | sort
    echo "  $OUT/aligner_test.tsv"; echo "  $OUT/aligner_test_pipeline.tsv"
    return "$rc"
}

stage_trim_check() {
    : "${TRIM_CHECK_LIST:=$OUT/trim_check_list.tsv}"
    if [ ! -s "$TRIM_CHECK_LIST" ]; then trim_check_list "$TRIM_CHECK_LIST"; fi
    local rc=0
    run_units trim-check trim_check_unit < <(trim_check_units) || rc=$?
    {
        printf 'dataset\tprefix\tmin_coverage\tacgt_before_trimming\tacgt_final\n'
        cat "$OUT"/trim_check/results/*.tsv 2>/dev/null || true
    } >"$OUT/trim_check.tsv"
    awk -F'\t' 'NR > 1 { k = $1 " min_coverage " $3; n[k]++
                         if ($4 > 0 && $5 == 0) t[k]++; else if ($4 == 0) z[k]++; else o[k]++ }
                END { for (k in n) printf "trim-check %s: %d re-run, %d removed by trimming, %d nothing called, %d not empty\n", k, n[k], t[k], z[k], o[k] }' \
        "$OUT/trim_check.tsv" | sort
    echo "  $OUT/trim_check.tsv"
    return "$rc"
}

# mincov-check: per unit, called bases (A/C/G/T) at each min_coverage; they should never increase with min_coverage.
# Real: min_coverage 3 = real_current, 0-2 = real_mincov. Simulated: 0 = the dataset's placed assembly, 1-3 = sim_mincov.
# ONT (ARTIC minimum depth): 3 = real_ont, 1-2 = ont_mincov.
stage_mincov_check() {
    local out="$OUT/mincov_check.tsv"
    "$PYTHON" - "$OUT" "$out" <<'PY'
import glob, os, re, sys
from collections import Counter
out_root, out = sys.argv[1], sys.argv[2]
def called(path):
    try:
        return sum(len(re.findall(r"[ACGTacgt]", l)) for l in open(path) if not l.startswith(">"))
    except OSError:
        return None
units = {}   # (dataset, prefix) -> {mc: called}
for f in glob.glob(f"{out_root}/real_current/*_files/*_sub*.fasta"):
    p = os.path.basename(f)[:-6]
    if re.search(r"_sub[0-9.]+$", p):
        units.setdefault(("real", p), {})[3] = called(f)
for f in glob.glob(f"{out_root}/real_mincov/mincov*/*_files/*_sub*.fasta"):
    if f.endswith("_msa.fasta"):
        continue
    p = os.path.basename(f)[:-6]; mc = int(f.split("/mincov")[-1].split("/")[0])
    if ("real", p) in units:
        units[("real", p)][mc] = called(f)
for f in glob.glob(f"{out_root}/real_ont/*_files/*_sub*.fasta"):
    p = os.path.basename(f)[:-6]
    if re.search(r"_sub[0-9.]+$", p):
        units.setdefault(("ont", p), {})[3] = called(f)
for f in glob.glob(f"{out_root}/ont_mincov/mincov*/*_files/*_sub*.fasta"):
    if f.endswith("_msa.fasta"):
        continue
    p = os.path.basename(f)[:-6]; mc = int(f.split("/mincov")[-1].split("/")[0])
    if ("ont", p) in units:
        units[("ont", p)][mc] = called(f)
for ds in ("sim_custom", "sim_art", "sim_gs"):
    for f in glob.glob(f"{out_root}/sim_mincov/{ds}/mincov*/*_files/*.fasta"):
        if f.endswith("_msa.fasta"):
            continue
        p = os.path.basename(f)[:-6]; mc = int(f.split("/mincov")[-1].split("/")[0])
        d = units.setdefault((ds, p), {})
        d[mc] = called(f)
        if 0 not in d:
            d[0] = called(f"{out_root}/{ds}/{p.split('_err_')[0]}_files/{p}.fasta")
rows, bad, complete = [], Counter(), Counter()
for (ds, p), d in sorted(units.items()):
    vals = [d.get(k) for k in range(4)]
    have = [v for v in vals if v is not None]
    mono = all(a >= b for a, b in zip([v for v in vals if v is not None], have[1:]))
    full = all(d.get(k) is not None for k in ((1, 2, 3) if ds == "ont" else range(4)))   # ONT: no 0 in ARTIC
    complete[ds] += full
    if not mono:
        bad[ds] += 1
    rows.append([ds, p] + ["" if v is None else str(v) for v in vals] + ["yes" if mono else "NO", "yes" if full else "no"])
with open(out, "w") as fh:
    fh.write("dataset\tprefix\tcalled_mc0\tcalled_mc1\tcalled_mc2\tcalled_mc3\tnon_increasing\tall_settings\n")
    fh.writelines("\t".join(r) + "\n" for r in rows)
for ds in ("real", "ont", "sim_custom", "sim_art", "sim_gs"):
    n = sum(1 for r in rows if r[0] == ds)
    print(f"mincov-check {ds}: {n} units, {complete[ds]} with every min_coverage value, "
          f"{bad[ds]} where called sites increase with min_coverage")
print(f"  {out}")
PY
}

# ---------------------------------------------------------------------------
# 5) tronko hand-off

TRONKO_DATASETS="real_resub sim_art sim_gs real_ont real_illumina_paired sim_custom"

# assemblies that get tronko priors: <prefix><TAB><unit folder>; only the datasets in $1 (default: all)
placement_candidates() {
    local only=${1:-$TRONKO_DATASETS} prefix id d epi depth dir run
    if in_list real_resub "$only"; then resub_runs | while IFS= read -r run; do
        for d in $REAL_SUB_DEPTHS; do
            if [ -e "$STATE/real-resub-assemble/${run}_sub$d.mincov3.done" ]; then
                printf '%s\t%s\n' "${run}_sub$d" "$OUT/real_resub/${run}_files"
            fi
        done
    done; fi
    if [ -n "${SIM_GENOMES:-}" ] && in_list sim_art "$only"; then
        sim_units | while IFS= read -r prefix; do
            sim_parse "$prefix"
            if [ -e "$STATE/sim-art-assemble/$prefix.done" ]; then printf '%s\t%s\n' "$prefix" "$dir"; fi
        done
    fi
    if [ -n "${SIM_GENOMES:-}" ] && in_list sim_gs "$only"; then
        gs_units | while IFS= read -r prefix; do
            gs_parse "$prefix"
            if [ -e "$STATE/sim-gs-assemble/$prefix.done" ]; then printf '%s\t%s\n' "$prefix" "$dir"; fi
        done
    fi
    if [ -f "$OUT/sim_custom/units.tsv" ] && in_list sim_custom "$only"; then
        # units with an assembly (preprint or re-assembled) and no prior
        awk -F'\t' 'NR > 1 { print $1 "\t" $4 }' "$OUT/sim_custom/units.tsv" | while IFS="$(printf '\t')" read -r epi prefix; do
            dir=$(custom_dir "$epi")
            depth=${prefix##*.simulated_}; depth=${depth%x_cov}
            in_list "$depth" "$CUSTOM_PLACE_DEPTHS" || continue
            [ -s "$dir/$prefix.fasta" ] || continue
            # assembled in the revision (not a link to the preprint): only once the unit finished (indexing MSA made)
            if [ ! -L "$dir/$prefix.fasta" ] && [ ! -s "$dir/${prefix}_gt_ref_msa.fasta" ]; then continue; fi
            if [ -e "$dir/tronko_PP/$prefix.PP.txt" ] || [ -e "$dir/tronko_PP/raw/$prefix.PP.txt" ]; then continue; fi
            printf '%s\t%s\n' "$prefix" "$dir"
        done
    fi
    if [ -n "${ONT_SHEET:-}" ] && [ -f "${ONT_SHEET:-}" ] && in_list real_ont "$only"; then
        ont_labels | while IFS= read -r run; do
            dir=$(ont_dir "$run")
            if [ -e "$STATE/ont-full/$run.done" ]; then printf '%s\t%s\n' "$run" "$dir"; fi
            for d in $ONT_SUB_DEPTHS; do
                if [ -e "$STATE/ont-subsample/${run}_sub$d.done" ]; then printf '%s\t%s\n' "${run}_sub$d" "$dir"; fi
            done
        done
    fi
    if [ -n "${ONT_SHEET:-}" ] && [ -f "${ONT_SHEET:-}" ] && in_list real_illumina_paired "$only"; then
        paired_labels | while IFS="$(printf '\t')" read -r id run; do
            dir=$(pil_dir "$run")
            if [ -e "$STATE/paired-illumina-full/$run.done" ]; then printf '%s\t%s\n' "$run" "$dir"; fi
            for d in $ONT_SUB_DEPTHS; do
                if [ -e "$STATE/paired-illumina-subsample/${run}_sub$d.done" ]; then printf '%s\t%s\n' "${run}_sub$d" "$dir"; fi
            done
        done
    fi
}

# folder of a placed prefix, from the batch manifests
manifest_dir() {
    # awk reads the files itself: "cat | awk '... exit'" kills cat with SIGPIPE once the manifests pass the pipe
    # buffer, and under pipefail + set -e that ends the stage without a message
    awk -F'\t' -v p="$1" '$1 == p { print $2; exit }' "$OUT"/tronko_batches/*.tsv 2>/dev/null || true
}

# tronko-batch [NAME [DATASET...]]: DATASETs from $TRONKO_DATASETS (default: all of them)
stage_tronko_batch() {
    local name=${1:-batch_$(date +%Y%m%d_%H%M%S)}; shift || true
    local only="${*:-$TRONKO_DATASETS}" ds
    for ds in $only; do in_list "$ds" "$TRONKO_DATASETS" || die "unknown dataset: $ds (choose from: $TRONKO_DATASETS)"; done
    local bdir="$OUT/tronko_batches" prefix dir n_new=0 n_placed=0 n_pending=0 n_empty=0 seq
    mkdir -p "$bdir"
    [ ! -e "$bdir/$name.fasta" ] || die "$bdir/$name.fasta exists; choose another name"
    : >"$bdir/$name.fasta.tmp"; : >"$bdir/$name.tsv.tmp"; : >"$bdir/$name.no_bases.txt"
    while IFS="$(printf '\t')" read -r prefix dir; do
        if [ -e "$dir/tronko_PP/raw/$prefix.PP.txt" ]; then n_placed=$((n_placed + 1)); continue; fi
        if [ -n "$(manifest_dir "$prefix")" ]; then n_pending=$((n_pending + 1)); continue; fi
        if [ "$(n_called_bases "$dir/$prefix.fasta")" -eq 0 ]; then
            echo "$prefix" >>"$bdir/$name.no_bases.txt"; n_empty=$((n_empty + 1)); continue
        fi
        seq=$("$SEQTK" seq "$dir/$prefix.fasta" | awk 'NR == 2')
        printf '>%s\n%s\n' "$prefix" "$seq" >>"$bdir/$name.fasta.tmp"
        printf '%s\t%s\n' "$prefix" "$dir" >>"$bdir/$name.tsv.tmp"
        n_new=$((n_new + 1))
    done < <(placement_candidates "$only")
    if [ "$n_new" -eq 0 ]; then
        rm -f "$bdir/$name.fasta.tmp" "$bdir/$name.tsv.tmp"
        log "nothing new to place (already placed: $n_placed, in an earlier batch without priors yet: $n_pending, no called bases: $n_empty)"
        return 0
    fi
    mv "$bdir/$name.tsv.tmp" "$bdir/$name.tsv"
    mv "$bdir/$name.fasta.tmp" "$bdir/$name.fasta"
    log "wrote $bdir/$name.fasta: $n_new assemblies (skipped: $n_placed already placed, $n_pending in an earlier batch, $n_empty with no called bases, listed in $name.no_bases.txt)"
    log "next: run tronko-assign and print-PP on Bridges-2 (data dir notes/tronko_jobs/), copy the <prefix>.PP.txt files back, then: $0 tronko-import <folder>"
}

# print-PP output of the 2023-08-14 database: one line per position of its reference (Wuhan-Hu-1 MN908947.3
# without the 12-base poly-A tail), four tab-separated probabilities (A C G T), no header. All 2691 preprint
# prior files have 29891 lines; another count means another database or reference, and positions would not line up.
: "${TRONKO_PP_ROWS:=29891}"

# pp_file_problem FILE: empty if FILE is a raw print-PP file of TRONKO_PP_ROWS lines of four probabilities
# (numbers in [0, 1]), else what is wrong. A tronko build can write "-1 -1 -1 -1" at sites where every leaf under
# the placement node has a gap or N (tronko team, 2026-12-15); the preprint's priors never had such rows, and the
# caller and error_estimate would read them as probabilities, so these files are refused.
pp_file_problem() {
    awk -F'\t' -v want="$TRONKO_PP_ROWS" '
        NF != 4 { bad++; if (!first) first = NR; next }
        {
            ok = 1
            for (i = 1; i <= 4; i++) if ($i !~ /^[0-9.eE+-]+$/) ok = 0
            if (!ok) { bad++; if (!first) first = NR; next }
            neg = 0; big = 0
            for (i = 1; i <= 4; i++) { if ($i + 0 < 0) neg = 1; if ($i + 0 > 1) big = 1 }
            if (neg) { n_neg++; if (!first_neg) first_neg = NR; if ($1 == -1 && $2 == -1 && $3 == -1 && $4 == -1) n_m1++ }
            if (big) { n_big++; if (!first_big) first_big = NR }
        }
        END {
            if (NR != want) { printf "%d lines, expected %d", NR, want; exit }
            sep = ""
            if (bad) { printf "%s%d lines that are not 4 tab-separated numbers (first: line %d)", sep, bad, first; sep = "; " }
            if (n_neg) { printf "%s%d lines with negative values (%d of them -1 -1 -1 -1; first: line %d)", sep, n_neg, n_m1, first_neg; sep = "; " }
            if (n_big) { printf "%s%d lines with values above 1 (first: line %d)", sep, n_big, first_big }
        }' "$1"
}

stage_tronko_import() {
    local src=${1:-} f prefix dir dest problem n_new=0 n_same=0 n_unknown=0 n_conflict=0 n_bad=0
    [ -n "$src" ] && [ -d "$src" ] || die "usage: $0 tronko-import <folder with <prefix>.PP.txt files>"
    for f in "$src"/*.PP.txt; do
        [ -e "$f" ] || continue
        prefix=$(basename "$f" .PP.txt)
        dir=$(manifest_dir "$prefix")
        if [ -z "$dir" ]; then echo "not in any batch: $prefix" >&2; n_unknown=$((n_unknown + 1)); continue; fi
        problem=$(pp_file_problem "$f")
        if [ -n "$problem" ]; then echo "not imported, $f: $problem" >&2; n_bad=$((n_bad + 1)); continue; fi
        dest="$dir/tronko_PP/raw/$prefix.PP.txt"
        if [ -e "$dest" ]; then
            if cmp -s "$f" "$dest"; then n_same=$((n_same + 1)); else echo "differs from the imported copy, not replaced: $dest" >&2; n_conflict=$((n_conflict + 1)); fi
            continue
        fi
        mkdir -p "$dir/tronko_PP/raw"
        copy_to "$f" "$dest"
        n_new=$((n_new + 1))
    done
    log "imported $n_new; already there $n_same; not in a batch $n_unknown; conflicting $n_conflict; wrong format or length $n_bad"
    [ "$n_bad" -eq 0 ] || log "not imported: another length means another database or reference; negative values (-1 rows) mean a tronko build that marks sites with no data under the placement node: ask for files without them"
}

# ---------------------------------------------------------------------------
# 6) Calling: format priors, error_estimate, phylobc call

# Datasets whose units get calls: each unit folder is $OUT/<dataset>/<sample>_files, <sample> = the prefix up to
# "_err_" or "_sub". real_current and sim_custom (links to the preprint inputs, gaps filled) give the revision's
# re-calls of the preprint data; real_resub is covered by real_current.
CALL_DATASETS="real_current sim_custom sim_art sim_gs real_ont real_illumina_paired"

unit_dir() {   # unit_dir DATASET PREFIX
    local sid=${2%%_err_*}; sid=${sid%%_sub*}
    echo "$OUT/$1/${sid}_files"
}

# dataset prefixes that could have calls (have a pileup)
dataset_prefixes() {
    local ds=$1 d
    case "$ds" in
        real_current)
            real_runs | while IFS= read -r run; do
                echo "$run"; for d in $REAL_SUB_DEPTHS; do echo "${run}_sub$d"; done
            done ;;
        sim_custom) awk -F'\t' 'NR > 1 { print $4 }' "$OUT/sim_custom/units.tsv" 2>/dev/null ;;
        *) for f in "$OUT/$ds"/*_files/*_piledup.txt; do [ -e "$f" ] && basename "$f" _piledup.txt; done ;;
    esac
}

# call units: DATASET__PREFIX for every prefix with a pileup, an indexing MSA and a prior (raw or formatted)
call_units() {
    local only="${*:-$CALL_DATASETS}" ds prefix dir
    for ds in $only; do
        in_list "$ds" "$CALL_DATASETS" || die "unknown dataset: $ds (choose from: $CALL_DATASETS)"
        dataset_prefixes "$ds" | while IFS= read -r prefix; do
            dir=$(unit_dir "$ds" "$prefix")
            [ -s "$dir/${prefix}_piledup.txt" ] || continue
            [ -e "$dir/${prefix}_gt_ref_msa.fasta" ] || [ -e "$dir/${prefix}_pwise_msa.fasta" ] || continue
            if [ -e "$dir/tronko_PP/raw/$prefix.PP.txt" ] || [ -e "$dir/tronko_PP/$prefix.PP.txt" ]; then echo "${ds}__$prefix"; fi
        done
    done
}

call_unit() {
    local ds=${1%%__*} prefix=${1#*__} dir raw pp cpp msa label eps pile_ee
    dir=$(unit_dir "$ds" "$prefix")
    raw="$dir/tronko_PP/raw/$prefix.PP.txt"
    pp="$dir/tronko_PP/$prefix.PP.txt"
    cpp="$dir/tronko_PP/corrected.$prefix.PP.txt"
    # raw print-PP output is formatted here; a formatted preprint prior (linked) is used as it is
    if [ -e "$raw" ] && [ ! -e "$pp" ]; then phylobc format-priors --raw "$raw" --out "$pp"; fi
    [ -e "$pp" ] || die "no prior for $prefix"
    # error_estimate stops at pileup positions without a prior (the poly-A tail beyond TRONKO_PP_ROWS, reached by
    # full-depth pileups); the calls skip those positions too
    pile_ee="$dir/tronko_PP/$prefix.pileup_for_error_estimate.tmp.$$"
    awk -F'\t' -v n="$TRONKO_PP_ROWS" '$2 + 0 <= n' "$dir/${prefix}_piledup.txt" >"$pile_ee"
    rm -f "$cpp.tmp"
    "$ERROR_ESTIMATE" "$pp" "$pile_ee" --output "$cpp.tmp" >"$dir/tronko_PP/$prefix.error_estimate.log" || true
    rm -f "$pile_ee"
    [ -s "$cpp.tmp" ] || die "error_estimate wrote no corrected priors (see $dir/tronko_PP/$prefix.error_estimate.log)"
    if [ -L "$cpp" ]; then rm -f "$cpp"; fi
    mv "$cpp.tmp" "$cpp"
    eps=$(sed -n 's/^Optimal epsilon (e): //p' "$dir/tronko_PP/$prefix.error_estimate.log")
    echo "epsilon: $eps"
    if [ -e "$dir/${prefix}_gt_ref_msa.fasta" ]; then
        msa="$dir/${prefix}_gt_ref_msa.fasta"; label=$prefix
    else
        msa="$dir/${prefix}_pwise_msa.fasta"; label=${prefix}_full
    fi
    mkdir -p "$dir/calls"
    phylobc call --pileup "$dir/${prefix}_piledup.txt" --msa "$msa" --priors "$pp" --corrected-priors "$cpp" \
        --label "$label" --out-prefix "$dir/calls/${prefix}_prob_calls"
}

stage_concat() {
    local ds c out files f
    for ds in $CALL_DATASETS; do
        [ -d "$OUT/$ds" ] || continue
        printf 'Calls made for the 2026 revision with phylobc at commit %s (%s), %s.\nInputs: %s/<sample>_files (links to the preprint inputs where they exist).\n' \
            "$(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo '?')" "$(git -C "$REPO" log -1 --format=%cd --date=short 2>/dev/null || echo '?')" \
            "$(date '+%F')" "$OUT/$ds" >"$OUT/$ds/CALLS_PROVENANCE.txt"
        for c in $CONDITIONS; do
            out="$OUT/$ds/all_calls_pr_scaling${c}_precise.txt"
            files=$(ls "$OUT/$ds"/*_files/calls/*_prob_calls_pr_scaling${c}_precise.txt 2>/dev/null || true)
            [ -n "$files" ] || continue
            {
                head -1 "$(echo "$files" | head -1)"
                for f in $files; do tail -n +2 "$f"; done
            } >"$out.tmp.$$"
            mv "$out.tmp.$$" "$out"
            log "$out: $(echo "$files" | wc -l | tr -d ' ') call files, $(($(wc -l <"$out") - 1)) rows"
        done
    done
}

# ---------------------------------------------------------------------------
# 7) Manifest of the revision's assemblies (supplementary table): per dataset, depth and assembly setting, how many
#    units were expected, assembled, assembled with no called base, and placed with tronko.

# one line per expected unit: dataset, group, depth, setting, sample, prefix, FASTA, prior folder (empty: not placed)
manifest_units() {
    local run d mc epi prefix depth dir grp l il t
    t=$(printf '\t')
    if [ -n "${REAL_SUB_SHEET:-}" ] && [ -f "$REAL_SUB_SHEET" ]; then
        real_runs | while IFS= read -r run; do
            printf 'real\t-\tfull\t%s\t%s\t%s\t%s\t%s\n' "$REAL_FULL_MINCOV" "$run" "$run" \
                "$OUT/real_current/${run}_files/$run.fasta" "$OUT/real_current/${run}_files"
            for d in $REAL_SUB_DEPTHS; do
                printf 'real\t-\t%s\t3\t%s\t%s\t%s\t%s\n' "$d" "$run" "${run}_sub$d" \
                    "$OUT/real_current/${run}_files/${run}_sub$d.fasta" "$OUT/real_current/${run}_files"
                for mc in 0 1 2; do
                    printf 'real\t-\t%s\t%s\t%s\t%s\t%s\t\n' "$d" "$mc" "$run" "${run}_sub$d" \
                        "$OUT/real_mincov/mincov$mc/${run}_files/${run}_sub$d.fasta"
                done
            done
        done
    fi
    if [ -f "$OUT/sim_custom/units.tsv" ]; then
        awk -F'\t' 'NR > 1 { print $1 "\t" $4 }' "$OUT/sim_custom/units.tsv" | while IFS="$t" read -r epi prefix; do
            grp=${prefix#*_err_}; grp=${grp%%.simulated_*}
            depth=${prefix##*.simulated_}; depth=${depth%x_cov}
            dir=$(custom_dir "$epi")
            printf 'sim_custom\t%s\t%s\t0\t%s\t%s\t%s\t%s\n' "$grp" "$depth" "$epi" "$prefix" "$dir/$prefix.fasta" "$dir"
            for mc in $SIM_MINCOVS; do
                printf 'sim_custom\t%s\t%s\t%s\t%s\t%s\t%s\t\n' "$grp" "$depth" "$mc" "$epi" "$prefix" \
                    "$OUT/sim_mincov/sim_custom/mincov$mc/${epi}_files/$prefix.fasta"
            done
        done
    fi
    if [ -n "${SIM_GENOMES:-}" ] && [ -f "$SIM_GENOMES" ]; then
        { sim_units | sed 's/^/sim_art\t/'; gs_units | sed 's/^/sim_gs\t/'; } | while IFS="$t" read -r ds prefix; do
            if [ "$ds" = sim_art ]; then sim_parse "$prefix"; else gs_parse "$prefix"; fi
            printf '%s\t-\t%s\t0\t%s\t%s\t%s\t%s\n' "$ds" "$depth" "$epi" "$prefix" "$dir/$prefix.fasta" "$dir"
            for mc in $SIM_MINCOVS; do
                printf '%s\t-\t%s\t%s\t%s\t%s\t%s\t\n' "$ds" "$depth" "$mc" "$epi" "$prefix" \
                    "$OUT/sim_mincov/$ds/mincov$mc/${epi}_files/$prefix.fasta"
            done
        done
    fi
    if [ -n "${ONT_SHEET:-}" ] && [ -f "$ONT_SHEET" ]; then
        ont_labels | while IFS= read -r l; do
            dir=$(ont_dir "$l")
            printf 'ont\t-\tfull\t%s\t%s\t%s\t%s\t%s\n' "$ONT_FULL_MINDEPTH" "$l" "$l" "$dir/$l.fasta" "$dir"
            for d in $ONT_SUB_DEPTHS; do
                printf 'ont\t-\t%s\t%s\t%s\t%s\t%s\t%s\n' "$d" "$ONT_SUB_MINDEPTH" "$l" "${l}_sub$d" "$dir/${l}_sub$d.fasta" "$dir"
                for mc in $ONT_MINCOVS; do
                    printf 'ont\t-\t%s\t%s\t%s\t%s\t%s\t\n' "$d" "$mc" "$l" "${l}_sub$d" \
                        "$OUT/ont_mincov/mincov$mc/${l}_files/${l}_sub$d.fasta"
                done
            done
        done
        paired_labels | while IFS="$t" read -r l il; do
            dir=$(pil_dir "$il")
            printf 'illumina_paired\t-\tfull\t%s\t%s\t%s\t%s\t%s\n' "$REAL_FULL_MINCOV" "$il" "$il" "$dir/$il.fasta" "$dir"
            for d in $ONT_SUB_DEPTHS; do
                printf 'illumina_paired\t-\t%s\t3\t%s\t%s\t%s\t%s\n' "$d" "$il" "${il}_sub$d" "$dir/${il}_sub$d.fasta" "$dir"
            done
        done
    fi
}

stage_manifest() {
    local tmp="$OUT/revision_manifest_units.in.tmp.$$"
    manifest_units >"$tmp"
    "$PYTHON" - "$OUT" "$tmp" <<'PY'
import glob, os, re, sys
from collections import defaultdict
out_root = sys.argv[1]
sent = set()
for f in glob.glob(f"{out_root}/tronko_batches/*.tsv"):
    sent.update(l.split("\t")[0] for l in open(f) if l.strip())
def called(path):
    n = 0
    with open(path) as fh:
        for l in fh:
            if not l.startswith(">"):
                n += len(re.findall(r"[ACGTacgt]", l))
    return n
units, agg = [], defaultdict(lambda: defaultdict(int))
for line in open(sys.argv[2]):
    ds, grp, depth, setting, sample, prefix, fasta, pdir = line.rstrip("\n").split("\t")
    if os.path.isfile(fasta):
        n = called(fasta); status = "ok" if n else "no_called_bases"
    else:
        n = ""; status = "missing"
    placed = bool(pdir) and any(os.path.exists(f"{pdir}/tronko_PP/{s}{prefix}.PP.txt") for s in ("", "raw/"))
    in_batch = bool(pdir) and not placed and prefix in sent
    units.append([ds, grp, depth, setting, sample, prefix, status, str(n), "yes" if placed else ("sent" if in_batch else "no")])
    a = agg[(ds, grp, depth, setting)]
    a["expected"] += 1; a[status] += 1; a["placed"] += placed; a["sent"] += in_batch
with open(f"{out_root}/revision_manifest_units.tsv", "w") as fh:
    fh.write("dataset\tgroup\tdepth\tsetting\tsample\tprefix\tstatus\tcalled_bases\ttronko_prior\n")
    fh.writelines("\t".join(u) + "\n" for u in units)
def dkey(d):
    return (1, 0.0) if d == "full" else (0, float(d))
cols = ["expected", "ok", "no_called_bases", "missing", "placed", "sent"]
with open(f"{out_root}/revision_manifest.tsv", "w") as fh:
    fh.write("dataset\tgroup\tdepth\tsetting\t" + "\t".join(cols) + "\n")
    for k in sorted(agg, key=lambda k: (k[0], k[1], dkey(k[2]), int(k[3]))):
        fh.write("\t".join(k) + "\t" + "\t".join(str(agg[k][c]) for c in cols) + "\n")
# summary: one row per dataset/group and depth class (subsamples, full depth), one column per setting;
# cell = depths x samples = expected (assembled with called bases); ** = some placed with tronko
rows = defaultdict(lambda: defaultdict(lambda: {"depths": set(), "samples": set(), "n": 0, "ok": 0, "empty": 0, "missing": 0, "placed": 0, "sent": 0}))
for ds, grp, depth, setting, sample, prefix, status, n, pr in units:
    r = rows[(ds, grp, "full depth" if depth == "full" else "subsamples")][int(setting)]
    r["depths"].add(depth); r["samples"].add(sample); r["n"] += 1
    r["ok"] += status == "ok"; r["empty"] += status == "no_called_bases"; r["missing"] += status == "missing"
    r["placed"] += pr == "yes"; r["sent"] += pr == "sent"
settings = sorted({s for v in rows.values() for s in v})
lines = ["| dataset | depths | " + " | ".join(f"setting {s}" for s in settings) + " |",
         "|---|---|" + "---|" * len(settings)]
for (ds, grp, cls) in sorted(rows):
    cells = []
    for s in settings:
        r = rows[(ds, grp, cls)].get(s)
        if not r:
            cells.append(""); continue
        nd, ns = len(r["depths"]), len(r["samples"])
        c = f"{ns} = {r['n']}" if cls == "full depth" else f"{nd} x {ns} = {r['n']}"
        notes = [f"{r[k]} {lab}" for k, lab in (("ok", "with called bases"), ("empty", "no called base"), ("missing", "missing"),
                                                ("placed", "with prior"), ("sent", "sent to tronko")) if r[k]]
        c += " (" + "; ".join(notes) + ")"
        cells.append(f"**{c}**" if r["placed"] or r["sent"] else c)
    lines.append(f"| {ds}{'' if grp == '-' else ' ' + grp} | {cls} | " + " | ".join(cells) + " |")
lines += ["", "Setting: min_coverage of viral-ngs assemble_refbased (ont: ARTIC minimum depth). Cell: depths x samples ="
          " assemblies expected (outcome). Bold: some of these assemblies have tronko priors or were sent for placement.",
          "No called base: the assembly has no A/C/G/T. Either no site reached the setting's depth, or viral-ngs's final"
          " trimming step (fasta-trim-terminal-ambigs.pl) removed a consensus that was mostly N; such assemblies are"
          " left out of the accuracy and call-rate means."]
md = f"{out_root}/revision_manifest.md"
open(md, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
n_empty = sum(1 for u in units if u[6] == "no_called_bases")
print(f"\n{len(units)} expected assemblies; {n_empty} with no called base; per unit: {out_root}/revision_manifest_units.tsv;"
      f" per depth: {out_root}/revision_manifest.tsv; this table: {md}")
PY
    rm -f "$tmp"
}

stage_status() {
    local s d n_done n_failed f running
    [ -d "$STATE" ] || { log "nothing run yet ($STATE)"; return 0; }
    for d in "$STATE"/*/; do
        [ -d "$d" ] || continue
        s=$(basename "$d")
        case "$s" in *.lock) continue ;; esac
        n_done=$(find "$d" -name '*.done' | wc -l | tr -d ' ')
        n_failed=$(find "$d" -name '*.failed' | wc -l | tr -d ' ')
        running=""
        if [ -f "$STATE/$s.lock/pid" ] && kill -0 "$(cat "$STATE/$s.lock/pid")" 2>/dev/null; then
            running="   running (process $(cat "$STATE/$s.lock/pid"))"
        fi
        printf '%-20s done %6s   failed %6s%s\n' "$s" "$n_done" "$n_failed" "$running"
        if [ "$n_failed" -gt 0 ]; then
            for f in "$d"*.failed; do printf '    %s  (%s)\n' "$(basename "$f" .failed)" "$LOGS/$s/$(basename "$f" .failed).log"; done | sed -n '1,20p'
        fi
    done
}

# ---------------------------------------------------------------------------
# preflight

stage_preflight() {
    local t v missing=0 n total
    require OUT ORIG_ROOT REAL_ORIG SIM_ORIG REF_FASTA REF_MSA PRIMER_DIR WDL_DIR REAL_SUB_SHEET SIM_GENOMES
    for t in "$MAFFT" "$SEQTK" "$SAMTOOLS" "$PYTHON" make; do
        command -v "$t" >/dev/null || { echo "missing tool: $t"; missing=1; }
    done
    # not needed by the ONT stages, which may run in a separate (artic) environment
    command -v "$MINIWDL" >/dev/null || echo "missing tool (assemblies with assemble_refbased: real-*, sim-*-assemble, paired-illumina-*): $MINIWDL"
    command -v "$ART" >/dev/null || echo "missing tool (sim-art-simulate): $ART"
    command -v "$FASTERQ_DUMP" >/dev/null || echo "missing tool (ont-download): $FASTERQ_DUMP"
    if command -v "$ARTIC" >/dev/null; then echo "ont: $("$ARTIC" -v 2>&1 | tail -1)"; else echo "missing tool (ont-full, ont-subsample): $ARTIC"; fi
    # art_illumina without arguments prints its help and exits non-zero: read the help text, then search it
    if command -v "$ART" >/dev/null; then
        art_help=$("$ART" 2>&1 || true)
        case "$art_help" in
            *--rcount*) ;;
            *) echo "warning: $ART has no -c/--rcount option (needs ART 2.5.8 or later)" ;;
        esac
    fi
    # GENOMICON-Seq: Docker, the image, the repo clone and the primer BED
    if ! command -v "$DOCKER" >/dev/null; then
        echo "missing tool (sim-gs-*): $DOCKER"
    elif ! "$DOCKER" image inspect "$GS_IMAGE" >/dev/null 2>&1; then
        echo "sim-gs: image $GS_IMAGE not pulled yet (docker pull --platform linux/amd64 $GS_IMAGE)"
    fi
    if [ -z "$GS_REPO" ] || [ ! -f "$GS_REPO/Snakefile_ampliseq" ] || [ ! -f "$GS_REPO/config_ampliseq.yml" ]; then
        echo "sim-gs: set GS_REPO to a clone of github.com/Rounge-lab/GENOMICON-Seq at v1.2.4 (needs Snakefile_ampliseq, config_ampliseq.yml)"
    elif ! grep -q "^rule $GS_MUT_RULE:" "$GS_REPO/Snakefile_ampliseq"; then
        echo "sim-gs: no 'rule $GS_MUT_RULE:' in $GS_REPO/Snakefile_ampliseq; set GS_MUT_RULE to the mutation rule's name (rules: $(grep -o '^rule [A-Za-z_]*' "$GS_REPO/Snakefile_ampliseq" | cut -c6- | tr '\n' ' '))"
    fi
    if [ -f "$PRIMER_DIR/$GS_PRIMER_BED" ]; then
        echo "sim-gs: $GS_PRIMER_BED: $(awk -F'\t' 'NF >= 7' "$PRIMER_DIR/$GS_PRIMER_BED" | wc -l | tr -d ' ') primers with sequences, $(gs_n_pools) PCR pools; model $GS_ERROR_MODEL; depths [$SIM_DEPTHS]"
    else
        echo "sim-gs: primer BED not found: $PRIMER_DIR/$GS_PRIMER_BED"
    fi
    "$PYTHON" -c 'import sys; assert sys.version_info >= (3, 10), sys.version' ||
        { echo "$PYTHON must be Python 3.10 or later"; missing=1; }
    "$PYTHON" -c 'import numpy' || { echo "numpy is missing for $PYTHON"; missing=1; }
    for v in REF_FASTA REF_MSA REAL_SUB_SHEET SIM_GENOMES; do
        eval "[ -f \"\$$v\" ]" || { eval "echo \"not found: $v=\$$v\""; missing=1; }
    done
    for v in ORIG_ROOT REAL_ORIG SIM_ORIG PRIMER_DIR WDL_DIR; do
        eval "[ -d \"\$$v\" ]" || { eval "echo \"not found: $v=\$$v\""; missing=1; }
    done
    for t in assemble_refbased.wdl fastq_to_ubam.wdl; do
        [ -f "$WDL_DIR/$t" ] || { echo "not found: $WDL_DIR/$t"; missing=1; }
    done
    [ "$missing" -eq 0 ] || die "fix the items above and rerun preflight"

    make -C "$REPO/src/error_estimate" >/dev/null
    echo "error_estimate: $ERROR_ESTIMATE"

    # inputs per stage
    total=$(real_sub_prefixes | wc -l | tr -d ' ')
    n=0
    while IFS= read -r p; do
        if [ -f "$(real_sheet_field "$p" 2)" ] && [ -f "$PRIMER_DIR/$(real_sheet_field "$p" 3)" ] &&
            [ -f "$REAL_ORIG/${p%%_sub*}_files/${p%%_sub*}.fasta" ]; then n=$((n + 1)); fi
    done < <(real_sub_prefixes)
    echo "real-mincov: $total subsamples at depths [$REAL_SUB_DEPTHS] x min_coverage [$MINCOVS]; inputs (uBAM, primer BED, ground truth) present for $n"
    if [ -n "${RESUB_SHEET:-}" ]; then
        local run f ok
        while IFS= read -r run; do
            ok=1
            for f in "$REAL_ORIG/${run}_files/$run.fasta" \
                     "${REAL_FASTQ_DIR:-?}/${run}_files/fastq/${run}_1.fastq" "${REAL_FASTQ_DIR:-?}/${run}_files/fastq/${run}_2.fastq" \
                     "$PRIMER_DIR/$(resub_bed "$run")"; do
                if [ ! -f "$f" ]; then echo "real-resubsample $run: not found: $f"; ok=0; fi
            done
            if [ "$ok" = 1 ]; then echo "real-resubsample $run: inputs present (depths [$REAL_SUB_DEPTHS], min_coverage [$RESUB_MINCOVS])"; fi
        done < <(resub_runs)
        # the subsampling formula should reproduce an existing subsample uBAM (first depth-20 row of the sheet)
        local ctrl ubam expected got
        ctrl=$(real_sub_prefixes | awk '/_sub20$/ && !n++')
        if [ -n "$ctrl" ]; then
            ubam=$(real_sheet_field "$ctrl" 2)
            expected=$("$PYTHON" "$REPO/paper/get_subsample_n_reads.py" 20 "$REAL_ORIG/${ctrl%%_sub*}_files/${ctrl%%_sub*}_assembly_outputs.json")
            got=$(( $("$SAMTOOLS" view -c "$ubam") / 2 ))
            if [ "$expected" = "$got" ]; then
                echo "read-count check on $ctrl: formula $expected pairs = uBAM $got pairs (same procedure as the sheet's uBAMs)"
            else
                echo "WARNING read-count check on $ctrl: formula $expected pairs, uBAM $got pairs: the redone subsamples would not match the sheet's procedure"
            fi
        fi
    fi
    total=$(sim_genomes | wc -l | tr -d ' ')
    n=0
    while IFS= read -r g; do if [ -f "$SIM_ORIG/${g}_files/$g.fasta" ]; then n=$((n + 1)); fi; done < <(sim_genomes)
    echo "sim-art: $total genomes x depths [$SIM_DEPTHS]; genome FASTA present for $n"
    if [ -n "${ONT_SHEET:-}" ] && [ -f "$ONT_SHEET" ]; then
        echo "ont: $(ont_labels | wc -l | tr -d ' ') specimens in $ONT_SHEET, $(paired_labels | wc -l | tr -d ' ') with Illumina runs; depths [$ONT_SUB_DEPTHS]"
        ont_labels | while IFS= read -r l; do
            for c in artic_scheme clair3_model min_length max_length; do
                [ -n "$(ont_field "$l" "$c")" ] || echo "ont: $l has no $c"
            done
            b=$(ont_field "$l" illumina_primer_bed)
            if [ -n "$(ont_field "$l" illumina_label)" ] && [ ! -f "$PRIMER_DIR/$b" ]; then echo "ont: $l: Illumina primer BED not found: $PRIMER_DIR/$b"; fi
            case "$(ont_field "$l" artic_scheme)" in bed:*) [ -f "$PRIMER_DIR/$(ont_field "$l" artic_scheme | cut -c5-)" ] || echo "ont: $l: scheme BED not found";; esac
        done | sort | uniq -c | sed 's/^ *//'
    else
        echo "ont: no sample sheet yet (ONT_SHEET)"
    fi
    echo "output: $OUT"
}

# ---------------------------------------------------------------------------

main() {
    local stage=${1:-}
    [ -n "$stage" ] || { sed -n '2,45p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
    shift
    require OUT
    mkdir -p "$OUT" "$STATE" "$LOGS"
    case "$stage" in
        preflight)        stage_preflight ;;
        real-mincov)      require REAL_SUB_SHEET REAL_ORIG REF_FASTA REF_MSA PRIMER_DIR WDL_DIR
                          run_units real-mincov real_mincov_unit < <(real_mincov_units) ;;
        real-resub-full)  require RESUB_SHEET REAL_FASTQ_DIR REAL_ORIG REF_FASTA PRIMER_DIR WDL_DIR
                          run_units real-resub-full resub_full_unit < <(resub_runs) ;;
        real-resubsample) require RESUB_SHEET REAL_FASTQ_DIR REAL_ORIG WDL_DIR
                          run_units real-resubsample resub_subsample_unit < <(resub_subsample_units) ;;
        real-resub-assemble) require RESUB_SHEET REAL_ORIG REF_FASTA REF_MSA PRIMER_DIR WDL_DIR
                          run_units real-resub-assemble resub_assemble_unit < <(resub_assemble_units) ;;
        real-current)     require REAL_SUB_SHEET REAL_ORIG
                          stage_real_current ;;
        sim-art-simulate) require SIM_GENOMES SIM_ORIG
                          run_units sim-art-simulate sim_simulate_unit < <(sim_units) ;;
        sim-art-assemble) require SIM_GENOMES SIM_ORIG REF_FASTA REF_MSA WDL_DIR
                          run_units sim-art-assemble sim_assemble_unit < <(sim_assemble_units) ;;
        sim-gs-trial)     require SIM_GENOMES SIM_ORIG GS_REPO PRIMER_DIR REF_FASTA REF_MSA WDL_DIR
                          stage_gs_trial "$@" ;;
        sim-gs-simulate)  require SIM_GENOMES SIM_ORIG GS_REPO PRIMER_DIR
                          run_units sim-gs-simulate gs_simulate_unit < <(gs_units) ;;
        sim-gs-assemble)  require SIM_GENOMES SIM_ORIG GS_REPO PRIMER_DIR REF_FASTA REF_MSA WDL_DIR
                          run_units sim-gs-assemble gs_assemble_unit < <(gs_assemble_units) ;;
        ont-download)     require ONT_SHEET
                          run_units ont-download ont_download_unit < <(ont_labels) ;;
        ont-full)         require ONT_SHEET REF_FASTA REF_MSA PRIMER_DIR
                          run_units ont-full ont_full_unit < <(ont_full_units) ;;
        trim-span-test)   require REF_FASTA WDL_DIR
                          stage_trim_span_test ;;
        aligner-test)     require SIM_GENOMES SIM_ORIG REF_FASTA WDL_DIR
                          stage_aligner_test ;;
        trim-check)       require REF_FASTA WDL_DIR
                          stage_trim_check ;;
        ont-mincov)       require ONT_SHEET REF_FASTA REF_MSA PRIMER_DIR
                          run_units ont-mincov ont_mincov_unit < <(ont_mincov_units) ;;
        ont-subsample)    require ONT_SHEET REF_FASTA REF_MSA PRIMER_DIR
                          run_units ont-subsample ont_subsample_unit < <(ont_subsample_units) ;;
        paired-illumina-download) require ONT_SHEET
                          run_units paired-illumina-download pil_download_unit < <(pil_download_units) ;;
        paired-illumina-full) require ONT_SHEET REF_FASTA REF_MSA PRIMER_DIR WDL_DIR
                          run_units paired-illumina-full pil_full_unit < <(pil_full_units) ;;
        paired-illumina-subsample) require ONT_SHEET REF_FASTA REF_MSA PRIMER_DIR WDL_DIR
                          run_units paired-illumina-subsample pil_subsample_unit < <(pil_subsample_units) ;;
        paired-gt-check)  require ONT_SHEET
                          stage_paired_gt_check ;;
        paired-xgt)       require ONT_SHEET REF_FASTA REF_MSA
                          stage_paired_xgt ;;
        tronko-batch)     stage_tronko_batch "$@" ;;
        tronko-import)    stage_tronko_import "$@" ;;
        call)             [ -x "$ERROR_ESTIMATE" ] || die "build error_estimate first: $0 preflight"
                          run_units call call_unit < <(call_units "$@") ;;
        sim-mincov)       require SIM_GENOMES SIM_ORIG REF_FASTA REF_MSA WDL_DIR PRIMER_DIR
                          run_units sim-mincov sim_mincov_unit < <(sim_mincov_units "$@") ;;
        mincov-check)     stage_mincov_check ;;
        manifest)         stage_manifest ;;
        custom-sim-link)  require SIM_GENOMES SIM_ORIG
                          stage_custom_sim_link ;;
        custom-sim-simulate) require SIM_GENOMES SIM_ORIG
                          run_units custom-sim-simulate custom_simulate_unit < <(custom_simulate_units) ;;
        custom-sim-assemble) require SIM_GENOMES SIM_ORIG REF_FASTA REF_MSA WDL_DIR
                          run_units custom-sim-assemble custom_assemble_unit < <(custom_assemble_units) ;;
        concat)           stage_concat ;;
        status)           stage_status ;;
        *)                die "unknown stage: $stage (run $0 without arguments for the list)" ;;
    esac
}

# on one line: bash reads a script as it runs, so a git pull during a run cannot feed it new lines afterwards
main "$@"; exit
