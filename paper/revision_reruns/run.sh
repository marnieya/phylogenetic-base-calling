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
#   real-current              one folder of links to each real run's current files (all subsample labels + full)
#   sim-art-simulate          ART MiSeq reads from the 70 GISAID genomes at the preprint depths
#   sim-art-assemble          uBAM + assembly (bwa, min_coverage=0) + pileup + indexing MSA
#   long-download             long-read runs from the sample sheet (SRA)
#   long-full                 full-depth long-read assemblies (ground truth) + pileup + MSA
#   long-subsample            long-read subsamples at the preprint depths: assembly + pileup + MSA
#   tronko-batch [NAME]       one FASTA of new assemblies to place with tronko on Bridges-2
#   tronko-import DIR         sort print-PP outputs copied back from Bridges-2 into the unit folders
#   call                      format priors, error_estimate, phylobc call
#   concat                    one call file per dataset and prior-scaling condition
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

# Depths used by the preprint figures
: "${REAL_SUB_DEPTHS:=0.8 1 3 5 10 20}"
: "${SIM_DEPTHS:=0.2 0.5 0.8 1 2 3 4 5}"
: "${LONG_SUB_DEPTHS:=0.8 1 3 5 10 20}"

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
: "${SIM_ASSEMBLY_ARGS:=aligner=bwa min_coverage=0}"   # as for the custom simulation

# Long reads
: "${LONG_ALIGNER:=minimap2}"
: "${LONG_FULL_MINCOV:=20}"             # as for the real full-depth assemblies
: "${LONG_SUB_MINCOV:=3}"               # as for the real subsamples
: "${SUBSAMPLE_SEED:=1000}"             # seqtk sample seed, as in the preprint

export OMP_NUM_THREADS=1
export MINIWDL__SCHEDULER__TASK_CONCURRENCY=$MINIWDL_TASK_CONCURRENCY

STATE=${OUT:-}/state
LOGS=${OUT:-}/logs
ERROR_ESTIMATE=$REPO/src/error_estimate/error_estimate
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

# assemble_real_sub PREFIX MIN_COVERAGE UBAM PRIMER_BED RUN_DIR DEST [pileup]
# a real subsample assembled as in the preprint, with its indexing MSA against the preprint's ground truth
assemble_real_sub() {
    local prefix=$1 mc=$2 ubam=$3 bed=$4 rundir=$5 dest=$6 with_pileup=${7:-}
    local srr=${prefix%%_sub*}
    [ -f "$ubam" ] || die "uBAM not found: $ubam"
    [ -f "$PRIMER_DIR/$bed" ] || die "primer BED not found: $PRIMER_DIR/$bed"
    # shellcheck disable=SC2086
    run_miniwdl "$rundir" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" \
        min_coverage="$mc" $REAL_SUB_ASSEMBLY_ARGS trim_coords_bed="$PRIMER_DIR/$bed"
    collect_assembly "$rundir" "$dest" "$prefix" "$with_pileup"
    build_msa "$dest/${prefix}_gt_ref_msa.fasta" "$REAL_ORIG/${srr}_files/$srr.fasta" "$dest/$prefix.fasta"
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
    local prefix=$1 epi depth dir genome len n_pairs seed tmpd r1 r2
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
        -c "$n_pairs" -rs "$seed" -na -o "$tmpd/${prefix}_read"
    r1="$tmpd/${prefix}_read1.fq"; r2="$tmpd/${prefix}_read2.fq"
    [ -s "$r1" ] && [ -s "$r2" ] || die "ART did not write $r1 and $r2"
    for f in "$r1" "$r2"; do
        [ $(( $(wc -l <"$f") / 4 )) -eq "$n_pairs" ] || die "$f: expected $n_pairs reads"
    done
    mv "$r1" "$dir/fastq/${prefix}_read1.fq"
    mv "$r2" "$dir/fastq/${prefix}_read2.fq"
    rm -rf "$tmpd"
    printf 'prefix\tgenome_length\tdepth\tread_pairs\tread_length\tfragment_mean\tfragment_sd\tprofile\tseed\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$prefix" "$len" "$depth" "$n_pairs" "$ART_READ_LEN" "$ART_FRAG_MEAN" "$ART_FRAG_SD" "$ART_PROFILE" "$seed" \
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
# 4) Long reads. Sample sheet columns: sample_id,sra,platform,primer_bed

long_ids() { awk -F, 'NR > 1 && $1 != "" { print $1 }' "$LONG_SHEET"; }

long_field() {   # long_field SAMPLE_ID COLUMN (2 = sra, 3 = platform, 4 = primer_bed)
    awk -F, -v s="$1" -v c="$2" 'NR > 1 && $1 == s { print $c; exit }' "$LONG_SHEET" | tr -d '\r'
}

long_assembly_args() {   # long_assembly_args SAMPLE_ID MIN_COVERAGE
    local bed
    bed=$(long_field "$1" 4)
    printf 'min_coverage=%s aligner=%s skip_mark_dupes=true' "$2" "$LONG_ALIGNER"
    if [ -n "$bed" ]; then printf ' trim_coords_bed=%s' "$PRIMER_DIR/$bed"; fi
}

long_download_unit() {
    local id=$1 sra dir tmpd f
    sra=$(long_field "$id" 2)
    [ -n "$sra" ] || die "no SRA accession for $id"
    dir="$OUT/long_read/${id}_files"
    mkdir -p "$dir/fastq"
    tmpd=$(mktemp -d "$dir/fastq/.download.XXXXXX")
    "$FASTERQ_DUMP" --skip-technical --outdir "$tmpd" "$sra"
    f=$(one_file "$tmpd" "*.fastq")
    mv "$f" "$dir/fastq/$id.fastq"
    rm -rf "$tmpd"
}

long_full_units() {
    local id
    long_ids | while IFS= read -r id; do
        if [ -e "$STATE/long-download/$id.done" ]; then echo "$id"; fi
    done
}

long_full_unit() {
    local id=$1 dir runs platform ubam
    dir="$OUT/long_read/${id}_files"
    runs="$OUT/long_read/runs"
    platform=$(long_field "$id" 3 | tr '[:lower:]' '[:upper:]')
    fastq_to_ubam "$runs/${id}_ubam" "$id" "$platform" "$dir/fastq/$id.fastq"
    ubam=$(one_file "$runs/${id}_ubam/out/unmapped_bam" "*.bam")
    # shellcheck disable=SC2046
    run_miniwdl "$runs/${id}_assembly" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" $(long_assembly_args "$id" "$LONG_FULL_MINCOV")
    collect_assembly "$runs/${id}_assembly" "$dir" "$id" pileup
    build_msa "$dir/${id}_pwise_msa.fasta" "$dir/$id.fasta"
    echo "called bases: $(n_called_bases "$dir/$id.fasta")"
    cleanup_rundirs "$runs/${id}_ubam" "$runs/${id}_assembly"
}

long_subsample_units() {
    local id d
    long_ids | while IFS= read -r id; do
        [ -e "$STATE/long-full/$id.done" ] || continue
        for d in $LONG_SUB_DEPTHS; do echo "${id}_sub$d"; done
    done
}

long_subsample_unit() {
    local prefix=$1
    local id=${prefix%_sub*} d=${prefix##*_sub}
    local dir runs platform n_reads ubam
    dir="$OUT/long_read/${id}_files"
    runs="$OUT/long_read/runs"
    platform=$(long_field "$id" 3 | tr '[:lower:]' '[:upper:]')
    n_reads=$("$PYTHON" "$REPO/paper/get_subsample_n_reads.py" "$d" "$dir/${id}_assembly_outputs.json")
    "$SEQTK" sample -s"$SUBSAMPLE_SEED" "$dir/fastq/$id.fastq" "$n_reads" >"$dir/fastq/$prefix.fq.tmp.$$"
    mv "$dir/fastq/$prefix.fq.tmp.$$" "$dir/fastq/$prefix.fq"
    fastq_to_ubam "$runs/${prefix}_ubam" "$prefix" "$platform" "$dir/fastq/$prefix.fq"
    ubam=$(one_file "$runs/${prefix}_ubam/out/unmapped_bam" "*.bam")
    # shellcheck disable=SC2046
    run_miniwdl "$runs/${prefix}_assembly" "$WDL_DIR/assemble_refbased.wdl" \
        reads_unmapped_bams="$ubam" reference_fasta="$REF_FASTA" $(long_assembly_args "$id" "$LONG_SUB_MINCOV")
    collect_assembly "$runs/${prefix}_assembly" "$dir" "$prefix" pileup
    build_msa "$dir/${prefix}_gt_ref_msa.fasta" "$dir/$id.fasta" "$dir/$prefix.fasta"
    echo "called bases: $(n_called_bases "$dir/$prefix.fasta")"
    cleanup_rundirs "$runs/${prefix}_ubam" "$runs/${prefix}_assembly"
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
    local cur="$OUT/real_current" resub run d src n n_missing=0 n_resub_runs=0
    resub=$(resub_runs | tr '\n' ' ')
    mkdir -p "$cur"
    find "$cur" -type l -delete    # old links only; their targets are untouched
    printf 'run\tlabel\tsource_dir\tstatus\n' >"$cur/sources.tsv"
    while IFS= read -r run; do
        mkdir -p "$cur/${run}_files"
        n=$(link_files "$REAL_ORIG/${run}_files" "$cur/${run}_files" "$run[._]*" "${run}_sub*")
        if [ -f "$cur/${run}_files/${run}_piledup.txt" ]; then
            printf '%s\tfull\t%s\tok\n' "$run" "$REAL_ORIG/${run}_files" >>"$cur/sources.tsv"
        else
            printf '%s\tfull\t%s\tmissing\n' "$run" "$REAL_ORIG/${run}_files" >>"$cur/sources.tsv"
            n_missing=$((n_missing + 1))
        fi
        src="$REAL_ORIG/${run}_files"
        if in_list "$run" "$resub"; then src="$OUT/real_resub/${run}_files"; n_resub_runs=$((n_resub_runs + 1)); fi
        for d in $REAL_ALL_DEPTHS; do
            link_files "$src" "$cur/${run}_files" "${run}_sub$d[._]*" >/dev/null
            if [ -f "$src/${run}_sub${d}_piledup.txt" ]; then
                printf '%s\t%s\t%s\tok\n' "$run" "$d" "$src" >>"$cur/sources.tsv"
            else
                printf '%s\t%s\t%s\tmissing\n' "$run" "$d" "$src" >>"$cur/sources.tsv"
                n_missing=$((n_missing + 1))
            fi
        done
    done < <(real_runs)
    echo "real_current: $(real_runs | wc -l | tr -d ' ') runs ($n_resub_runs from real_resub), labels [$REAL_ALL_DEPTHS] + full"
    echo "  missing pileups: $n_missing (listed as missing in $cur/sources.tsv)"
    if [ "$n_missing" -gt 0 ]; then
        awk -F'\t' '$4 == "missing" { print "    " $1 " " $2 "  (" $3 ")" }' "$cur/sources.tsv" | head -20
    fi
}

# ---------------------------------------------------------------------------
# 5) tronko hand-off

# assemblies that get tronko priors: <prefix><TAB><unit folder>
placement_candidates() {
    local prefix id d epi depth dir run
    resub_runs | while IFS= read -r run; do
        for d in $REAL_SUB_DEPTHS; do
            if [ -e "$STATE/real-resub-assemble/${run}_sub$d.mincov3.done" ]; then
                printf '%s\t%s\n' "${run}_sub$d" "$OUT/real_resub/${run}_files"
            fi
        done
    done
    if [ -n "${SIM_GENOMES:-}" ]; then
        sim_units | while IFS= read -r prefix; do
            sim_parse "$prefix"
            if [ -e "$STATE/sim-art-assemble/$prefix.done" ]; then printf '%s\t%s\n' "$prefix" "$dir"; fi
        done
    fi
    if [ -n "${LONG_SHEET:-}" ] && [ -f "${LONG_SHEET:-}" ]; then
        long_ids | while IFS= read -r id; do
            dir="$OUT/long_read/${id}_files"
            if [ -e "$STATE/long-full/$id.done" ]; then printf '%s\t%s\n' "$id" "$dir"; fi
            for d in $LONG_SUB_DEPTHS; do
                if [ -e "$STATE/long-subsample/${id}_sub$d.done" ]; then printf '%s\t%s\n' "${id}_sub$d" "$dir"; fi
            done
        done
    fi
}

# folder of a placed prefix, from the batch manifests
manifest_dir() {
    cat "$OUT"/tronko_batches/*.tsv 2>/dev/null | awk -F'\t' -v p="$1" '$1 == p { print $2; exit }'
}

stage_tronko_batch() {
    local name=${1:-batch_$(date +%Y%m%d_%H%M%S)}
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
    done < <(placement_candidates)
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

stage_tronko_import() {
    local src=${1:-} f prefix dir dest n_new=0 n_same=0 n_unknown=0 n_conflict=0
    [ -n "$src" ] && [ -d "$src" ] || die "usage: $0 tronko-import <folder with <prefix>.PP.txt files>"
    for f in "$src"/*.PP.txt; do
        [ -e "$f" ] || continue
        prefix=$(basename "$f" .PP.txt)
        dir=$(manifest_dir "$prefix")
        if [ -z "$dir" ]; then echo "not in any batch: $prefix" >&2; n_unknown=$((n_unknown + 1)); continue; fi
        dest="$dir/tronko_PP/raw/$prefix.PP.txt"
        if [ -e "$dest" ]; then
            if cmp -s "$f" "$dest"; then n_same=$((n_same + 1)); else echo "differs from the imported copy, not replaced: $dest" >&2; n_conflict=$((n_conflict + 1)); fi
            continue
        fi
        mkdir -p "$dir/tronko_PP/raw"
        copy_to "$f" "$dest"
        n_new=$((n_new + 1))
    done
    log "imported $n_new; already there $n_same; not in a batch $n_unknown; conflicting $n_conflict"
}

# ---------------------------------------------------------------------------
# 6) Calling: format priors, error_estimate, phylobc call

call_units() {
    cat "$OUT"/tronko_batches/*.tsv 2>/dev/null | while IFS="$(printf '\t')" read -r prefix dir; do
        if [ -e "$dir/tronko_PP/raw/$prefix.PP.txt" ]; then echo "$prefix"; fi
    done
}

call_unit() {
    local prefix=$1 dir raw pp cpp msa label eps
    dir=$(manifest_dir "$prefix")
    raw="$dir/tronko_PP/raw/$prefix.PP.txt"
    pp="$dir/tronko_PP/$prefix.PP.txt"
    cpp="$dir/tronko_PP/corrected.$prefix.PP.txt"
    phylobc format-priors --raw "$raw" --out "$pp"
    rm -f "$cpp.tmp"
    "$ERROR_ESTIMATE" "$pp" "$dir/${prefix}_piledup.txt" --output "$cpp.tmp" >"$dir/tronko_PP/$prefix.error_estimate.log"
    [ -s "$cpp.tmp" ] || die "error_estimate wrote no corrected priors (see $dir/tronko_PP/$prefix.error_estimate.log)"
    mv "$cpp.tmp" "$cpp"
    eps=$(sed -n 's/^Optimal epsilon (e): //p' "$dir/tronko_PP/$prefix.error_estimate.log")
    echo "epsilon: $eps"
    if [ -e "$dir/${prefix}_gt_ref_msa.fasta" ]; then
        msa="$dir/${prefix}_gt_ref_msa.fasta"; label=$prefix
    else
        msa="$dir/${prefix}_pwise_msa.fasta"; label=${prefix}_full
    fi
    phylobc call --pileup "$dir/${prefix}_piledup.txt" --msa "$msa" --priors "$pp" --corrected-priors "$cpp" \
        --label "$label" --out-prefix "$dir/calls/${prefix}_prob_calls"
}

stage_concat() {
    local ds c out files f
    for ds in real_resub sim_art long_read; do
        [ -d "$OUT/$ds" ] || continue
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

stage_status() {
    local s d n_done n_failed f running
    [ -d "$STATE" ] || { log "nothing run yet ($STATE)"; return 0; }
    for d in "$STATE"/*/; do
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
            for f in "$d"*.failed; do printf '    %s  (%s)\n' "$(basename "$f" .failed)" "$LOGS/$s/$(basename "$f" .failed).log"; done | head -20
        fi
    done
}

# ---------------------------------------------------------------------------
# preflight

stage_preflight() {
    local t v missing=0 n total
    require OUT ORIG_ROOT REAL_ORIG SIM_ORIG REF_FASTA REF_MSA PRIMER_DIR WDL_DIR REAL_SUB_SHEET SIM_GENOMES
    for t in "$MINIWDL" "$MAFFT" "$SEQTK" "$SAMTOOLS" "$PYTHON" make; do
        command -v "$t" >/dev/null || { echo "missing tool: $t"; missing=1; }
    done
    command -v "$ART" >/dev/null || echo "missing tool (sim-art-simulate): $ART"
    command -v "$FASTERQ_DUMP" >/dev/null || echo "missing tool (long-download): $FASTERQ_DUMP"
    # art_illumina without arguments prints its help and exits non-zero: read the help text, then search it
    if command -v "$ART" >/dev/null; then
        art_help=$("$ART" 2>&1 || true)
        case "$art_help" in
            *--rcount*) ;;
            *) echo "warning: $ART has no -c/--rcount option (needs ART 2.5.8 or later)" ;;
        esac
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
    if [ -n "${LONG_SHEET:-}" ] && [ -f "$LONG_SHEET" ]; then
        echo "long reads: $(long_ids | wc -l | tr -d ' ') runs in $LONG_SHEET"
    else
        echo "long reads: no sample sheet yet (LONG_SHEET)"
    fi
    echo "output: $OUT"
}

# ---------------------------------------------------------------------------

main() {
    local stage=${1:-}
    [ -n "$stage" ] || { sed -n '2,25p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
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
        long-download)    require LONG_SHEET
                          run_units long-download long_download_unit < <(long_ids) ;;
        long-full)        require LONG_SHEET REF_FASTA REF_MSA WDL_DIR PRIMER_DIR
                          run_units long-full long_full_unit < <(long_full_units) ;;
        long-subsample)   require LONG_SHEET REF_FASTA REF_MSA WDL_DIR PRIMER_DIR
                          run_units long-subsample long_subsample_unit < <(long_subsample_units) ;;
        tronko-batch)     stage_tronko_batch "$@" ;;
        tronko-import)    stage_tronko_import "$@" ;;
        call)             [ -x "$ERROR_ESTIMATE" ] || die "build error_estimate first: $0 preflight"
                          run_units call call_unit < <(call_units) ;;
        concat)           stage_concat ;;
        status)           stage_status ;;
        *)                die "unknown stage: $stage (run $0 without arguments for the list)" ;;
    esac
}

main "$@"
