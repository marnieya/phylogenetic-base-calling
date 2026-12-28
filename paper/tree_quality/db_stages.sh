#!/usr/bin/env bash
# Database stages for the tree-quality experiment: prepare, tree, build.
#
# These belong in run.sh alongside the other stages and should be folded into it; they live here only
# because run.sh could not be edited from the session that wrote them. Everything else is shared: the same
# config.sh, the same $OUT layout, and timings in the same columns, written to bench/bench_db.tsv.
#
#   ./db_stages.sh prepare    per subset: unique sequences, safe labels, taxonomy for tronko-build
#   ./db_stages.sh tree       per subset: a tree per builder (FastTree, RAxML-NG), rooted on the reference
#   ./db_stages.sh build      per subset and builder: tronko-build -l
#   ./db_stages.sh all        the three in order
#
# Finished work is skipped, so a stage can be re-run after a failure or a new subset.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CONFIG=${CONFIG:-$HERE/config.sh}
[ -f "$CONFIG" ] || { echo "no config: $CONFIG (copy config.example.sh)" >&2; exit 1; }
# shellcheck disable=SC1090
. "$CONFIG"

: "${OUT:?set OUT in the config}"
: "${REF_FASTA:?set REF_FASTA in the config}"
: "${PYTHON:=python3}"
: "${FASTTREE:=FastTree}"
: "${RAXML_NG:=raxml-ng}"
: "${TRONKO_BUILD:=tronko-build}"
: "${TRONKO_BUILD_ARGS:=}"
: "${BENCH_THREADS:=4}"
: "${INDEX_SEED:=1}"
: "${TREE_BUILDERS:=fasttree raxml}"     # R2.3 asks for more than one; both read the same prepared MSA
: "${TREE_RAXML_MAX_N:=1000}"            # above this many unique sequences raxml-ng is skipped
: "${TREE_FORCE_RAXML:=0}"               # 1: build with raxml-ng whatever the size
: "${FASTTREE_ARGS:=-nt -gtr -nosupport}"
: "${RAXML_ARGS:=--model GTR+G --search1 --tree pars{1}}"   # one search; the default 20 is far costlier
: "${DB_THREADS:=$BENCH_THREADS}"

SLICES="$OUT/tree_quality/alignments"
SUBSETS="$OUT/tree_quality/subsets"
BENCH="$OUT/tree_quality/bench"
DB="$OUT/tree_quality/db"
DB_TSV="$BENCH/bench_db.tsv"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
die() { echo "error: $*" >&2; exit 1; }
have() { command -v "$1" > /dev/null 2>&1; }

# GNU time, for peak memory. BSD time (macOS) has no -v, so it is tested rather than assumed.
gnu_time() {
    local c
    for c in /usr/bin/time gtime; do
        if have "$c" && "$c" -v true > /dev/null 2>&1; then echo "$c"; return; fi
    done
}
GNU_TIME=$(gnu_time)

# run_timed <tsv> <stage> <tool> <n> <threads> -- <command...>
# Wall clock, CPU and peak RSS per cell, in the same columns as the other timing tables.
run_timed() {
    local tsv=$1 stage=$2 tool=$3 n=$4 threads=$5
    shift 6                                   # the sixth argument is the literal --
    mkdir -p "$(dirname "$tsv")"
    [ -s "$tsv" ] || printf 'stage\ttool\tn\tseed\tthreads\twall_s\tuser_s\tsys_s\tmax_rss_kb\texit\tdate\n' > "$tsv"
    local stats err start end status=0
    stats=$(mktemp); err=$(mktemp)
    start=$(date +%s)
    if [ -n "$GNU_TIME" ]; then
        "$GNU_TIME" -v -o "$stats" "$@" > /dev/null 2> "$err" || status=$?
    else
        "$@" > /dev/null 2> "$err" || status=$?
    fi
    end=$(date +%s)
    local wall user sys rss
    wall=$((end - start))
    user=$(awk -F': ' '/User time/ { print $NF }' "$stats" 2> /dev/null || true)
    sys=$(awk -F': ' '/System time/ { print $NF }' "$stats" 2> /dev/null || true)
    rss=$(awk -F': ' '/Maximum resident set size/ { print $NF }' "$stats" 2> /dev/null || true)
    printf '%s\t%s\t%s\t0\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$stage" "$tool" "$n" "$threads" "$wall" "${user:-NA}" "${sys:-NA}" "${rss:-NA}" "$status" \
        "$(date '+%Y-%m-%d %H:%M:%S')" >> "$tsv"
    [ "$status" -eq 0 ] || { log "$stage/$tool failed (exit $status):"; tail -5 "$err" >&2 || true; }
    rm -f "$stats" "$err"
    return "$status"
}

db_outgroup() { awk -F'\t' 'NR > 1 && $3 == "yes" { print $1; exit }' "$1/labels.tsv"; }

stage_prepare() {
    local f name sub
    compgen -G "$SLICES/*.fasta" > /dev/null || die "no subset alignments yet: run ./run.sh subset-slice"
    for f in "$SLICES"/*.fasta; do
        name=$(basename "$f" .fasta)
        [ -s "$DB/$name/msa.fasta" ] && continue
        sub="$SUBSETS/$name.tsv"
        [ -f "$sub" ] || log "WARNING: no $sub; $name's taxonomy will say unknown"
        mkdir -p "$DB/$name"
        "$PYTHON" "$HERE/prepare_db_inputs.py" --alignment "$f" --subset "$sub" \
            --reference "$REF_FASTA" --out "$DB/$name"
    done
    log "prepared $(find "$DB" -mindepth 1 -maxdepth 1 -type d | wc -l | tr -d ' ') databases in $DB"
}

stage_tree() {
    local d name n builder root outgroup
    compgen -G "$DB/*/msa.fasta" > /dev/null || die "nothing prepared yet: ./db_stages.sh prepare"
    for d in "$DB"/*/; do
        d=${d%/}
        [ -s "$d/msa.fasta" ] || continue
        name=$(basename "$d")
        n=$(grep -c '^>' "$d/msa.fasta")
        outgroup=$(db_outgroup "$d")
        [ -n "$outgroup" ] || die "$name: no reference row in labels.tsv"
        for builder in $TREE_BUILDERS; do
            root="$d/tree_$builder.rooted.nwk"
            [ -s "$root" ] && continue
            case $builder in
                fasttree)
                    have "$FASTTREE" || { log "skip $name fasttree: $FASTTREE not found"; continue; }
                    run_timed "$DB_TSV" tree fasttree "$n" 1 -- \
                        sh -c "$FASTTREE $FASTTREE_ARGS '$d/msa.fasta' > '$d/tree_fasttree.nwk'" || continue
                    ;;
                raxml)
                    have "$RAXML_NG" || { log "skip $name raxml: $RAXML_NG not found"; continue; }
                    if [ "$n" -gt "$TREE_RAXML_MAX_N" ] && [ "$TREE_FORCE_RAXML" != 1 ]; then
                        log "skip $name raxml: $n sequences over TREE_RAXML_MAX_N=$TREE_RAXML_MAX_N"
                        continue
                    fi
                    rm -f "$d"/raxml.raxml.*
                    # shellcheck disable=SC2086
                    run_timed "$DB_TSV" tree raxml "$n" "$DB_THREADS" -- \
                        "$RAXML_NG" --msa "$d/msa.fasta" --prefix "$d/raxml" \
                        --threads "$DB_THREADS" --seed "$INDEX_SEED" $RAXML_ARGS || continue
                    [ -s "$d/raxml.raxml.bestTree" ] || { log "$name: raxml-ng wrote no bestTree"; continue; }
                    cp "$d/raxml.raxml.bestTree" "$d/tree_raxml.nwk"
                    ;;
                *)  die "unknown tree builder: $builder" ;;
            esac
            [ -s "$d/tree_$builder.nwk" ] || { log "$name $builder: no tree written"; continue; }
            "$PYTHON" "$HERE/reroot_newick.py" --tree "$d/tree_$builder.nwk" \
                --outgroup "$outgroup" --out "$root"
        done
    done
    log "timings in $DB_TSV"
}

stage_build() {
    local d name n builder tree target
    compgen -G "$DB/*/msa.fasta" > /dev/null || die "nothing prepared yet: ./db_stages.sh prepare"
    have "$TRONKO_BUILD" || die "$TRONKO_BUILD not found: build it from github.com/lpipes/tronko, or set TRONKO_BUILD"
    for d in "$DB"/*/; do
        d=${d%/}
        name=$(basename "$d")
        n=$(grep -c '^>' "$d/msa.fasta")
        for builder in $TREE_BUILDERS; do
            tree="$d/tree_$builder.rooted.nwk"
            target="$d/tronko_$builder"
            [ -s "$tree" ] || continue
            [ -s "$target/reference_tree.txt" ] && continue
            mkdir -p "$target"
            # shellcheck disable=SC2086
            run_timed "$DB_TSV" db-build "$builder" "$n" "$DB_THREADS" -- \
                "$TRONKO_BUILD" -l -t "$tree" -m "$d/msa.fasta" -x "$d/taxonomy.txt" \
                -d "$target" $TRONKO_BUILD_ARGS || continue
            [ -s "$target/reference_tree.txt" ] || log "$name $builder: tronko-build wrote no reference_tree.txt"
        done
    done
    log "timings in $DB_TSV"
}

stage=${1:-}
case $stage in
    prepare) stage_prepare ;;
    tree)    stage_tree ;;
    build)   stage_build ;;
    all)     stage_prepare; stage_tree; stage_build ;;
    *)       sed -n '2,13p' "$HERE/db_stages.sh"; exit 1 ;;
esac
