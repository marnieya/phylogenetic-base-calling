#!/usr/bin/env bash
# Tree-quality and cost experiment for the revision of the 2026 preprint.
# See README.md in this folder.
#
#   ./run.sh <stage> [arguments]
#
# Stages:
#   preflight                 check tools and paths; report which aligners and tree builders are usable
#   bench-pool                one working pool FASTA from POOL_FASTA (decompressed, length-filtered, deduplicated)
#   bench-draw                deterministic draws of BENCH_NS sequences from the pool, one per N and seed
#   bench-align [N..]         time and measure each aligner on each draw (wall, CPU, peak RSS) -> bench_align.tsv
#   bench-tree [N..]          time and measure each tree builder on the reference-guided alignments -> bench_tree.tsv
#   bench-table               the two TSVs as one cost table per stage, N and tool (for the response letter)
#   meta-header               print the metadata table's column names and stop (they differ between releases)
#   pool-ids                  the ids the pool holds, one per line (so subsets only name sequences we have)
#   subset-index              index the metadata into the groups the subsets are drawn from, and count them
#   subset-select             choose the sequences of every subset (scheme x N x seed) from those groups
#   subset-extract            pull the union of all subsets' sequences out of the pool, in one pass
#   subset-align              align that union against the reference once (reference coordinates kept)
#   subset-slice              cut each subset's alignment out of it, reference first
#
# R3.2 (how far our samples are from the sequences the reference could have held), no tronko needed:
#   r32-candidates            the pool's sequences collected before the database's cutoff, by lineage
#   r32-align                 our samples' ground truth and those candidates, aligned together
#   r32-nearest               per sample: the closest candidate, the distance, the sites that differ
#   subset-prepare            per subset: unique sequences, safe labels, taxonomy for tronko-build
#   subset-tree               per subset: a tree per builder, rooted on the reference
#   db-build                  per subset and builder: tronko-build -l
#   r32-sites [SUBSAMPLE]     accuracy and call rate at those sites, from the calls that already exist
#
# Later stages (subset selection, sequence extraction, one alignment, slicing, tronko-build, tronko-assign,
# calls, figures) follow; see README.md.
#
# Nothing here writes into the preprint's results. Everything is written under $OUT.
# No sequence data belongs in this repository: the pool, draws, alignments and trees stay under $OUT.

set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

die() { echo "error: $*" >&2; exit 1; }
log() { echo "[$(date '+%F %T')] $*" >&2; }

CONFIG=${CONFIG:-$HERE/config.sh}
[ -f "$CONFIG" ] || die "no config: copy $HERE/config.example.sh to $CONFIG and edit it (or set CONFIG=/path/to/config.sh)"
# shellcheck source=/dev/null
. "$CONFIG"

# ---------------------------------------------------------------------------
# Settings (defaults; override in the config)

: "${OUT:?set OUT in the config}"
: "${REF_FASTA:?set REF_FASTA in the config}"
: "${POOL_FASTA:=}"                      # unaligned sequences (.fasta, .fasta.gz or .fasta.zst)
: "${METADATA_TSV:=}"                    # the pool's metadata table (.tsv, .tsv.gz or .tsv.zst)
: "${OUR_LINEAGES:=}"                    # one Pango lineage per line: the Omicron lineages of our samples
: "${INDEX_MAX_PER_GROUP:=50000}"        # candidates kept per group (a uniform random sample of the group)
: "${INDEX_SEED:=1}"                     # seed of that sample
: "${SCHEMES:=all one none}"             # Omicron representation: all our lineages / one sequence / none

# R3.2
: "${R32_SAMPLES:=}"                     # one run id per line (the 65 Omicron runs)
: "${R32_GT_DIR:=}"                      # holds <run>_files/<run>.fasta: the full-depth ground truth
: "${R32_CUTOFF:=2023-08-14}"            # the reference database's date
: "${R32_PER_LINEAGE:=200}"              # candidates kept per lineage
: "${R32_MIN_COVERED:=0.9}"              # a candidate needs an unambiguous base at this fraction of sites
: "${R32_DATE_FIELD:=date_submitted}"    # deposit date: whether a sequence could have been in the database
: "${R32_CALLS:=}"                       # the concatenated _precise call files to score (space separated)
: "${R32_SUBSAMPLE:=sub5}"               # which depth to score
: "${R32_THRESHOLD_DELTA:=1e-5}"         # PP threshold as 1 - delta (the paper's recommended threshold)

: "${BENCH_NS:=100 500 1000 5000}"
: "${BENCH_SEEDS:=1}"                    # one draw per N and seed
: "${BENCH_THREADS:=4}"
: "${BENCH_MIN_LEN:=29000}"              # pool filter: sequences shorter than this are dropped
: "${BENCH_MAX_AMBIG:=0.05}"             # pool filter: maximum fraction of N
: "${BENCH_POOL_LIMIT:=0}"               # >0: stop reading the source after this many kept sequences (trial pool)
: "${BENCH_RAXML_MAX_N:=1000}"           # above this, raxml-ng is skipped unless BENCH_FORCE_RAXML=1
: "${BENCH_FORCE_RAXML:=0}"

: "${PYTHON:=python3}"
: "${SEQTK:=seqtk}"
: "${MAFFT:=mafft}"
: "${NEXTCLADE:=nextclade}"
: "${FAMSA:=famsa}"
: "${FASTTREE:=FastTree}"
: "${RAXML_NG:=raxml-ng}"
: "${IQTREE:=iqtree2}"
: "${TRONKO_BUILD:=tronko-build}"        # public tronko: github.com/lpipes/tronko
: "${TRONKO_ASSIGN:=tronko-assign}"
: "${TRONKO_BUILD_ARGS:=}"               # extra arguments for tronko-build, if any

: "${TREE_BUILDERS:=fasttree raxml}"     # R2.3 asks for more than one; both read the same prepared MSA
: "${TREE_RAXML_MAX_N:=1000}"            # above this many unique sequences raxml-ng is skipped
: "${TREE_FORCE_RAXML:=0}"               # 1: build with raxml-ng whatever the size
: "${FASTTREE_ARGS:=-nt -gtr -nosupport}"
: "${RAXML_ARGS:=--model GTR+G --search1 --tree pars{1}}"   # one search; the default 20 is far costlier
: "${DB_THREADS:=$BENCH_THREADS}"

BENCH=$OUT/tree_quality/bench
INDEX=$OUT/tree_quality/index
SUBSETS=$OUT/tree_quality/subsets
POOL_IDS=$OUT/tree_quality/pool_ids.txt
UNION=$OUT/tree_quality/union
SLICES=$OUT/tree_quality/alignments
R32=$OUT/tree_quality/r32
DB=$OUT/tree_quality/db
POOL=$BENCH/pool/pool.fasta
DRAWS=$BENCH/draws
ALIGN=$BENCH/align
TREES=$BENCH/trees
ALIGN_TSV=$BENCH/bench_align.tsv
TREE_TSV=$BENCH/bench_tree.tsv
DB_TSV=$BENCH/bench_db.tsv

have() { command -v "$1" >/dev/null 2>&1; }

# GNU time gives peak RSS; without it we still get wall-clock time.
GNU_TIME=
for c in /usr/bin/time gtime; do
    if "$c" -v true >/dev/null 2>&1; then GNU_TIME=$c; break; fi
done

# run_timed <tsv> <stage> <tool> <n> <seed> <threads> -- <command...>
# Appends one row: stage tool n seed threads wall_s user_s sys_s max_rss_kb exit_code date
run_timed() {
    local tsv=$1 stage=$2 tool=$3 n=$4 seed=$5 threads=$6; shift 7   # the 7th argument is --
    local tmp; tmp=$(mktemp)
    local start end wall user sys rss code=0
    start=$(date +%s.%N)
    if [ -n "$GNU_TIME" ]; then
        "$GNU_TIME" -v -o "$tmp" "$@" >/dev/null 2>"$tmp.err" || code=$?
        user=$(awk -F': ' '/User time/{print $2}' "$tmp" 2>/dev/null || echo NA)
        sys=$(awk -F': ' '/System time/{print $2}' "$tmp" 2>/dev/null || echo NA)
        rss=$(awk -F': ' '/Maximum resident set size/{print $2}' "$tmp" 2>/dev/null || echo NA)
    else
        "$@" >/dev/null 2>"$tmp.err" || code=$?
        user=NA; sys=NA; rss=NA
    fi
    end=$(date +%s.%N)
    wall=$(awk -v a="$start" -v b="$end" 'BEGIN{printf "%.1f", b-a}')
    if [ "$code" != 0 ]; then
        log "FAILED ($code): $tool N=$n seed=$seed -- last stderr lines:"
        tail -3 "$tmp.err" >&2 || true
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$stage" "$tool" "$n" "$seed" "$threads" "$wall" "${user:-NA}" "${sys:-NA}" "${rss:-NA}" "$code" "$(date '+%F %T')" \
        >> "$tsv"
    rm -f "$tmp" "$tmp.err"
}

# done_row <tsv> <stage> <tool> <n> <seed>: a successful row for this cell exists already
done_row() {
    local tsv=$1 stage=$2 tool=$3 n=$4 seed=$5
    [ -f "$tsv" ] || return 1
    awk -F'\t' -v s="$stage" -v t="$tool" -v n="$n" -v d="$seed" \
        '$1==s && $2==t && $3==n && $4==d && $10==0 {found=1} END{exit !found}' "$tsv"
}

header_align() {
    [ -s "$ALIGN_TSV" ] || printf 'stage\ttool\tn\tseed\tthreads\twall_s\tuser_s\tsys_s\tmax_rss_kb\texit\tdate\n' > "$ALIGN_TSV"
}
header_tree() {
    [ -s "$TREE_TSV" ] || printf 'stage\ttool\tn\tseed\tthreads\twall_s\tuser_s\tsys_s\tmax_rss_kb\texit\tdate\n' > "$TREE_TSV"
}

header_db() {
    [ -s "$DB_TSV" ] || printf 'stage\ttool\tn\tseed\tthreads\twall_s\tuser_s\tsys_s\tmax_rss_kb\texit\tdate\n' > "$DB_TSV"
}

# stale <target> <dependency...>: true when the target is missing or older than any dependency.
# Skipping finished work is what makes these stages re-runnable, but skipping work whose inputs have since
# changed silently answers the old question: an r32 re-run after the deposit-date fix reused the candidate
# set it was meant to replace, and the numbers came back unchanged.
stale() {
    local target=$1 dep; shift
    [ -s "$target" ] || return 0
    for dep in "$@"; do
        [ -e "$dep" ] || continue
        if [ -d "$dep" ]; then
            if [ -n "$(find "$dep" -newer "$target" -print -quit 2>/dev/null)" ]; then return 0; fi
        elif [ "$dep" -nt "$target" ]; then
            return 0
        fi
    done
    return 1
}

# ---------------------------------------------------------------------------

stage_preflight() {
    log "config: $CONFIG"
    log "OUT=$OUT"
    [ -f "$REF_FASTA" ] || die "REF_FASTA not found: $REF_FASTA"
    local reflen
    reflen=$(grep -v '^>' "$REF_FASTA" | tr -d '\n\r' | wc -c | tr -d ' ')
    log "reference: $REF_FASTA ($reflen bases)"
    if [ -n "$POOL_FASTA" ]; then
        [ -f "$POOL_FASTA" ] || die "POOL_FASTA not found: $POOL_FASTA"
        log "pool source: $POOL_FASTA"
    else
        log "POOL_FASTA is not set: bench-pool will not run"
    fi
    if [ -n "$GNU_TIME" ]; then log "GNU time: $GNU_TIME (peak RSS recorded)"
    else log "no GNU time found: wall-clock only, no peak RSS"; fi
    echo
    printf '%-12s %-8s %s\n' tool present path
    local missing=""
    for t in "$SEQTK" "$MAFFT" "$NEXTCLADE" "$FAMSA" "$FASTTREE" "$RAXML_NG" "$IQTREE" \
             "$TRONKO_BUILD" "$TRONKO_ASSIGN" zstd; do
        if have "$t"; then printf '%-14s %-8s %s\n' "$t" yes "$(command -v "$t")"
        else printf '%-14s %-8s %s\n' "$t" NO -; missing="$missing $t"; fi
    done
    if [ -n "$missing" ]; then
        echo
        log "missing:$missing"
        log "conda packages: conda install -c bioconda fasttree raxml-ng famsa nextclade"
        log "tronko is built from source: github.com/lpipes/tronko (tronko-build, tronko-assign)"
    fi
    echo
    log "aligners that bench-align will use: $(aligners | tr '\n' ' ')"
    log "tree builders that bench-tree will use: $(tree_builders | tr '\n' ' ')"
}

aligners() {
    have "$MAFFT" && echo mafft-addfragments
    have "$NEXTCLADE" && echo nextclade
    have "$FAMSA" && echo famsa-denovo
}

tree_builders() {
    have "$FASTTREE" && echo fasttree
    have "$RAXML_NG" && echo raxml-ng
    have "$IQTREE" && echo iqtree
}

stage_bench_pool() {
    [ -n "$POOL_FASTA" ] || die "set POOL_FASTA in the config"
    have "$SEQTK" || die "seqtk not found (set SEQTK)"
    mkdir -p "$(dirname "$POOL")"
    if [ -s "$POOL" ]; then
        log "pool exists: $POOL ($(grep -c '^>' "$POOL") sequences); delete it to rebuild"
        return
    fi
    log "building the working pool from $POOL_FASTA (min length $BENCH_MIN_LEN, max N fraction $BENCH_MAX_AMBIG)"
    local cat_cmd
    case "$POOL_FASTA" in
        *.zst) have zstdcat || die "zstdcat not found"; cat_cmd="zstdcat" ;;
        *.gz)  cat_cmd="gzip -dc" ;;
        *)     cat_cmd="cat" ;;
    esac
    # SIGPIPE from the decompressor when --limit stops the reader early is expected
    $cat_cmd "$POOL_FASTA" 2>/dev/null | "$PYTHON" "$HERE/filter_pool.py" \
        --min-length "$BENCH_MIN_LEN" --max-ambig "$BENCH_MAX_AMBIG" --limit "$BENCH_POOL_LIMIT" \
        --out "$POOL" --report "$BENCH/pool/pool_report.txt" || true
    [ -s "$POOL" ] || die "the pool is empty: check POOL_FASTA and the filters"
    log "pool: $(grep -c '^>' "$POOL") sequences -> $POOL"
    cat "$BENCH/pool/pool_report.txt" >&2
}

stage_bench_draw() {
    [ -s "$POOL" ] || die "no pool yet: run bench-pool"
    have "$SEQTK" || die "seqtk not found (set SEQTK)"
    mkdir -p "$DRAWS"
    local total; total=$(grep -c '^>' "$POOL")
    for n in $BENCH_NS; do
        [ "$n" -le "$total" ] || { log "skip N=$n: the pool has only $total sequences"; continue; }
        for seed in $BENCH_SEEDS; do
            local f=$DRAWS/draw_n${n}_s${seed}.fasta
            if [ -s "$f" ]; then log "draw exists: $(basename "$f")"; continue; fi
            "$SEQTK" sample -s"$seed" "$POOL" "$n" > "$f.part"
            mv "$f.part" "$f"
            log "draw N=$n seed=$seed -> $(grep -c '^>' "$f") sequences"
        done
    done
}

# One reference-guided alignment per draw is also the input of bench-tree.
align_out() { echo "$ALIGN/aln_${1}_n${2}_s${3}.fasta"; }

stage_bench_align() {
    local ns=${*:-$BENCH_NS}
    mkdir -p "$ALIGN"; header_align
    for n in $ns; do
        for seed in $BENCH_SEEDS; do
            local draw=$DRAWS/draw_n${n}_s${seed}.fasta
            [ -s "$draw" ] || { log "no draw for N=$n seed=$seed (run bench-draw)"; continue; }
            for tool in $(aligners); do
                if done_row "$ALIGN_TSV" align "$tool" "$n" "$seed"; then
                    log "done already: align $tool N=$n seed=$seed"; continue
                fi
                local out; out=$(align_out "$tool" "$n" "$seed")
                log "align $tool N=$n seed=$seed (threads $BENCH_THREADS)"
                case $tool in
                    mafft-addfragments)
                        # reference-guided: keeps the reference's coordinates, drops insertions
                        run_timed "$ALIGN_TSV" align "$tool" "$n" "$seed" "$BENCH_THREADS" -- \
                            sh -c "'$MAFFT' --thread $BENCH_THREADS --6merpair --keeplength --addfragments '$draw' '$REF_FASTA' > '$out'"
                        ;;
                    nextclade)
                        run_timed "$ALIGN_TSV" align "$tool" "$n" "$seed" "$BENCH_THREADS" -- \
                            "$NEXTCLADE" run --jobs "$BENCH_THREADS" --input-ref "$REF_FASTA" \
                                --output-fasta "$out" --silent "$draw"
                        ;;
                    famsa-denovo)
                        # de novo, for the cost comparison only: its columns are not the reference's
                        run_timed "$ALIGN_TSV" align "$tool" "$n" "$seed" "$BENCH_THREADS" -- \
                            "$FAMSA" -t "$BENCH_THREADS" "$draw" "$out"
                        ;;
                esac
                [ -s "$out" ] && check_alignment "$tool" "$out"
            done
        done
    done
    log "wrote $ALIGN_TSV"
}

# Reference-guided output must keep the reference's length; report what we got either way.
check_alignment() {
    local tool=$1 f=$2
    local reflen cols nseq
    reflen=$(grep -v '^>' "$REF_FASTA" | tr -d '\n\r' | wc -c | tr -d ' ')
    cols=$("$PYTHON" -c "
import sys
f=open(sys.argv[1]); n=0; L=None; cur=0
for line in f:
    if line.startswith('>'):
        if L is None and n: L=cur
        n+=1; cur=0
    else: cur+=len(line.strip())
print(L if L is not None else cur)" "$f")
    nseq=$(grep -c '^>' "$f")
    case $tool in
        mafft-addfragments|nextclade)
            if [ "$cols" != "$reflen" ]; then
                log "WARNING: $tool output has $cols columns, reference has $reflen"
            else
                log "  $tool: $nseq sequences, $cols columns (reference coordinates kept)"
            fi ;;
        *) log "  $tool: $nseq sequences, $cols columns (de novo coordinates)" ;;
    esac
}

stage_bench_tree() {
    local ns=${*:-$BENCH_NS}
    mkdir -p "$TREES"; header_tree
    for n in $ns; do
        for seed in $BENCH_SEEDS; do
            # trees are built from the reference-guided alignment (mafft first, nextclade otherwise)
            local aln=""
            for t in mafft-addfragments nextclade; do
                local cand; cand=$(align_out "$t" "$n" "$seed")
                [ -s "$cand" ] && { aln=$cand; break; }
            done
            [ -n "$aln" ] || { log "no reference-guided alignment for N=$n seed=$seed (run bench-align)"; continue; }
            for tool in $(tree_builders); do
                if [ "$tool" = raxml-ng ] && [ "$n" -gt "$BENCH_RAXML_MAX_N" ] && [ "$BENCH_FORCE_RAXML" != 1 ]; then
                    log "skip raxml-ng at N=$n (> BENCH_RAXML_MAX_N=$BENCH_RAXML_MAX_N; set BENCH_FORCE_RAXML=1 to run it)"
                    continue
                fi
                if done_row "$TREE_TSV" tree "$tool" "$n" "$seed"; then
                    log "done already: tree $tool N=$n seed=$seed"; continue
                fi
                local pre=$TREES/tree_${tool}_n${n}_s${seed}
                log "tree $tool N=$n seed=$seed (threads $BENCH_THREADS)"
                case $tool in
                    fasttree)
                        run_timed "$TREE_TSV" tree "$tool" "$n" "$seed" 1 -- \
                            sh -c "'$FASTTREE' -nt -gtr '$aln' > '$pre.nwk'" ;;
                    raxml-ng)
                        rm -f "$pre".raxml.*
                        run_timed "$TREE_TSV" tree "$tool" "$n" "$seed" "$BENCH_THREADS" -- \
                            "$RAXML_NG" --search --msa "$aln" --model GTR+G --tree pars{1} \
                                --threads "$BENCH_THREADS" --seed "$seed" --prefix "$pre" --redo ;;
                    iqtree)
                        run_timed "$TREE_TSV" tree "$tool" "$n" "$seed" "$BENCH_THREADS" -- \
                            "$IQTREE" -s "$aln" -m GTR+G -T "$BENCH_THREADS" -seed "$seed" -pre "$pre" -fast -quiet ;;
                esac
            done
        done
    done
    log "wrote $TREE_TSV"
}

stage_bench_table() {
    [ -s "$ALIGN_TSV" ] || die "no $ALIGN_TSV yet"
    "$PYTHON" "$HERE/bench_table.py" --align "$ALIGN_TSV" --tree "$TREE_TSV" \
        --out "$BENCH/cost_table.tsv"
    log "wrote $BENCH/cost_table.tsv"
    cat "$BENCH/cost_table.tsv"
}

# ---------------------------------------------------------------------------
# Subsets: which sequences each reference is built from.
#
#   our_<lineage>   the 34 Omicron lineages of our samples, one group each
#   omicron_other   Omicron outside those lineages (the "one Omicron sequence" subsets draw from here)
#   alpha/beta/gamma/delta   the backbone every subset is filled up with, in equal parts
#
# The three representation levels (user, 2026-12-24): all our lineages present / one Omicron sequence /
# no Omicron at all. In every case the remaining slots are non-Omicron, so the three differ only in how
# much of Omicron the reference contains.

stage_meta_header() {
    [ -n "$METADATA_TSV" ] || die "set METADATA_TSV in the config"
    [ -f "$METADATA_TSV" ] || die "METADATA_TSV not found: $METADATA_TSV"
    "$PYTHON" "$HERE/metadata_index.py" --metadata "$METADATA_TSV" \
        --our-lineages /dev/null --out /dev/null --show-header
}

stage_subset_select() {
    [ -s "$INDEX/group_counts.tsv" ] || die "no index yet: run subset-index"
    [ -n "$OUR_LINEAGES" ] || die "set OUR_LINEAGES in the config"
    mkdir -p "$SUBSETS"
    "$PYTHON" "$HERE/select_subsets.py" --index "$INDEX" --out "$SUBSETS" \
        --our-lineages "$OUR_LINEAGES" --ns "$BENCH_NS" --seeds "$BENCH_SEEDS" --schemes "$SCHEMES"
    log "wrote $SUBSETS (one id list per subset, plus subsets_summary.tsv and subsets_report.txt)"
}

stage_subset_extract() {
    [ -d "$SUBSETS" ] || die "no subsets yet: run subset-select"
    [ -n "$POOL_FASTA" ] || die "set POOL_FASTA in the config"
    mkdir -p "$UNION"
    if ! stale "$UNION/union.fasta" "$SUBSETS"; then
        log "union is up to date: $UNION/union.fasta ($(grep -c '^>' "$UNION/union.fasta") sequences)"
        return
    fi
    "$PYTHON" "$HERE/extract_sequences.py" --subsets "$SUBSETS" --pool "$POOL_FASTA" \
        --out "$UNION/union.fasta.part" --report "$UNION/extract_report.txt"
    mv "$UNION/union.fasta.part" "$UNION/union.fasta"
    log "wrote $UNION/union.fasta"
}

# One alignment for every subset: same aligner, same reference, same columns.
stage_subset_align() {
    [ -s "$UNION/union.fasta" ] || die "no union yet: run subset-extract"
    have "$MAFFT" || die "mafft not found (set MAFFT)"
    local out=$UNION/union_aln.fasta
    if ! stale "$out" "$UNION/union.fasta"; then
        log "alignment is up to date: $out"
        return
    fi
    log "aligning $(grep -c '^>' "$UNION/union.fasta") sequences against $REF_FASTA (threads $BENCH_THREADS)"
    mkdir -p "$BENCH"; header_align
    local n; n=$(grep -c '^>' "$UNION/union.fasta")
    run_timed "$ALIGN_TSV" align-union mafft-addfragments "$n" 0 "$BENCH_THREADS" -- \
        sh -c "'$MAFFT' --thread $BENCH_THREADS --6merpair --keeplength --addfragments \
               '$UNION/union.fasta' '$REF_FASTA' > '$out.part'"
    [ -s "$out.part" ] || die "mafft produced nothing; see the row in $ALIGN_TSV"
    mv "$out.part" "$out"
    check_alignment mafft-addfragments "$out"
    log "wrote $out (its timing is in $ALIGN_TSV, stage align-union)"
}

stage_subset_slice() {
    [ -s "$UNION/union_aln.fasta" ] || die "no alignment yet: run subset-align"
    mkdir -p "$SLICES"
    "$PYTHON" "$HERE/slice_alignment.py" --alignment "$UNION/union_aln.fasta" \
        --subsets "$SUBSETS" --reference "$REF_FASTA" --out "$SLICES"
    log "wrote $SLICES (one alignment per subset, plus slices_summary.tsv)"
}

# The reference's sanitised label, which is what the tree is rooted on.
db_outgroup() { awk -F'\t' 'NR > 1 && $3 == "yes" { print $1; exit }' "$1/labels.tsv"; }

# Unique sequences, Newick-safe labels and a taxonomy: the files tronko-build reads, alongside a tree.
stage_subset_prepare() {
    local f name sub
    compgen -G "$SLICES/*.fasta" >/dev/null || die "no subset alignments yet: run subset-slice"
    for f in "$SLICES"/*.fasta; do
        name=$(basename "$f" .fasta)
        sub="$SUBSETS/$name.tsv"
        stale "$DB/$name/msa.fasta" "$f" "$sub" || continue
        [ -f "$sub" ] || log "WARNING: no $sub; $name's taxonomy will say unknown"
        mkdir -p "$DB/$name"
        "$PYTHON" "$HERE/prepare_db_inputs.py" --alignment "$f" --subset "$sub" \
            --reference "$REF_FASTA" --out "$DB/$name"
    done
    log "prepared $(find "$DB" -mindepth 1 -maxdepth 1 -type d 2>/dev/null | wc -l | tr -d ' ') databases in $DB"
}

# A tree per subset per builder, rooted on the reference: tronko-build needs a rooted tree, and neither
# FastTree nor RAxML-NG gives one.
stage_subset_tree() {
    local d name n builder root outgroup
    compgen -G "$DB/*/msa.fasta" >/dev/null || die "nothing prepared yet: run subset-prepare"
    mkdir -p "$BENCH"; header_db
    for d in "$DB"/*/; do
        d=${d%/}
        [ -s "$d/msa.fasta" ] || continue
        name=$(basename "$d")
        n=$(grep -c '^>' "$d/msa.fasta")
        outgroup=$(db_outgroup "$d")
        [ -n "$outgroup" ] || die "$name: no reference row in labels.tsv"
        for builder in $TREE_BUILDERS; do
            root="$d/tree_$builder.rooted.nwk"
            stale "$root" "$d/msa.fasta" || continue
            case $builder in
                fasttree)
                    have "$FASTTREE" || { log "skip $name fasttree: $FASTTREE not found"; continue; }
                    run_timed "$DB_TSV" tree fasttree "$n" 0 1 -- \
                        sh -c "'$FASTTREE' $FASTTREE_ARGS '$d/msa.fasta' > '$d/tree_fasttree.nwk'"
                    ;;
                raxml)
                    have "$RAXML_NG" || { log "skip $name raxml: $RAXML_NG not found"; continue; }
                    if [ "$n" -gt "$TREE_RAXML_MAX_N" ] && [ "$TREE_FORCE_RAXML" != 1 ]; then
                        log "skip $name raxml: $n sequences over TREE_RAXML_MAX_N=$TREE_RAXML_MAX_N"
                        continue
                    fi
                    rm -f "$d"/raxml.raxml.*
                    # shellcheck disable=SC2086
                    run_timed "$DB_TSV" tree raxml "$n" 0 "$DB_THREADS" -- \
                        "$RAXML_NG" --msa "$d/msa.fasta" --prefix "$d/raxml" \
                        --threads "$DB_THREADS" --seed "$INDEX_SEED" $RAXML_ARGS
                    [ -s "$d/raxml.raxml.bestTree" ] || { log "$name: raxml-ng wrote no bestTree"; continue; }
                    cp "$d/raxml.raxml.bestTree" "$d/tree_raxml.nwk"
                    ;;
                *)  die "unknown tree builder: $builder (TREE_BUILDERS)" ;;
            esac
            [ -s "$d/tree_$builder.nwk" ] || { log "$name $builder: no tree written"; continue; }
            "$PYTHON" "$HERE/reroot_newick.py" --tree "$d/tree_$builder.nwk" \
                --outgroup "$outgroup" --out "$root"
        done
    done
    log "timings in $DB_TSV"
}

stage_db_build() {
    local d name n builder tree target
    compgen -G "$DB/*/msa.fasta" >/dev/null || die "nothing prepared yet: run subset-prepare"
    have "$TRONKO_BUILD" || die "$TRONKO_BUILD not found: build it from github.com/lpipes/tronko, or set TRONKO_BUILD"
    mkdir -p "$BENCH"; header_db
    for d in "$DB"/*/; do
        d=${d%/}
        name=$(basename "$d")
        n=$(grep -c '^>' "$d/msa.fasta")
        for builder in $TREE_BUILDERS; do
            tree="$d/tree_$builder.rooted.nwk"
            target="$d/tronko_$builder"
            [ -s "$tree" ] || continue
            stale "$target/reference_tree.txt" "$tree" "$d/msa.fasta" "$d/taxonomy.txt" || continue
            mkdir -p "$target"
            # shellcheck disable=SC2086
            run_timed "$DB_TSV" db-build "$builder" "$n" 0 "$DB_THREADS" -- \
                "$TRONKO_BUILD" -l -t "$tree" -m "$d/msa.fasta" -x "$d/taxonomy.txt" \
                -d "$target" $TRONKO_BUILD_ARGS
            [ -s "$target/reference_tree.txt" ] || log "$name $builder: tronko-build wrote no reference_tree.txt"
        done
    done
    log "timings in $DB_TSV"
}

stage_r32_candidates() {
    [ -s "$INDEX/group_counts.tsv" ] || die "no index yet: run subset-index"
    mkdir -p "$R32/ids"
    "$PYTHON" "$HERE/r32_candidates.py" --index "$INDEX" --out "$R32/ids" \
        --cutoff "$R32_CUTOFF" --per-lineage "$R32_PER_LINEAGE" --date-field "$R32_DATE_FIELD" --seed "$INDEX_SEED"
}

# Our ground-truth genomes and the reference-era candidates go through one alignment, so the distances
# between them are not an artefact of two different alignments.
stage_r32_align() {
    [ -s "$R32/ids/subset_r32_candidates.tsv" ] || die "no candidates yet: run r32-candidates"
    [ -n "$R32_SAMPLES" ] || die "set R32_SAMPLES in the config (one run id per line)"
    [ -f "$R32_SAMPLES" ] || die "R32_SAMPLES not found: $R32_SAMPLES"
    [ -n "$R32_GT_DIR" ] || die "set R32_GT_DIR in the config"
    have "$MAFFT" || die "mafft not found (set MAFFT)"
    mkdir -p "$R32"

    if stale "$R32/candidates.fasta" "$R32/ids/subset_r32_candidates.tsv"; then
        # a candidate the pool lacks only shrinks the comparison set, so this one does not stop on it
        "$PYTHON" "$HERE/extract_sequences.py" --subsets "$R32/ids" --pool "$POOL_FASTA" \
            --out "$R32/candidates.fasta.part" --report "$R32/extract_report.txt" --allow-missing
        mv "$R32/candidates.fasta.part" "$R32/candidates.fasta"
        log "candidates extracted: $(grep -c '^>' "$R32/candidates.fasta") (see $R32/extract_report.txt)"
    fi

    # the ground truth of each sample, renamed to the run id
    if stale "$R32/samples_gt.fasta" "$R32_SAMPLES"; then
        : > "$R32/samples_gt.fasta.part"
        local run gt found=0 absent=0
        while read -r run; do
            [ -n "$run" ] || continue
            gt=$R32_GT_DIR/${run}_files/${run}.fasta
            if [ -s "$gt" ]; then
                { printf '>%s\n' "$run"; grep -v '^>' "$gt" | tr -d '\n\r'; printf '\n'; } \
                    >> "$R32/samples_gt.fasta.part"
                found=$((found + 1))
            else
                log "WARNING: no ground truth for $run at $gt"
                absent=$((absent + 1))
            fi
        done < "$R32_SAMPLES"
        mv "$R32/samples_gt.fasta.part" "$R32/samples_gt.fasta"
        log "ground truth: $found found, $absent missing"
    fi

    local out=$R32/r32_aln.fasta
    if ! stale "$out" "$R32/candidates.fasta" "$R32/samples_gt.fasta"; then
        log "alignment is up to date: $out"
        return
    fi
    cat "$R32/samples_gt.fasta" "$R32/candidates.fasta" > "$R32/to_align.fasta"
    log "aligning $(grep -c '^>' "$R32/to_align.fasta") sequences (threads $BENCH_THREADS)"
    mkdir -p "$BENCH"; header_align
    local n; n=$(grep -c '^>' "$R32/to_align.fasta")
    run_timed "$ALIGN_TSV" align-r32 mafft-addfragments "$n" 0 "$BENCH_THREADS" -- \
        sh -c "'$MAFFT' --thread $BENCH_THREADS --6merpair --keeplength --addfragments \
               '$R32/to_align.fasta' '$REF_FASTA' > '$out.part'"
    [ -s "$out.part" ] || die "mafft produced nothing; see the row in $ALIGN_TSV"
    mv "$out.part" "$out"
    check_alignment mafft-addfragments "$out"
}

stage_r32_nearest() {
    [ -s "$R32/r32_aln.fasta" ] || die "no alignment yet: run r32-align"
    "$PYTHON" "$HERE/r32_nearest.py" --alignment "$R32/r32_aln.fasta" \
        --samples "$R32_SAMPLES" --reference "$REF_FASTA" \
        --candidate-metadata "$R32/ids/subset_r32_candidates.tsv" \
        --min-covered "$R32_MIN_COVERED" --out "$R32/out"
    log "wrote $R32/out (nearest.tsv, distinguishing_sites.tsv, nearest_report.txt)"
}

stage_r32_sites() {
    local subsample=${1:-$R32_SUBSAMPLE}
    [ -s "$R32/out/distinguishing_sites.tsv" ] || die "no sites yet: run r32-nearest"
    [ -n "$R32_CALLS" ] || die "set R32_CALLS in the config (the concatenated _precise call files)"
    # shellcheck disable=SC2086
    set -- $R32_CALLS
    for f in "$@"; do [ -f "$f" ] || die "call file not found: $f"; done
    "$PYTHON" "$HERE/r32_sites.py" --sites "$R32/out/distinguishing_sites.tsv" \
        --calls "$@" --subsample "$subsample" --threshold-delta "$R32_THRESHOLD_DELTA" \
        --out "$R32/out"
}

stage_pool_ids() {
    [ -n "$POOL_FASTA" ] || die "set POOL_FASTA in the config"
    [ -f "$POOL_FASTA" ] || die "POOL_FASTA not found: $POOL_FASTA"
    mkdir -p "$(dirname "$POOL_IDS")"
    if [ -s "$POOL_IDS" ]; then
        log "ids exist: $POOL_IDS ($(wc -l < "$POOL_IDS" | tr -d ' ')); delete it to rebuild"
        return
    fi
    local cat_cmd
    case "$POOL_FASTA" in
        *.zst) have zstdcat || die "zstdcat not found"; cat_cmd="zstdcat" ;;
        *.gz)  cat_cmd="gzip -dc" ;;
        *)     cat_cmd="cat" ;;
    esac
    log "reading the ids of $POOL_FASTA (one pass)"
    $cat_cmd "$POOL_FASTA" | grep '^>' | sed 's/^>//' | awk '{print $1}' > "$POOL_IDS.part"
    mv "$POOL_IDS.part" "$POOL_IDS"
    log "the pool holds $(wc -l < "$POOL_IDS" | tr -d ' ') sequences -> $POOL_IDS"
}

stage_subset_index() {
    [ -n "$METADATA_TSV" ] || die "set METADATA_TSV in the config"
    [ -f "$METADATA_TSV" ] || die "METADATA_TSV not found: $METADATA_TSV"
    [ -n "$OUR_LINEAGES" ] || die "set OUR_LINEAGES in the config (one Pango lineage per line)"
    [ -f "$OUR_LINEAGES" ] || die "OUR_LINEAGES not found: $OUR_LINEAGES"
    mkdir -p "$INDEX"
    log "indexing $METADATA_TSV (one pass; metadata only, no sequences)"
    local pool_opt=""
    if [ -s "$POOL_IDS" ]; then
        pool_opt="--pool-ids $POOL_IDS"
        log "candidates restricted to the $(wc -l < "$POOL_IDS" | tr -d ' ') ids the pool holds"
    else
        log "NOTE: $POOL_IDS does not exist (run pool-ids first); candidates are not checked against the pool"
    fi
    # shellcheck disable=SC2086
    "$PYTHON" "$HERE/metadata_index.py" --metadata "$METADATA_TSV" \
        --our-lineages "$OUR_LINEAGES" --out "$INDEX" \
        --max-per-group "$INDEX_MAX_PER_GROUP" --seed "$INDEX_SEED" $pool_opt
    log "wrote $INDEX/group_counts.tsv and the per-group candidate lists"
    log "check before going on: can beta and gamma fill a quarter of N=5000 each?"
}

# ---------------------------------------------------------------------------

usage() { sed -n '2,22p' "$0" >&2; exit 2; }

[ $# -ge 1 ] || usage
stage=$1; shift
mkdir -p "$BENCH"
case $stage in
    preflight)    stage_preflight ;;
    bench-pool)   stage_bench_pool ;;
    bench-draw)   stage_bench_draw ;;
    bench-align)  stage_bench_align "$@" ;;
    bench-tree)   stage_bench_tree "$@" ;;
    bench-table)  stage_bench_table ;;
    meta-header)  stage_meta_header ;;
    pool-ids)     stage_pool_ids ;;
    subset-index) stage_subset_index ;;
    subset-select) stage_subset_select ;;
    subset-extract) stage_subset_extract ;;
    subset-align) stage_subset_align ;;
    subset-slice) stage_subset_slice ;;
    subset-prepare) stage_subset_prepare ;;
    subset-tree)  stage_subset_tree ;;
    db-build)     stage_db_build ;;
    r32-candidates) stage_r32_candidates ;;
    r32-align)    stage_r32_align ;;
    r32-nearest)  stage_r32_nearest ;;
    r32-sites)    stage_r32_sites "$@" ;;
    *)            echo "unknown stage: $stage" >&2; usage ;;
esac
