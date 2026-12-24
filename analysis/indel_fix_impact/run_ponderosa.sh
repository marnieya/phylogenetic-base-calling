#!/bin/bash
# Indel-fix impact analysis on ponderosa. Writes ONLY under $OUT; the original
# sample dirs and concatenated call files are read, never modified (recall.py
# checks this and fails loudly if any original file's size or mtime changed).
#
# Usage: run_ponderosa.sh [step...]     steps: scan recall compare summarize (default: all)
# Override any variable below from the environment, e.g. JOBS=16 ./run_ponderosa.sh scan
set -euo pipefail

HOME_PATH=${HOME_PATH:-/space/s1/marniella/phylogenetic-base-calling}
REAL_ROOT=${REAL_ROOT:-${HOME_PATH}/sra_raw_read_results_bed_dupest}
SIM_ROOT=${SIM_ROOT:-${HOME_PATH}/gisaid_sim_read_results}
OUT=${OUT:-${HOME_PATH}/indel_fix_impact_$(date +%Y-%m-%d)}
# needs position_masks_metadata.csv and position_regions_metadata.csv (copy from the data dir's reference/)
METADATA_DIR=${METADATA_DIR:-${HOME_PATH}/metadata}
PYTHON=${PYTHON:-python3}          # 3.10+ with numpy (and matplotlib for `summarize`)
JOBS=${JOBS:-8}
# real-data subsample depths in the analysis; full depth is always included
SUB_DEPTHS=${SUB_DEPTHS:-sub0.8,sub1,sub3,sub5,sub10,sub20}
BEFORE_REF=${BEFORE_REF:-preprint-2026}
AFTER_REF=${AFTER_REF:-HEAD}

HERE=$(cd "$(dirname "$0")" && pwd)
steps=("$@"); [[ ${#steps[@]} -eq 0 ]] && steps=(scan recall compare summarize)
mkdir -p "${OUT}"
echo "output: ${OUT}"

for step in "${steps[@]}"; do
case ${step} in
scan)
	${PYTHON} "${HERE}/scan_pileups.py" --out "${OUT}/scan" --jobs "${JOBS}" --sub-depths "${SUB_DEPTHS}" \
		--real-dirs "${REAL_ROOT}"/SRR*_files --sim-dirs "${SIM_ROOT}"/*_files ;;
recall)
	${PYTHON} "${HERE}/recall.py" --scan-dir "${OUT}/scan" --out "${OUT}" --jobs "${JOBS}" \
		--python "$(command -v ${PYTHON})" --before-ref "${BEFORE_REF}" --after-ref "${AFTER_REF}" \
		--protect "${REAL_ROOT}"/all_calls_pr_scaling*_precise.txt "${SIM_ROOT}"/all_calls_pr_scaling*_precise.txt ;;
compare)
	${PYTHON} "${HERE}/compare_calls.py" --out "${OUT}" --scan-dir "${OUT}/scan" \
		--real-concat-dir "${REAL_ROOT}" --sim-concat-dir "${SIM_ROOT}" ;;
summarize)
	${PYTHON} "${HERE}/summarize_metrics.py" run --real-dir "${REAL_ROOT}" --sim-dir "${SIM_ROOT}" \
		--metadata-dir "${METADATA_DIR}" --out "${OUT}/summaries/original"
	${PYTHON} "${HERE}/summarize_metrics.py" run --real-dir "${OUT}/revised_concat/real" \
		--sim-dir "${OUT}/revised_concat/sim" --suffix __REVISED \
		--metadata-dir "${METADATA_DIR}" --out "${OUT}/summaries/revised"
	${PYTHON} "${HERE}/summarize_metrics.py" diff "${OUT}/summaries/original" "${OUT}/summaries/revised" ;;
*) echo "unknown step: ${step}" >&2; exit 1 ;;
esac
done
