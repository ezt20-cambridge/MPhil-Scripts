#!/usr/bin/env bash
set -euo pipefail
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${PROJECT_DIR}/config.sh"
[[ -n "${EGGNOG_LOAD_COMMAND}" ]] && eval "${EGGNOG_LOAD_COMMAND}"
command -v emapper.py >/dev/null 2>&1 || { echo "ERROR: emapper.py unavailable. Run setup_eggnog.sh"; exit 1; }
[[ -n "${EGGNOG_DATA_DIR}" ]] || { echo "ERROR: EGGNOG_DATA_DIR is blank"; exit 1; }
for f in eggnog.db eggnog_proteins.dmnd; do [[ -s "${EGGNOG_DATA_DIR}/${f}" ]] || { echo "ERROR: Missing ${EGGNOG_DATA_DIR}/${f}"; exit 1; }; done
LINE="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${PROJECT_DIR}/proteomes.tsv")"
[[ -n "${LINE}" ]] || { echo "ERROR: no manifest entry"; exit 1; }
SPECIES="$(printf '%s\n' "${LINE}"|cut -f1)"; FASTA_FILE="$(printf '%s\n' "${LINE}"|cut -f2)"
INPUT_FASTA="${PROJECT_DIR}/proteomes/${FASTA_FILE}"; OUTPUT_DIR="${PROJECT_DIR}/results/${SPECIES}"; ANNOTATION_FILE="${OUTPUT_DIR}/${SPECIES}.emapper.annotations"
[[ -s "${INPUT_FASTA}" ]] || { echo "ERROR: Missing ${INPUT_FASTA}"; exit 1; }
if [[ -s "${ANNOTATION_FILE}" && "${RERUN_COMPLETED}" != yes ]]; then echo "SKIP: ${SPECIES} complete"; exit 0; fi
mkdir -p "${OUTPUT_DIR}"
[[ "${RERUN_COMPLETED}" == yes ]] && rm -f "${OUTPUT_DIR}/${SPECIES}.emapper."* || true
echo "Species=${SPECIES} Host=$(hostname) Started=$(date)"
emapper.py --input "${INPUT_FASTA}" --itype "${INPUT_TYPE}" --output "${SPECIES}" --output_dir "${OUTPUT_DIR}" --data_dir "${EGGNOG_DATA_DIR}" --cpu "${SLURM_CPUS_PER_TASK:-${CPUS_PER_TASK}}" -m "${SEARCH_MODE}" --tax_scope "${TAX_SCOPE}" --resume
[[ -s "${ANNOTATION_FILE}" ]] || { echo "ERROR: annotation file missing"; exit 1; }
echo "Finished=$(date) Output=${ANNOTATION_FILE}"
