#!/bin/bash

#SBATCH --job-name=AMF_eggnog
#SBATCH --array=1-7
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=logs/eggnog_%A_%a.out
#SBATCH --error=logs/eggnog_%A_%a.err

# Your labmate should add the correct cluster-specific lines if required:
# SBATCH --account=ACCOUNT_NAME
# SBATCH --partition=PARTITION_NAME

set -euo pipefail

###############################################################################
# CLUSTER-SPECIFIC SETTINGS
###############################################################################

# Replace with the eggNOG database location on the HPC.
EGGNOG_DATA_DIR="/path/to/eggnog_data"

# Load or activate eggNOG-mapper here.
#
# Module example:
# module load eggnog-mapper
#
# Conda example:
# source "$(conda info --base)/etc/profile.d/conda.sh"
# conda activate eggnog-mapper

###############################################################################
# PATHS
###############################################################################

PROJECT_DIR="$(cd "$(dirname "$0")" && pwd)"
MANIFEST="${PROJECT_DIR}/proteomes.tsv"
PROTEOME_DIR="${PROJECT_DIR}/proteomes"
OUTPUT_DIR="${PROJECT_DIR}/results"

mkdir -p "${PROJECT_DIR}/logs"
mkdir -p "${OUTPUT_DIR}"

###############################################################################
# SELECT SPECIES FOR THIS ARRAY TASK
###############################################################################

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${MANIFEST}")

if [[ -z "${LINE}" ]]; then
    echo "ERROR: No manifest entry found for array task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

SPECIES=$(printf '%s\n' "${LINE}" | cut -f1)
FASTA_FILE=$(printf '%s\n' "${LINE}" | cut -f2)

INPUT_FASTA="${PROTEOME_DIR}/${FASTA_FILE}"
SPECIES_OUTPUT="${OUTPUT_DIR}/${SPECIES}"

mkdir -p "${SPECIES_OUTPUT}"

###############################################################################
# CHECK INPUT
###############################################################################

if [[ ! -f "${INPUT_FASTA}" ]]; then
    echo "ERROR: Input FASTA not found:"
    echo "${INPUT_FASTA}"
    exit 1
fi

echo "Species: ${SPECIES}"
echo "Input: ${INPUT_FASTA}"
echo "Output directory: ${SPECIES_OUTPUT}"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"
echo "Started: $(date)"

###############################################################################
# RUN EGGNOG-MAPPER
###############################################################################

# IMPORTANT:
# Replace the emapper.py options below with the exact options from the working
# Diversispora script if they differ on your HPC installation.

emapper.py \
    --input "${INPUT_FASTA}" \
    --itype proteins \
    --output "${SPECIES}" \
    --output_dir "${SPECIES_OUTPUT}" \
    --data_dir "${EGGNOG_DATA_DIR}" \
    --cpu "${SLURM_CPUS_PER_TASK}" \
    -m diamond \
    --tax_scope Fungi \
    --override

echo "Finished: $(date)"
