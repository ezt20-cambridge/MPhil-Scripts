#!/usr/bin/env bash
set -euo pipefail
P="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; source "${P}/config.sh"; bash "${P}/validate_inputs.sh"
N="$(awk 'NF{n++}END{print n+0}' "${P}/proteomes.tsv")"; A="1-${N}%${MAX_CONCURRENT_JOBS}"
ARGS=("--job-name=AMF_eggnog" "--array=${A}" "--cpus-per-task=${CPUS_PER_TASK}" "--mem=${MEMORY}" "--time=${TIME_LIMIT}" "--output=${P}/logs/eggnog_%A_%a.out" "--error=${P}/logs/eggnog_%A_%a.err")
[[ -n "${SLURM_ACCOUNT}" ]] && ARGS+=("--account=${SLURM_ACCOUNT}")
[[ -n "${SLURM_PARTITION}" ]] && ARGS+=("--partition=${SLURM_PARTITION}")
mkdir -p "${P}/logs" "${P}/results"; sbatch "${ARGS[@]}" "${P}/run_eggnog_array.sh"
