#!/usr/bin/env bash
set -euo pipefail
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; source "${PROJECT_DIR}/config.sh"
[[ -n "${EGGNOG_LOAD_COMMAND}" ]] && eval "${EGGNOG_LOAD_COMMAND}"
if command -v emapper.py >/dev/null 2>&1; then echo "Found emapper.py: $(command -v emapper.py)"; else
  echo "No eggNOG installation found; creating private micromamba environment."
  mkdir -p "${INSTALL_ROOT}/bin"
  if ! command -v micromamba >/dev/null 2>&1; then
    case "$(uname -m)" in x86_64) A=linux-64;; aarch64|arm64) A=linux-aarch64;; *) echo unsupported; exit 1;; esac
    curl -L "https://micro.mamba.pm/api/micromamba/${A}/latest" | tar -xj -C "${INSTALL_ROOT}/bin" --strip-components=1 bin/micromamba
    export PATH="${INSTALL_ROOT}/bin:${PATH}"
  fi
  export MAMBA_ROOT_PREFIX="${INSTALL_ROOT}/mamba"
  micromamba create -y -n "${CONDA_ENV_NAME}" -c conda-forge -c bioconda eggnog-mapper
  echo "Installation completed. Add an EGGNOG_LOAD_COMMAND in config.sh for this environment."
fi
emapper.py --version || true
if [[ -n "${EGGNOG_DATA_DIR}" && -s "${EGGNOG_DATA_DIR}/eggnog.db" && -s "${EGGNOG_DATA_DIR}/eggnog_proteins.dmnd" ]]; then echo "Database OK: ${EGGNOG_DATA_DIR}"; exit 0; fi
echo "No complete database configured. Prefer asking HPC admins for a shared eggNOG database path."
[[ "${ALLOW_DATABASE_DOWNLOAD}" == yes ]] || { echo 'Private download disabled; set ALLOW_DATABASE_DOWNLOAD="yes" only if needed.'; exit 2; }
PRIVATE_DB="${INSTALL_ROOT}/data"; mkdir -p "${PRIVATE_DB}"
command -v download_eggnog_data.py >/dev/null 2>&1 || { echo "Downloader unavailable"; exit 1; }
echo "Attempting large private database download to ${PRIVATE_DB}"
download_eggnog_data.py -y --data_dir "${PRIVATE_DB}"
[[ -s "${PRIVATE_DB}/eggnog.db" && -s "${PRIVATE_DB}/eggnog_proteins.dmnd" ]] || { echo "Database download incomplete"; exit 1; }
echo "Set EGGNOG_DATA_DIR=\"${PRIVATE_DB}\" in config.sh"
