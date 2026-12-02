#!/usr/bin/env bash
set -euo pipefail
P="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; source "${P}/config.sh"; E=0
[[ -n "${EGGNOG_LOAD_COMMAND}" ]] && eval "${EGGNOG_LOAD_COMMAND}" || true
command -v emapper.py >/dev/null 2>&1 && echo "OK: emapper.py" || { echo "ERROR: emapper.py missing"; E=$((E+1)); }
[[ -n "${EGGNOG_DATA_DIR}" && -s "${EGGNOG_DATA_DIR}/eggnog.db" && -s "${EGGNOG_DATA_DIR}/eggnog_proteins.dmnd" ]] && echo "OK: database" || { echo "ERROR: database missing/incomplete"; E=$((E+1)); }
while IFS=$'\t' read -r s f; do p="${P}/proteomes/${f}"; if [[ -s "$p" ]]; then echo "OK: $s ($(grep -c '^>' "$p" || true) proteins)"; else echo "ERROR: missing $p"; E=$((E+1)); fi; done < "${P}/proteomes.tsv"
[[ $E -eq 0 ]] && echo "VALIDATION PASSED" || { echo "VALIDATION FAILED: $E problem(s)"; exit 1; }
