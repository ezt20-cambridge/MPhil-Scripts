#!/usr/bin/env bash
set -euo pipefail
P="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; printf "%-28s\t%-12s\t%s\n" SPECIES STATUS ANNOTATIONS
while IFS=$'\t' read -r s f; do a="${P}/results/${s}/${s}.emapper.annotations"; if [[ -s "$a" ]]; then n="$(awk '!/^#/&&NF{n++}END{print n+0}' "$a")"; st=complete; elif [[ -d "${P}/results/${s}" ]]; then n=0; st=incomplete; else n=0; st=not_started; fi; printf "%-28s\t%-12s\t%s\n" "$s" "$st" "$n"; done < "${P}/proteomes.tsv"
