#!/bin/bash

set -euo pipefail

BASE="/Volumes/Expansion/Esther"

QUERY="$BASE/results_eggnog/UZO09338.1.faa"
OUTDIR="$BASE/results_eggnog/UZO09338_blast"
DBDIR="$OUTDIR/blast_databases"

mkdir -p "$OUTDIR" "$DBDIR"

if ! command -v makeblastdb >/dev/null 2>&1; then
    echo "ERROR: makeblastdb is not installed or not in PATH."
    exit 1
fi

if ! command -v blastp >/dev/null 2>&1; then
    echo "ERROR: blastp is not installed or not in PATH."
    exit 1
fi

if [[ ! -s "$QUERY" ]]; then
    echo "ERROR: Query FASTA is missing or empty:"
    echo "$QUERY"
    exit 1
fi

query_count=$(grep -c '^>' "$QUERY")

if [[ "$query_count" -ne 1 ]]; then
    echo "ERROR: Expected exactly one query sequence, but found $query_count."
    exit 1
fi

run_blast() {
    species="$1"
    proteome="$2"

    db="$DBDIR/$species"
    output="$OUTDIR/${species}_vs_UZO09338.tsv"

    echo "========================================"
    echo "Processing: $species"
    echo "Proteome:   $proteome"

    if [[ ! -s "$proteome" ]]; then
        echo "ERROR: Proteome missing or empty:"
        echo "$proteome"
        exit 1
    fi

    if [[ ! -f "${db}.pin" && ! -f "${db}.pdb" ]]; then
        echo "Building BLAST database..."

        makeblastdb \
            -in "$proteome" \
            -dbtype prot \
            -parse_seqids \
            -out "$db"
    else
        echo "BLAST database already exists. Skipping database creation."
    fi

    echo "Running BLASTP..."

    blastp \
        -query "$QUERY" \
        -db "$db" \
        -out "$output" \
        -evalue 1e-5 \
        -max_target_seqs 20 \
        -num_threads 4 \
        -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovs"

    if [[ -s "$output" ]]; then
        echo "Top hits:"
        head -n 5 "$output" | column -t
    else
        echo "No BLAST hits found for $species."
    fi

    echo
}

echo "Query:"
grep '^>' "$QUERY"
echo

run_blast \
  "Diversispora_epigaea" \
  "$BASE/references/proteomes/Diversispora_epigaea_protein.faa"

run_blast \
  "Entrophospora_SA101" \
  "$BASE/references/proteomes/Entrophospora_sp.SA101_protein.faa"

run_blast \
  "Gigaspora_margarita" \
  "$BASE/references/proteomes/Gigaspora_margarita_protein.faa"

run_blast \
  "Paraglomus_brasilianum" \
  "$BASE/references/proteomes/Paraglomus_brasilianum_protein.faa"

echo "========================================"
echo "BLAST searches complete."
echo "Results are in:"
echo "$OUTDIR"
