#!/bin/bash

set -u

BASE="/Volumes/Expansion/Esther"
INDEX_DIR="$BASE/index_rapdb/indexes"
RESULTS_DIR="$BASE/results/kallisto_rapdb"
LOG_DIR="$BASE/logs/rapdb"
SAMPLE_LIST="$BASE/scripts/rapdb/sample_ids.txt"

# Laptop-safe settings.
# On a stronger workstation, increase these later.
THREADS_PER_JOB=2
PARALLEL_JOBS=2

mkdir -p "$RESULTS_DIR" "$LOG_DIR"

run_sample() {
    sample="$1"
    letter="${sample:0:1}"

    r1="$BASE/${sample}_R1_001.fastq.gz"
    r2="$BASE/${sample}_R2_001.fastq.gz"
    output_dir="$RESULTS_DIR/$sample"
    log_file="$LOG_DIR/${sample}_kallisto_rapdb.log"

    case "$letter" in
        A|B|C|D|E|F|G)
            index="$INDEX_DIR/${letter}_rapdb_combined.idx"
            ;;
        H)
            index="$INDEX_DIR/H_rapdb_rice_only.idx"
            ;;
        *)
            echo "ERROR: Unknown sample prefix for $sample"
            return 1
            ;;
    esac

    if [[ -s "$output_dir/abundance.tsv" && -s "$output_dir/run_info.json" ]]; then
        echo "SKIPPING completed sample: $sample"
        return 0
    fi

    if [[ ! -s "$r1" ]]; then
        echo "ERROR: Missing R1 for $sample: $r1"
        return 1
    fi

    if [[ ! -s "$r2" ]]; then
        echo "ERROR: Missing R2 for $sample: $r2"
        return 1
    fi

    if [[ ! -s "$index" ]]; then
        echo "ERROR: Missing index for $sample: $index"
        return 1
    fi

    echo "STARTING: $sample"

    rm -rf "$output_dir"
    mkdir -p "$output_dir"

    if kallisto quant \
        -i "$index" \
        -o "$output_dir" \
        -t "$THREADS_PER_JOB" \
        "$r1" \
        "$r2" \
        > "$log_file" 2>&1
    then
        echo "FINISHED: $sample"
    else
        echo "FAILED: $sample"
        echo "See: $log_file"
        return 1
    fi
}

export -f run_sample
export BASE INDEX_DIR RESULTS_DIR LOG_DIR THREADS_PER_JOB

grep -v '^[[:space:]]*$' "$SAMPLE_LIST" |
    xargs -n 1 -P "$PARALLEL_JOBS" bash -c 'run_sample "$1"' _

echo
echo "Batch complete. Checking outputs..."

expected=$(
    grep -v '^[[:space:]]*$' "$SAMPLE_LIST" |
    wc -l |
    tr -d ' '
)

completed=$(
    find "$RESULTS_DIR" \
        -mindepth 2 \
        -maxdepth 2 \
        -name "abundance.tsv" \
        -size +0c |
    wc -l |
    tr -d ' '
)

echo "Expected samples:  $expected"
echo "Completed samples: $completed"

if [[ "$expected" == "$completed" ]]; then
    echo "All samples completed successfully."
else
    echo "Some samples are incomplete."
    echo "Check logs in: $LOG_DIR"
fi
