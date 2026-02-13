#!/usr/bin/env bash

set -euo pipefail

BASE_DIR="/storage/work/tpj5244/comp.gen_group1/01.RawData"
OUT_BASE="${BASE_DIR}/spades_output"
SPADES_LOC="/storage/work/tpj5244/SPAdes-4.2.0-Linux/bin/spades.py"

mkdir -p "$OUT_BASE"

for sample_dir in "$BASE_DIR"/*; do
    trimmed="$sample_dir/trimmed_sequences"

    # Skip if trimmed_sequences doesn't exist
    [[ -d "$trimmed" ]] || continue

    sample_name=$(basename "$sample_dir")
    outdir="$OUT_BASE/$sample_name"

    # Skip if SPAdes already completed for this sample
    if [[ -f "$outdir/spades.log" ]] && grep -q "SPAdes finished" "$outdir/spades.log"; then
        echo "Skipping $sample_name (SPAdes already finished)"
        continue
    fi

    # Find first read pair (adjust if you want to merge multiple lanes)
    r1=$(ls "$trimmed"/*_R1_paired.fq.gz 2>/dev/null | head -n 1) || continue
    r2="${r1/_R1_paired.fq.gz/_R2_paired.fq.gz}"

    # Skip if mate is missing
    [[ -f "$r2" ]] || continue

    mkdir -p "$outdir"

    echo "Running SPAdes for $sample_name"
    "$SPADES_LOC" \
        -1 "$r1" \
        -2 "$r2" \
        -o "$outdir"
done

