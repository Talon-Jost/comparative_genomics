#!/usr/bin/env bash
set -euo pipefail

DRIVE_NAME="tbj_drive"
REL_BASE_DIR="SynCom/comparative.genomics/Group_1_2025-12-17_1079/01.RawData"
BAKTA_DB="/Users/admin/Downloads/db"
THREADS=6

VOLUME_PATH=$(ls /Volumes | grep "$DRIVE_NAME" | head -n 1)

if [[ -z "$VOLUME_PATH" ]]; then
    echo "ERROR: External drive matching '$DRIVE_NAME' not found under /Volumes"
    exit 1
fi

BASE_DIR="/Volumes/$VOLUME_PATH/$REL_BASE_DIR"
SPADES_DIR="${BASE_DIR}/spades_output"
OUT_BASE="${BASE_DIR}/bakta_annotation"

mkdir -p "$OUT_BASE"

command -v bakta >/dev/null 2>&1 || { echo "ERROR: bakta not in PATH"; exit 1; }
[ -d "$BAKTA_DB" ] || { echo "ERROR: Bakta DB not found at: $BAKTA_DB"; exit 1; }
[ -d "$BASE_DIR" ] || { echo "ERROR: Base directory not found: $BASE_DIR"; exit 1; }

echo "Using Bakta DB: $BAKTA_DB"
echo "Base directory: $BASE_DIR"
echo "Output directory: $OUT_BASE"

bakta --version

for sample_dir in "$SPADES_DIR"/*/; do
    sample=$(basename "$sample_dir")
    fasta="${sample_dir}/scaffolds.fasta"
    out_dir="${OUT_BASE}/${sample}"

    if [[ ! -f "$fasta" ]]; then
        echo "Skipping ${sample}: scaffolds.fasta not found"
        continue
    fi

    mkdir -p "$out_dir"

    if [[ -f "${out_dir}/${sample}.hypotheticals.tsv" ]]; then
        echo "Bakta already run for ${sample}, skipping."
        continue
    fi

    echo "Running Bakta for ${sample}..."

    bakta \
        --db "$BAKTA_DB" \
        --verbose \
        --threads "$THREADS" \
        --output "$out_dir" \
        --prefix "$sample" \
        --force \
        "$fasta"
done

echo "All done!"

