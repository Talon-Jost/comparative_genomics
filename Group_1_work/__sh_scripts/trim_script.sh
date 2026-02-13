#!/bin/bash
set -euo pipefail

threads=8
outdir_name="trimmed_sequences"

trim_path="/mnt/c/Users/tpj5244/OneDrive - The Pennsylvania State University/Bletz, Molly C's files - CultureData/SynCom/comparative.genomics/Group_1_2025-12-17_1079/Trimmomatic-0.39/Trimmomatic-0.39/Trimmomatic-0.39.jar"

adapter_path="/mnt/c/Users/tpj5244/OneDrive - The Pennsylvania State University/Bletz, Molly C's files - CultureData/SynCom/comparative.genomics/Group_1_2025-12-17_1079/Trimmomatic-0.39/Trimmomatic-0.39/adapters/TruSeq3-PE.fa"

echo "listing location of trimmomatic in the local machine"
ls "$trim_path"

echo "Listing adapter path in local machine"
ls "$adapter_path"

echo "listing trimmomatic version"
java -jar "$trim_path" -version

echo "Beginning iterations"
for directory in */; do
    [ -d "$directory" ] || continue

    echo "Processing directory: $directory"

    outdir="${directory%/}/$outdir_name"
    mkdir -p "$outdir"

    shopt -s nullglob
    for r1 in "$directory"/*_1.fq.gz; do
        r2="${r1/_1.fq.gz/_2.fq.gz}"

        if [ ! -f "$r2" ]; then
            echo "  ⚠ Missing pair for $r1 — skipping"
            continue
        fi

        base=$(basename "$r1" _1.fq.gz)
        echo "  Trimming $base"

        java -jar "$trim_path" PE \
            -threads "$threads" \
            -phred33 \
            "$r1" "$r2" \
            "$outdir/${base}_R1_paired.fq.gz" \
            "$outdir/${base}_R1_unpaired.fq.gz" \
            "$outdir/${base}_R2_paired.fq.gz" \
            "$outdir/${base}_R2_unpaired.fq.gz" \
            ILLUMINACLIP:"$adapter_path":2:30:10 \
            LEADING:20 \
            TRAILING:20 \
            SLIDINGWINDOW:5:20 \
            MINLEN:90
    done
    shopt -u nullglob
done

echo "All directories processed ✅"

