#!/bin/bash

set -euo pipefail

threads=8

echo "Your Fastqc version"
fastqc --version

# Find all FASTQ files recursively
find . -type f \( \
    -name "*.fastq" -o \
    -name "*.fq" -o \
    -name "*.fastq.gz" -o \
    -name "*.fq.gz" \
\) | while read -r fq; do
    dir=$(dirname "$fq")
    echo "Running FastQC on $fq"
    fastqc -t "$threads" -o "$dir" "$fq"
done

