#!/bin/bash
set -euo pipefail

# ============================================================
# Genome QC pipeline: QUAST + BUSCO + CheckM
# ============================================================

# ---------------------------
# Paths and parameters
# ---------------------------
BASE_DIR="/storage/work/tpj5244/comp.gen_group1/01.RawData"
SPADES_DIR="${BASE_DIR}/spades_output"
OUT_BASE="${BASE_DIR}/qc_output"
METADATA="/storage/work/tpj5244/comp.gen_group1/01.RawData/group_1_metadata.tsv"

# QUAST
QUAST="/storage/work/tpj5244/quast/quast.py"

# Resources
THREADS=8
MIN_CONTIG=500

# BUSCO environment
BUSCO_ENV="busco_env"
BUSCO_DB="/storage/work/tpj5244/comp.gen_group1/01.RawData/busco_downloads/lineages/bacteria_odb10"

# CheckM environment
CHECKM_ENV="checkm"

# ---------------------------
# Load conda
# ---------------------------
source /storage/home/tpj5244/miniconda3/etc/profile.d/conda.sh

# ---------------------------
# Check BUSCO database
# ---------------------------
if [[ ! -d "$BUSCO_DB" ]]; then
    echo "BUSCO database $BUSCO_DB not found!"
    echo "Download with:"
    echo "conda run -n $BUSCO_ENV busco --download bacteria_odb10 --out_path /storage/work/tpj5244/busco_db"
    exit 1
fi

# ---------------------------
# Prepare output directory
# ---------------------------
mkdir -p "$OUT_BASE"

echo "============================================"
echo "Starting genome QC pipeline"
python3 "$QUAST" --version || true
echo "BUSCO environment: $BUSCO_ENV"
echo "CheckM environment: $CHECKM_ENV"
echo "============================================"

# ---------------------------
# Summary file
# ---------------------------
SUMMARY="${OUT_BASE}/qc_summary.tsv"
echo -e "Sample\tQUAST_genome_fraction\tBUSCO_complete\tCheckM_completeness" > "$SUMMARY"

# ============================================================
# Main loop: per sample
# ============================================================
while read -r folder closest_match; do

    echo "--------------------------------------------"
    echo "Sample folder: $folder"
    echo "Closest match: $closest_match"

    SAMPLE_DIR="${SPADES_DIR}/${folder}"
    CONTIGS="${SAMPLE_DIR}/contigs.fasta"
    SAMPLE_OUT="${OUT_BASE}/${folder}"

    QUAST_OUT="${SAMPLE_OUT}/quast"
    BUSCO_OUT="${SAMPLE_OUT}/busco"
    CHECKM_OUT="${SAMPLE_OUT}/checkm"

    # ---------------------------
    # Sanity checks
    # ---------------------------
    if [[ ! -d "$SAMPLE_DIR" ]]; then
        echo "Sample directory not found — skipping"
        continue
    fi

    if [[ ! -f "$CONTIGS" ]]; then
        echo "contigs.fasta not found — skipping"
        continue
    fi

    mkdir -p "$QUAST_OUT" "$BUSCO_OUT" "$CHECKM_OUT"

    # ---------------------------
    # Select reference genome for QUAST
    # ---------------------------
    case "$closest_match" in
        *"Janibacter indicus"*)
            REF_FNA="/storage/work/tpj5244/comp.gen_group1/ref_genomes_NCBI/Janibacter_indicus_ref_genome_NCBI/data/GCF_900176385.1/genomic.fna"
            REF_GFF="/storage/work/tpj5244/comp.gen_group1/ref_genomes_NCBI/Janibacter_indicus_ref_genome_NCBI/data/GCF_900176385.1/genomic.gff"
            ;;
        *"Flexivirga alba"*)
            REF_FNA="/storage/work/tpj5244/comp.gen_group1/ref_genomes_NCBI/Flexivirga_alba_ref_genome_NCBI/data/GCF_042661025.1/genomic.fna"
            REF_GFF="/storage/work/tpj5244/comp.gen_group1/ref_genomes_NCBI/Flexivirga_alba_ref_genome_NCBI/data/GCF_042661025.1/genomic.gff"
            ;;
        *"Acinetobacter seifertii"*)
            REF_FNA="/storage/work/tpj5244/comp.gen_group1/ref_genomes_NCBI/Acinetobacter_seifertii_ref_genome_NCBI/data/GCF_016064815.1/genomic.fna"
            REF_GFF="/storage/work/tpj5244/comp.gen_group1/ref_genomes_NCBI/Acinetobacter_seifertii_ref_genome_NCBI/data/GCF_016064815.1/genomic.gff"
            ;;
        *"Stenotrophomonas forensis"*)
            REF_FNA="/storage/work/tpj5244/comp.gen_group1/ref_genomes_NCBI/Stenotrophomonas_forensis_ref_genome_NCBI/data/GCF_028752115.1/genomic.fna"
            REF_GFF="/storage/work/tpj5244/comp.gen_group1/ref_genomes_NCBI/Stenotrophomonas_forensis_ref_genome_NCBI/data/GCF_028752115.1/genomic.gff"
            ;;
        *)
            echo "No reference genome available — QUAST will run without reference"
            REF_FNA=""
            REF_GFF=""
            ;;
    esac

    # ---------------------------
    # Run QUAST
    # ---------------------------
    if [[ ! -f "${QUAST_OUT}/report.txt" ]]; then
        echo "Running QUAST..."
        if [[ -n "$REF_FNA" && -f "$REF_FNA" && -f "$REF_GFF" ]]; then
            python3 "$QUAST" \
                "$CONTIGS" \
                --threads "$THREADS" \
                --min-contig "$MIN_CONTIG" \
                -r "$REF_FNA" \
                -g "$REF_GFF" \
                -o "$QUAST_OUT"
        else
            python3 "$QUAST" \
                "$CONTIGS" \
                --threads "$THREADS" \
                --min-contig "$MIN_CONTIG" \
                -o "$QUAST_OUT"
        fi
    else
        echo "QUAST already completed — skipping"
    fi

    # ---------------------------
    # Run BUSCO
    # ---------------------------
    if [[ ! -f "${BUSCO_OUT}/busco_${folder}/short_summary.txt" ]]; then
        echo "Running BUSCO..."
        conda run -n "$BUSCO_ENV" busco \
            -i "$CONTIGS" \
            -l "$BUSCO_DB" \
            -m genome \
            -o "busco_${folder}" \
            --cpu "$THREADS" \
            --out_path "$BUSCO_OUT"
    else
        echo "BUSCO already completed — skipping"
    fi

    # ---------------------------
    # Run CheckM
    # ---------------------------
    if [[ ! -f "${CHECKM_OUT}/checkm_results.txt" ]]; then
        echo "Running CheckM..."
        CHECKM_FASTA_DIR="${CHECKM_OUT}/fasta"
        mkdir -p "$CHECKM_FASTA_DIR"
        ln -sf "$CONTIGS" "${CHECKM_FASTA_DIR}/${folder}.fasta"

        conda activate "$CHECKM_ENV"

        if ! command -v checkm &> /dev/null; then
            echo "ERROR: 'checkm' command not found in environment '$CHECKM_ENV'."
            echo "Install it with: conda install -c bioconda checkm-genome"
            exit 1
        fi

        checkm lineage_wf \
            -t "$THREADS" \
            -x fasta \
            "$CHECKM_FASTA_DIR" \
            "$CHECKM_OUT" \
            > "${CHECKM_OUT}/checkm_results.txt"

        echo "CheckM finished for sample $folder"
    else
        echo "CheckM already completed — skipping"
    fi

    # ---------------------------
    # Collect metrics for summary
    # ---------------------------
    QUAST_GF=$(grep "Genome fraction (%)" "${QUAST_OUT}/report.txt" | awk '{print $NF}' || echo "NA")
    BUSCO_C=$(grep "C:" "${BUSCO_OUT}/busco_${folder}/short_summary.txt" | cut -d' ' -f2 || echo "NA")
    CHECKM_C=$(grep "Completeness" "${CHECKM_OUT}/checkm_results.txt" | awk '{print $2}' || echo "NA")

    echo -e "${folder}\t${QUAST_GF}\t${BUSCO_C}\t${CHECKM_C}" >> "$SUMMARY"

    echo "Finished sample: $folder"

done < <(
    awk -F'\t' '
    NR==1 {
        for (i=1; i<=NF; i++) {
            if ($i=="foldername") fn=i
            if ($i=="closest_match") cm=i
        }
        if (!fn || !cm) {
            print "ERROR: Required columns not found in metadata" > "/dev/stderr"
            exit 1
        }
        next
    }
    { print $fn "\t" $cm }
    ' "$METADATA"
)

echo "============================================"
echo "All samples processed"
echo "Summary file: $SUMMARY"
