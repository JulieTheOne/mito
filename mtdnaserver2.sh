#!/bin/bash
# ===================================================
# mtDNA-Server 2 analysis wrapper
# ===================================================
# Usage:
#   bash scripts/mtdnaserver2.sh
# ===================================================

# -----------------------------
# CONFIGURATION
# -----------------------------
SCRIPT_DIR="$(dirname "$(realpath "$0")")"
WORKDIR="$(realpath "$SCRIPT_DIR/..")"
MTDNA_REPO_URL="https://github.com/genepi/mtdna-server-2.git"
MTDNA_SERVER_DIR="$WORKDIR/mtdna-server-2"
BAM_DIR="$WORKDIR/bam"
OUTPUT_DIR="$WORKDIR/output_mtdna2"

PROFILE="docker"  # docker/local/singularity
DETECTION_LIMIT=0.10
SUBSAMPLING_COVERAGE=2000
MIN_MEAN_COVERAGE=50
MIN_BASE_QUALITY=10
MAPQ=20
ALIGNQ=30
PROJECT_NAME="mtdna2"

# -----------------------------
# CHECKS & PREPARE
# -----------------------------
# Clone mtDNA-Server if not exists
if [ ! -d "$MTDNA_SERVER_DIR" ]; then
    echo ">>> Cloning mtDNA-Server 2 repository..."
    git clone "$MTDNA_REPO_URL" "$MTDNA_SERVER_DIR" || { echo "❌ Git clone failed"; exit 1; }
else
    echo ">>> mtDNA-Server 2 folder already exists."
fi

# Check BAM folder
if [ ! -d "$BAM_DIR" ]; then
    echo "❌ BAM input folder not found at $BAM_DIR"
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

cd "$MTDNA_SERVER_DIR" || { echo "❌ Cannot enter mtDNA-Server folder"; exit 1; }

# -----------------------------
# RUN NEXTFLOW
# -----------------------------
echo ">>> Detecting BAM files..."
FILES=$(find "$BAM_DIR" -maxdepth 1 -type f \( -name "*.sorted.bam" -o -name "*.bam" \) | tr '\n' ',' | sed 's/,$//')
if [ -z "$FILES" ]; then
    echo "❌ No BAM files found in $BAM_DIR"
    exit 1
fi

echo ">>> Running mtDNA-Server 2 workflow..."
nextflow run . -profile "$PROFILE" \
  --files "$FILES" \
  --output "$OUTPUT_DIR" \
  --mode all \
  --export_vcf true \
  --export_consensus true \
  --detection_limit "$DETECTION_LIMIT" \
  --coverage_estimation off \
  --subsampling on \
  --subsampling_coverage "$SUBSAMPLING_COVERAGE" \
  --min_mean_coverage "$MIN_MEAN_COVERAGE" \
  --min_mean_base_quality "$MIN_BASE_QUALITY" \
  --baseQ "$MIN_BASE_QUALITY" \
  --mapQ "$MAPQ" \
  --alignQ "$ALIGNQ" \
  --project "$PROJECT_NAME"

echo "✅ mtDNA-Server 2 workflow finished."
echo "Output available at: $OUTPUT_DIR"
