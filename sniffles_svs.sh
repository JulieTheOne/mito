#!/bin/bash
# ===================================================
# Sniffles2 Structural Variant Detection Wrapper
# ===================================================
# Usage:
#   bash sniffles2_mtdna.sh
# Assumes:
#   - mtDNA BAM files are prepared in ./bam
#   - Reference genome (NC_012920.1.fna) is present in working directory
# ===================================================

# -----------------------------
# CONFIGURATION
# -----------------------------
WORKDIR="$(pwd)"
BAM_DIR="$WORKDIR/bam"
VCF_DIR="$WORKDIR/sniffles_vcf"
REFERENCE="$WORKDIR/NC_012920.1.fna"

# Parameters
MIN_SV_LEN=50
MIN_SUPPORT=5
MAX_SVLEN=16500
MIN_AF=0.08
THREADS=1
MAPQ=10

mkdir -p "$VCF_DIR"
echo ">>> Using $THREADS thread(s) for processing"
echo -e "Sample\tSV_count" > "$VCF_DIR/sv_summary.txt"

shopt -s nullglob
for bam in "$BAM_DIR"/*.bam; do
    sample=$(basename "$bam" .bam)
    echo ">>> Processing sample $sample ..."

    OUT_VCF="$VCF_DIR/${sample}.svs.vcf"
    FILTERED_VCF="$VCF_DIR/${sample}.svs.filtered.vcf"
    LOG_FILE="$VCF_DIR/${sample}.log"

    sniffles --input "$bam" \
             --vcf "$OUT_VCF" \
             --reference "$REFERENCE" \
             --minsupport $MIN_SUPPORT \
             --minsvlen $MIN_SV_LEN \
             --mapq $MAPQ \
             --threads $THREADS \
             --allow-overwrite \
             > "$LOG_FILE" 2>&1

    # Filter low-confidence variants
    awk -F'\t' -v maxlen=$MAX_SVLEN -v minaf=$MIN_AF 'BEGIN{OFS="\t"}
        /^#/ {print; next}
        {
            match($8,/SVLEN=([0-9]+)/,a)
            match($8,/AF=([0-9\.eE-]+)/,b)
            svlen = a[1]+0
            af = (b[1]=="" ? 1 : b[1]+0)
            if(svlen < maxlen && af >= minaf) print $0
        }' "$OUT_VCF" > "$FILTERED_VCF"

    sv_count=0
    [ -s "$FILTERED_VCF" ] && sv_count=$(grep -v "^#" "$FILTERED_VCF" | wc -l)
    echo -e "${sample}\t${sv_count}" >> "$VCF_DIR/sv_summary.txt"
done
shopt -u nullglob

echo ">>> SV calling completed. Filtered VCF files are available in $VCF_DIR"

echo ">>> Generating Excel summary ..."
python3 <<'EOF'
import pandas as pd

summary_txt = "sniffles_vcf/sv_summary.txt"
summary_xlsx = "sniffles_vcf/sv_summary.xlsx"

try:
    df = pd.read_csv(summary_txt, sep="\t")
except pd.errors.EmptyDataError:
    df = pd.DataFrame(columns=["Sample","SV_count"])

df.to_excel(summary_xlsx, index=False)
print(f"[OK] Excel summary written to {summary_xlsx}")
EOF

echo "=== Pipeline finished ==="
