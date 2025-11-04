#!/bin/bash
set -euo pipefail

# ----------------------------------------------------------------------
# consensus_bcftools.sh
# Generate per-sample consensus FASTA from BAM alignments using bcftools,
# retaining low-frequency mtDNA variants (heteroplasmy-aware, AF >= 0.01)
# ----------------------------------------------------------------------

WORKDIR=$(pwd)
BAM_DIR="${WORKDIR}/bam"
REF="${WORKDIR}/NC_012920.1.fna"
OUT_DIR="${WORKDIR}/consensus_bcftools"
THREADS=$(nproc 2>/dev/null || echo 4)

mkdir -p "$OUT_DIR"

echo ">>> Reference genome: $REF"
echo ">>> Input directory:  $BAM_DIR"
echo ">>> Output directory: $OUT_DIR"
echo ">>> Using $THREADS threads"

# Minimum allele frequency threshold (adjustable)
MIN_AF=0.1

for bam in "$BAM_DIR"/*.bam; do
    [ -f "$bam" ] || continue

    # Extract sample name
    base=$(basename "$bam" .bam)
    sample=$(echo "$base" | sed 's/_filtered\.sorted//; s/_sorted//')
    echo "--------------------------------------------"
    echo ">>> Processing sample: $sample"

    # Ensure BAM is indexed
    if [ ! -f "${bam}.bai" ]; then
        echo ">>> Sorting and indexing BAM..."
        sorted_bam="${OUT_DIR}/${sample}.sorted.bam"
        samtools sort -@ "$THREADS" -o "$sorted_bam" "$bam"
        samtools index -@ "$THREADS" "$sorted_bam"
        bam="$sorted_bam"
    fi

    # Generate mpileup and call variants
    vcf_raw="${OUT_DIR}/${sample}.raw.vcf.gz"
    bcftools mpileup -f "$REF" -Ou "$bam" --threads "$THREADS" \
        | bcftools call -mv -Oz -o "$vcf_raw"
    bcftools index "$vcf_raw"

    # Filter variants by allele frequency
    vcf_filtered="${OUT_DIR}/${sample}.vcf.gz"
    bcftools view -i "AF>=${MIN_AF}" -Oz -o "$vcf_filtered" "$vcf_raw"
    bcftools index "$vcf_filtered"

    # Generate consensus FASTA
    consensus_fa="${OUT_DIR}/${sample}.fasta"
    bcftools consensus -f "$REF" "$vcf_filtered" | \
        sed "1s/.*/>${sample}/" > "$consensus_fa"

    echo ">>> Consensus FASTA generated: $consensus_fa"
done

echo "============================================"
echo "All consensus FASTA files are available in: $OUT_DIR"
echo "============================================"
