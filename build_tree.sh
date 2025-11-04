#!/bin/bash
set -e
shopt -s nullglob

# --------------------------
# Config
# --------------------------
WORKDIR=$(pwd)
CONS_DIR="${WORKDIR}/consensus_bcftools"
MERGED="${CONS_DIR}/all_samples_consensus.fasta"
ALIGNED="${CONS_DIR}/aligned.fasta"
IQTREE_PREFIX="${CONS_DIR}/iqtree"
REF="${WORKDIR}/NC_012920.1.fna"
CPU_CORES=$(nproc)
THREADS=$(( CPU_CORES * 8 / 10 ))
[ $THREADS -lt 1 ] && THREADS=1
echo ">>> Using $THREADS threads"

# --------------------------
# Activate conda env (optional)
# --------------------------
echo ">>> Activating conda environment: mito_env"
source $(conda info --base)/etc/profile.d/conda.sh || true
conda activate mito_env || true

# --------------------------
# Step 0: find consensus FASTA files (no extra folder creation)
# --------------------------
echo ">>> Searching for FASTA files in: $CONS_DIR"
mapfile -t FASTA_FILES < <(find "$CONS_DIR" -maxdepth 1 -type f \( -iname '*.fasta' -o -iname '*.fa' -o -iname '*.fna' \) -print)

if [ ${#FASTA_FILES[@]} -eq 0 ]; then
    echo "No FASTA files found in $CONS_DIR. Exiting."
    conda deactivate || true
    exit 1
fi

echo ">>> Found ${#FASTA_FILES[@]} FASTA files."

# --------------------------
# Step 1: Merge into single FASTA
# --------------------------
echo ">>> Merging FASTA files into $MERGED"
# Overwrite if exists
> "$MERGED"
for f in "${FASTA_FILES[@]}"; do
    # ensure each record has a sample header line (won't change content otherwise)
    cat "$f" >> "$MERGED"
done

# --------------------------
# Step 2: Count sequences (on the merged file)
# --------------------------
SEQ_COUNT=$(grep -c '^>' "$MERGED" || true)
echo ">>> Sequence count in merged FASTA: $SEQ_COUNT"

if [ "$SEQ_COUNT" -lt 2 ]; then
    echo "Not enough sequences ($SEQ_COUNT) to align. Exiting."
    conda deactivate || true
    exit 0
fi

# --------------------------
# Step 3: Run MAFFT
# --------------------------
echo ">>> Running MAFFT on $MERGED -> $ALIGNED"
mafft --thread $THREADS --auto "$MERGED" > "$ALIGNED"

# sanity check
if [ ! -s "$ALIGNED" ]; then
    echo "MAFFT failed or produced empty alignment. Exiting."
    conda deactivate || true
    exit 1
fi

# --------------------------
# Step 4: Run IQ-TREE (only when >=3 seqs)
# --------------------------
if [ "$SEQ_COUNT" -ge 3 ]; then
    echo ">>> Building phylogenetic tree with IQ-TREE (GTR+G) -> prefix: $IQTREE_PREFIX"
    # -pre sets prefix; iqtree2 will produce $IQTREE_PREFIX.treefile, .log, .iqtree, etc.
    iqtree2 -s "$ALIGNED" -m GTR+G -bb 1000 -nt $THREADS -pre "$IQTREE_PREFIX"
    echo ">>> IQ-TREE finished. Treefile: ${IQTREE_PREFIX}.treefile"
else
    echo "Not enough sequences ($SEQ_COUNT) to build a robust tree with IQ-TREE (need >=3). Skipping tree build."
fi

# --------------------------
# Finish
# --------------------------
conda deactivate || true
echo "=== Done ==="
echo "Merged FASTA: $MERGED"
echo "Alignment: $ALIGNED"
if [ -f "${IQTREE_PREFIX}.treefile" ]; then echo "Tree: ${IQTREE_PREFIX}.treefile"; fi
