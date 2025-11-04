# Mitochondrial DNA Analysis Pipeline

This repository contains a complete pipeline for mitochondrial DNA (mtDNA) analysis, including quality control, read alignment, variant detection, NUMTs analysis, structural variant calling, and phylogenetic tree construction. The workflow is designed for long-read sequencing data (ONT/PacBio) and relies on a combination of Python scripts and shell scripts.

---

## Table of Contents

- [Environment Setup](#environment-setup)  
- [Directory Structure](#directory-structure)  
- [Pipeline Overview](#pipeline-overview)  
- [Usage](#usage)  
  - [1. Quality Control (`qc.py`)](#1-quality-control-qcpy)  
  - [2. Read Alignment and BAM Statistics (`alignment_and_stats.py`)](#2-read-alignment-and-bam-statistics-alignment_and_statspy)  
  - [3. mtDNA-Server 2 Variant Calling (`mtdnaserver2.sh`)](#3-mtdna-server-2-variant-calling-mtdnaserver2sh)  
  - [4. Structural Variant Detection (`run_sniffles2.sh`)](#4-structural-variant-detection-run_sniffles2sh)  
  - [5. NUMTs Analysis (`numts.py`)](#5-numts-analysis-numtspy)  
  - [6. Consensus Sequence and Phylogenetic Tree (`build_tree.sh`)](#6-consensus-sequence-and-phylogenetic-tree-build_treesh)  
- [Outputs](#outputs)  
- [Dependencies](#dependencies)  
- [License](#license)

---

## Environment Setup

The pipeline uses a Conda environment to manage dependencies. Create the environment using the provided `mito_env.yaml` file:

```bash
conda env create -f mito_env.yaml
conda activate mito_env
```

This environment includes Python 3.10, bioinformatics tools such as `samtools`, `minimap2`, `fastqc`, `multiqc`, `MAFFT`, `IQ-TREE`, `Sniffles2`, `Medaka`, `NanoPlot`, and relevant Python packages (`pandas`, `biopython`, `pysam`, `matplotlib`, `openpyxl`).

---

## Directory Structure

```
project/
│
├─ fastq/                 # Raw FASTQ files
├─ fastq_filtered/        # Filtered FASTQ files (after QC)
├─ qc_results/            # Quality control results (FastQC, MultiQC, NanoPlot)
├─ bam/                   # Sorted BAM files
├─ sniffles_vcf/          # Structural variant VCF files and summaries
├─ numt_analysis/         # NUMTs analysis results
├─ consensus/             # Medaka consensus sequences and aligned FASTA
├─ scripts/               # Pipeline scripts
└─ mito_env.yaml          # Conda environment definition
```

---

## Pipeline Overview

1. **Quality control**: Filter reads by length, calculate Phred quality scores, generate visual summaries.  
2. **Read alignment**: Map filtered reads to the revised Cambridge Reference Sequence (rCRS) using `minimap2`, generate BAM files, compute mapping statistics.  
3. **Variant calling**: Run mtDNA-Server 2 on sorted BAM files for variant detection and haplogroup assignment.  
4. **Structural variant detection**: Call structural variants (SVs) using Sniffles2 and summarize SV counts.  
5. **NUMTs analysis**: Align reads to combined hg38+rCRS reference to identify nuclear mitochondrial sequences.  
6. **Consensus sequences & phylogenetic tree**: Generate consensus sequences using Medaka, perform multiple sequence alignment with MAFFT, and construct phylogenetic trees with IQ-TREE.

---

## Usage

### 1. Quality Control (`qc.py`)

- Filters reads between 5 kb and 18 kb.  
- Calculates read length, GC content, Phred quality scores, and error rates.  
- Generates FastQC, MultiQC, and NanoPlot reports.  

Run:

```bash
python qc.py
```

Output: `qc_results/fastq_quality_summary.xlsx`, plots in `qc_results/`.

---

### 2. Read Alignment and BAM Statistics (`alignment_and_stats.py`)

- Aligns filtered FASTQ reads to `NC_012920.1.fna` using `minimap2`.  
- Converts SAM to sorted BAM and indexes them.  
- Computes mapping rate, average depth, coverage, and uniformity per sample.  

Run:

```bash
python alignment_and_stats.py
```

Output: Sorted BAM files in `bam/`, summary CSV: `bam/bam_stats_summary.csv`.

---

### 3. mtDNA-Server 2 Variant Calling (`mtdnaserver2.sh`)

- Runs mtDNA-Server 2 workflow for variant calling and haplogroup assignment.  
- Requires BAM files in `bam/` and Docker or local execution.  

Run:

```bash
bash mtdnaserver2.sh
```

Output: `output_mtdna2/` containing variants, haplogroup assignments, and reports.

---

### 4. Structural Variant Detection (`run_sniffles2.sh`)

- Calls structural variants ≥50 bp using Sniffles2.  
- Generates per-sample VCFs and Excel summary of SV counts.  

Run:

```bash
bash run_sniffles2.sh
```

Output: `sniffles_vcf/` with `.vcf` files and `sv_summary.xlsx`.

---

### 5. NUMTs Analysis (`numts.py`)

- Aligns reads to combined hg38+rCRS reference.  
- Identifies reads mapping to both mitochondrial and nuclear genomes.  
- Summarizes NUMTs-related read counts per sample.  

Run:

```bash
python numts.py
```

Output: `numt_analysis/` with Excel files for per-sample summaries and combined results.

---

### 6. Consensus Sequence and Phylogenetic Tree (`build_tree.sh`)

- Generates consensus sequences using Medaka.  
- Performs multiple sequence alignment using MAFFT.  
- Builds phylogenetic trees using IQ-TREE.  

Run:

```bash
bash build_tree.sh
```

Output:  
- Consensus sequences: `consensus/fasta/`  
- Aligned FASTA: `consensus/aligned.fasta`  
- Phylogenetic tree: `consensus/aligned.fasta.treefile`  

Visualize tree with [FigTree v1.4.4](http://tree.bio.ed.ac.uk/software/figtree/).

---

## Outputs

- QC: `qc_results/`  
- BAM and alignment stats: `bam/`  
- Variant calling: `output_mtdna2/`  
- Structural variants: `sniffles_vcf/`  
- NUMTs: `numt_analysis/`  
- Consensus sequences and tree: `consensus/`

---

## Dependencies

- Python 3.10  
- Conda packages: `pandas`, `biopython`, `pysam`, `matplotlib`, `openpyxl`  
- Bioinformatics tools: `samtools`, `minimap2`, `seqkit`, `fastqc`, `multiqc`, `mafft`, `iqtree2`, `sniffles`, `medaka`, `NanoPlot`, `nextflow`, `openjdk`, `mamba`  

Install environment:

```bash
conda env create -f mito_env.yaml
conda activate mito_env
```

---

## License

[MIT License](LICENSE)