# Mitochondrial DNA Analysis Pipeline

This repository contains a comprehensive pipeline for mitochondrial DNA (mtDNA) analysis, including quality control, read alignment, variant detection, NUMTs analysis, structural variant calling, VCF generation, consensus sequence construction, and phylogenetic tree building. The workflow is designed for long-read sequencing data (ONT/PacBio) and relies on a combination of Python scripts and shell scripts.

---

## Table of Contents

- [Environment Setup](#environment-setup)  
- [Directory Structure](#directory-structure)  
- [Pipeline Overview](#pipeline-overview)  
- [Usage](#usage)  
  - [1. Quality Control (`qc.py`)](#1-quality-control-qcpy)  
  - [2. Read Alignment and BAM Statistics (`alignment_and_stats.py`)](#2-read-alignment-and-bam-statistics-alignment_and_statspy)  
  - [3. mtDNA-Server 2 Variant Calling (`mtdnaserver2.sh`)](#3-mtdna-server-2-variant-calling-mtdnaserver2sh)  
  - [4. Generate VCF from mtDNA-Server Annotated Table (`vcf_mtdnaserver2.py`)](#4-generate-vcf-from-mtdna-server-annotated-table-vcf_mtdnaserver2py)  
  - [5. Structural Variant Detection (`run_sniffles2.sh`)](#5-structural-variant-detection-run_sniffles2sh)  
  - [6. NUMTs Analysis (`numts.py`)](#6-numts-analysis-numtspy)  
  - [7. Consensus Sequence Generation (`consensus_bcftools.sh`)](#7-consensus-sequence-generation-consensus_bcftoshs)  
  - [8. Phylogenetic Tree Construction (`build_tree.sh`)](#8-phylogenetic-tree-construction-build_treesh)  
- [Outputs](#outputs)  
- [Dependencies](#dependencies)  

---

## Environment Setup

The pipeline uses a Conda environment to manage dependencies. Create the environment using the provided `mito_env.yaml` file:

```bash
conda env create -f mito_env.yaml
conda activate mito_env
```

This environment includes Python 3.10, bioinformatics tools such as `samtools`, `minimap2`, `fastqc`, `multiqc`, `MAFFT`, `IQ-TREE`, `Sniffles2`, `Nextflow`, and relevant Python packages (`pandas`, `biopython`, `pysam`, `matplotlib`, `openpyxl`).

---

## Directory Structure

```
project/
│
├─ fastq/                 # Raw FASTQ files
├─ fastq_filtered/        # Filtered FASTQ files (after QC)
├─ qc_results/            # Quality control results (FastQC, MultiQC, NanoPlot)
├─ bam/                   # Sorted BAM files
├─ output_mtdna2/         # mtDNA-Server 2 results (variants, haplogroups, reports)
├─ vcf/                   # VCF files generated from mtDNA-Server annotated.txt
├─ sniffles_vcf/          # Structural variant VCF files and summaries
├─ numt_analysis/         # NUMTs analysis results
├─ consensus/             # Consensus sequences and aligned FASTA
├─ scripts/               # Pipeline scripts
└─ mito_env.yaml          # Conda environment definition
```

---

## Pipeline Overview

1. **Quality control**: Filter reads by length, calculate Phred quality scores, generate visual summaries.  
2. **Read alignment**: Map filtered reads to the revised Cambridge Reference Sequence (rCRS) using `minimap2`, generate BAM files, compute mapping statistics.  
3. **Variant calling**: Run mtDNA-Server 2 on sorted BAM files for variant detection and haplogroup assignment.  
4. **Generate VCF**: Convert mtDNA-Server 2 `variants.annotated.txt` to standard VCF using `vcf_mtdnaserver2.py`.  
5. **Structural variant detection**: Call structural variants (SVs) using Sniffles2 and summarize SV counts.  
6. **NUMTs analysis**: Align reads to combined hg38+rCRS reference to identify nuclear mitochondrial sequences.  
7. **Consensus sequences**: Generate consensus sequences using `consensus_bcftools.sh` (heteroplasmy-aware).  
8. **Phylogenetic tree construction**: Perform multiple sequence alignment using MAFFT and build phylogenetic trees with IQ-TREE.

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

### 4. Generate VCF from mtDNA-Server Annotated Table (`vcf_mtdnaserver2.py`)

- Converts `variants.annotated.txt` from mtDNA-Server 2 into standard VCF format.  
- Handles SNPs and small INDELs, computes `AD` (allelic depth) and `AF` (allele fraction), and writes compressed and indexed VCFs.  
- Supports multi-sample merging.  

Run:

```bash
python vcf_mtdnaserver2.py
```

Output: `vcf/*.vcf.gz`, merged VCF: `vcf/merged_samples.vcf.gz`.

---

### 5. Structural Variant Detection (`run_sniffles2.sh`)

- Calls structural variants ≥50 bp using Sniffles2.  
- Generates per-sample VCFs and Excel summary of SV counts.  

Run:

```bash
bash run_sniffles2.sh
```

Output: `sniffles_vcf/` with `.vcf` files and `sv_summary.xlsx`.

---

### 6. NUMTs Analysis (`numts.py`)

- Aligns reads to combined hg38+rCRS reference.  
- Identifies reads mapping to both mitochondrial and nuclear genomes.  
- Summarizes NUMTs-related read counts per sample.  

Run:

```bash
python numts.py
```

Output: `numt_analysis/` with Excel files for per-sample summaries and combined results.

---

### 7. Consensus Sequence Generation (`consensus_bcftools.sh`)

- Generates consensus FASTA sequences from BAM files using `bcftools`.  
- Retains low-frequency variants (heteroplasmy-aware, AF ≥ 0.01).  
- Produces one consensus per sample.  

Run:

```bash
bash consensus_bcftools.sh
```

Output: `consensus_bcftools/*.fasta`.

---

### 8. Phylogenetic Tree Construction (`build_tree.sh`)

- Performs multiple sequence alignment using MAFFT on consensus sequences.  
- Builds phylogenetic trees with IQ-TREE.  
- Can visualize tree using [FigTree](http://tree.bio.ed.ac.uk/software/figtree/).  

Run:

```bash
bash build_tree.sh
```

Output:  
- Consensus sequences: `consensus/fasta/`  
- Aligned FASTA: `consensus/aligned.fasta`  
- Phylogenetic tree: `consensus/aligned.fasta.treefile`.

---

## Outputs

- QC: `qc_results/`  
- BAM and alignment stats: `bam/`  
- Variant calling: `output_mtdna2/`  
- VCF: `vcf/`  
- Structural variants: `sniffles_vcf/`  
- NUMTs: `numt_analysis/`  
- Consensus sequences: `consensus_bcftools/`  
- Phylogenetic tree: `consensus/`

---

## Dependencies

- Python 3.10  
- Conda packages: `pandas`, `biopython`, `pysam`, `matplotlib`, `openpyxl`  
- Bioinformatics tools: `samtools`, `minimap2`, `fastqc`, `multiqc`, `mafft`, `iqtree2`, `sniffles`, `Nextflow`, `openjdk`, `mamba`  

Install environment:

```bash
conda env create -f mito_env.yaml
conda activate mito_env
```

---
