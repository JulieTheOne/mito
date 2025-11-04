#!/usr/bin/env python3
import os
import subprocess
from pathlib import Path
from Bio import SeqIO
import math
import statistics
import pandas as pd
import multiprocessing
from tqdm import tqdm
import gzip

# -----------------------------
# CONFIGURATION
# -----------------------------
CPU_CORES = multiprocessing.cpu_count()
THREADS = max(1, int(CPU_CORES * 0.8))
print(f">>> Using {THREADS} threads for QC")
THREADS_STR = str(THREADS)

WORK_DIR = Path.cwd()
FASTQ_DIR = WORK_DIR / "fastq"
FILTERED_DIR = WORK_DIR / "fastq_filtered"

QC_DIR = WORK_DIR / "qc_results"
FASTQC_DIR = QC_DIR / "fastqc"
MULTIQC_DIR = QC_DIR / "multiqc"

os.makedirs(FILTERED_DIR, exist_ok=True)
os.makedirs(FASTQC_DIR, exist_ok=True)
os.makedirs(MULTIQC_DIR, exist_ok=True)

# -----------------------------
# FUNCTION DEFINITIONS
# -----------------------------
def phred_to_error_prob(q):
    return 10 ** (-q / 10)

def fastq_stats(filepath):
    total_bases = 0
    total_q = 0
    total_error_prob = 0.0
    read_mean_qs = []
    read_lengths = []
    gc_count = 0
    n_count = 0
    base_error = {"A":0.0,"C":0.0,"G":0.0,"T":0.0}
    base_count = {"A":0,"C":0,"G":0,"T":0}
    
    open_func = gzip.open if filepath.suffix==".gz" else open
    with open_func(filepath,"rt") as f:
        for record in SeqIO.parse(f,"fastq"):
            seq = str(record.seq).upper()
            quals = record.letter_annotations["phred_quality"]
            read_len = len(seq)
            read_lengths.append(read_len)
            gc_count += seq.count("G") + seq.count("C")
            n_count += seq.count("N")
            total_bases += read_len
            total_q += sum(quals)
            total_error_prob += sum(phred_to_error_prob(q) for q in quals)
            read_mean_qs.append(sum(quals)/read_len if read_len>0 else 0)
            
            for base, q in zip(seq, quals):
                if base in base_count:
                    base_count[base] += 1
                    base_error[base] += phred_to_error_prob(q)
    
    if total_bases > 0:
        base_weighted_mean_q = total_q / total_bases
        mean_error_rate = total_error_prob / total_bases
        q_equiv = -10 * math.log10(mean_error_rate) if mean_error_rate>0 else 0
        read_weighted_mean_q = sum(read_mean_qs)/len(read_mean_qs) if read_mean_qs else 0
        gc_content = gc_count / total_bases
        n_content = n_count / total_bases
        read_len_mean = statistics.mean(read_lengths)
        read_len_median = statistics.median(read_lengths)
        N50 = calculate_N50(read_lengths)
        num_reads = len(read_lengths)
        base_error_rate = {b: (base_error[b]/base_count[b] if base_count[b]>0 else 0) for b in "ACGT"}
    else:
        base_weighted_mean_q = q_equiv = read_weighted_mean_q = 0
        mean_error_rate = 0
        gc_content = n_content = 0
        read_len_mean = read_len_median = N50 = num_reads = 0
        base_error_rate = {b:0 for b in "ACGT"}
    
    return {
        "Total_bases": total_bases,
        "Base_weighted_mean_Q": round(base_weighted_mean_q,2),
        "Q_equiv": round(q_equiv,2),
        "Read_weighted_mean_Q": round(read_weighted_mean_q,2),
        "GC_content(%)": round(gc_content*100,2),
        "N_content(%)": round(n_content*100,2),
        "Read_length_mean": round(read_len_mean,1),
        "Read_length_median": round(read_len_median,1),
        "N50": N50,
        "Number_of_reads": num_reads,
        "Mean_error_rate": round(mean_error_rate,6),
        "A_error_rate": round(base_error_rate["A"],6),
        "C_error_rate": round(base_error_rate["C"],6),
        "G_error_rate": round(base_error_rate["G"],6),
        "T_error_rate": round(base_error_rate["T"],6)
    }

def calculate_N50(lengths):
    if not lengths:
        return 0
    lengths_sorted = sorted(lengths, reverse=True)
    total = sum(lengths_sorted)
    cumsum = 0
    for l in lengths_sorted:
        cumsum += l
        if cumsum >= total/2:
            return l
    return 0

def parse_fastqc_summary(summary_file):
    data = {}
    with open(summary_file) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts)<2:
                continue
            key, value = parts[0], parts[1]
            if key=="Total Sequences":
                data["Total Sequences (FastQC)"] = int(value.replace(",",""))
            elif key=="Sequence length":
                if "-" in value:
                    v = value.split("-")
                    data["Sequence Length"] = int(v[0])
                else:
                    data["Sequence Length"] = int(value)
            elif key=="%GC":
                data["GC Content (FastQC)"] = float(value.replace("%",""))
            elif key=="Total Bases":
                v = value.replace(" ","").replace(",","")
                if v.lower().endswith("bp"):
                    v = v[:-2]
                elif v.lower().endswith("kb"):
                    v = float(v[:-2])*1e3
                elif v.lower().endswith("mb"):
                    v = float(v[:-2])*1e6
                data["Total Bases (FastQC)"] = int(v)
    return data

# -----------------------------
# STEP 1: FastQC
# -----------------------------
print("\n>>> Running FastQC on filtered FASTQ files...")
os.makedirs(FASTQC_DIR / "filtered", exist_ok=True)
subprocess.run(f"fastqc -t {THREADS_STR} {FILTERED_DIR}/*.fastq -o {FASTQC_DIR / 'filtered'}", shell=True, check=True)

# -----------------------------
# STEP 2: MultiQC
# -----------------------------
subprocess.run(["multiqc", str(FASTQC_DIR / "filtered"), "-o", str(MULTIQC_DIR)], check=True)

# -----------------------------
# STEP 3: Extract stats + combine
# -----------------------------
results = []
fastq_files = sorted(FILTERED_DIR.glob("*.fastq"))

print("\n>>> Calculating per-sample statistics...")
for fq in tqdm(fastq_files, desc="Processing FASTQ"):
    sample = fq.stem.replace("_filtered","")
    stats = fastq_stats(fq)
    
    # FastQC summary
    summary_file = FASTQC_DIR / "filtered" / f"{sample}_fastqc" / "fastqc_data.txt"
    if summary_file.exists():
        fastqc_data = parse_fastqc_summary(summary_file)
    else:
        fastqc_data = {"Total Sequences (FastQC)":0,"Total Bases (FastQC)":0,"Sequence Length":0,"GC Content (FastQC)":0}
    
    combined = {"Sample": sample}
    combined.update(fastqc_data)
    combined.update(stats)
    results.append(combined)

df = pd.DataFrame(results)
output_file = QC_DIR / "fastq_quality_summary.xlsx"
df.to_excel(output_file, index=False)
print(f"\n✅ QC summary saved to {output_file}")
