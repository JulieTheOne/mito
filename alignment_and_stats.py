#!/usr/bin/env python3
import subprocess
from pathlib import Path
import csv
import multiprocessing

# -----------------------------
# CONFIGURATION
# -----------------------------
CPU_CORES = multiprocessing.cpu_count()
THREADS = max(1, int(CPU_CORES * 0.8))
print(f">>> Using {THREADS} threads for alignment")

WORK_DIR = Path.cwd()
FASTQ_DIR = WORK_DIR / "fastq_filtered"
REF_FA = WORK_DIR / "NC_012920.1.fna"
MMI = WORK_DIR / "NC_012920.1.mmi"
SAM_DIR = WORK_DIR / "sam"
BAM_DIR = WORK_DIR / "bam"

for d in (SAM_DIR, BAM_DIR):
    d.mkdir(exist_ok=True)

# -----------------------------
# Build minimap2 index if missing
# -----------------------------
if not MMI.exists():
    subprocess.run(["minimap2", "-d", str(MMI), str(REF_FA)], check=True)

# -----------------------------
# Alignment & BAM processing
# -----------------------------
for fq in sorted(FASTQ_DIR.glob("*.fastq")) + sorted(FASTQ_DIR.glob("*.fastq.gz")):
    sample = fq.stem.replace(".fastq.gz","").replace(".fastq","")
    print(f"\n>>> Processing sample: {sample}")

    sam_file = SAM_DIR / f"{sample}.sam"
    bam_file = BAM_DIR / f"{sample}.bam"
    sorted_bam = BAM_DIR / f"{sample}.sorted.bam"

    subprocess.run([
        "minimap2", "-t", str(THREADS), "-ax", "map-ont", "--secondary=no",
        str(MMI), str(fq)
    ], stdout=open(sam_file, "w"), check=True)

    subprocess.run(["samtools", "view", "-b", "-o", str(bam_file), str(sam_file)], check=True)
    subprocess.run(["samtools", "sort", "-o", str(sorted_bam), str(bam_file)], check=True)
    subprocess.run(["samtools", "index", str(sorted_bam)], check=True)

    sam_file.unlink()
    bam_file.unlink()

print("\n✅ Alignment completed. Sorted BAM files with index generated.")

# -----------------------------
# BAM statistics using samtools
# -----------------------------
OUTPUT_FILE = BAM_DIR / "bam_stats_summary.csv"
HEADER = ["Sample", "Mapping_rate", "Average_depth", "Coverage", "Uniformity"]

rows = []

for bam in sorted(BAM_DIR.glob("*.sorted.bam")):
    sample = bam.stem.replace(".sorted","")
    print(f"Calculating stats for {sample}...")

    flagstat = subprocess.run(
        ["samtools", "flagstat", str(bam)],
        capture_output=True, text=True, check=True
    ).stdout
    mapping_rate = None
    for line in flagstat.splitlines():
        if "mapped (" in line and "%" in line:
            mapping_rate = float(line.split("(")[1].split("%")[0])
            break

    depth_file = BAM_DIR / f"{sample}.depth"
    subprocess.run(f"samtools depth -a {bam} > {depth_file}", shell=True, check=True)

    total_depth = 0
    covered_bases = 0
    depths = []
    with open(depth_file) as f:
        for line in f:
            _, _, d = line.strip().split()
            d = int(d)
            total_depth += d
            depths.append(d)
            if d > 0:
                covered_bases += 1

    genome_size = len(depths)
    avg_depth = total_depth / genome_size if genome_size > 0 else 0
    coverage = (covered_bases / genome_size * 100) if genome_size > 0 else 0

    threshold = max(0.2 * avg_depth, 20)
    uniform_bases = sum(1 for d in depths if d >= threshold)
    uniformity = (uniform_bases / genome_size * 100) if genome_size > 0 else 0

    depth_file.unlink()

    rows.append([
        sample,
        f"{mapping_rate:.2f}%",
        f"{avg_depth:.2f}",
        f"{coverage:.4f}%",
        f"{uniformity:.2f}%"
    ])

with open(OUTPUT_FILE, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(HEADER)
    writer.writerows(rows)

print(f"\n✅ BAM statistics saved to {OUTPUT_FILE}")
