#!/usr/bin/env python3
import subprocess
from pathlib import Path
import pysam
import pandas as pd
import re
import multiprocessing
from Bio import SeqIO

# =========================
# CONFIGURATION
# =========================

CPU_CORES = multiprocessing.cpu_count()
THREADS = max(1, int(CPU_CORES * 0.8))
print(f">>> Using {THREADS} threads for NUMTs analysis")

work = Path.cwd()
fastq_dir = work / "fastq_filtered"
hg38_fa_source = work / "hg38.fa"
rCRS_fa_source = work / "NC_012920.1.fna"

# Output directories
numt_dir = work / "numt_analysis"
ref_fa = numt_dir / "hg38_rCRS.fa"
mmi = numt_dir / "hg38_rCRS.mmi"
sam_dir = numt_dir / "hg38_sam"
bam_dir = numt_dir / "hg38_bam"
numt_dir.mkdir(exist_ok=True)
sam_dir.mkdir(exist_ok=True)
bam_dir.mkdir(exist_ok=True)

# NUMTs filtering parameters
MAPQ_THRESHOLD = 20
RCRS_CONTIG = "rCRS"
NUMTS_BED = None  # Optional BED file of NUMTs

# =========================
# 1) Prepare combined reference (hg38 + rCRS)
# =========================
if not ref_fa.exists():
    print(">>> Generating combined reference hg38_rCRS.fa ...")
    hg38_nochrM = numt_dir / "hg38_nochrM.fa"

    # Remove chrM from hg38
    subprocess.run(
        f"awk '/^>/{{f=($0==\">chrM\"?0:1)}} f' {hg38_fa_source} > {hg38_nochrM}",
        shell=True, check=True
    )

    # Rename rCRS contig
    rCRS_renamed = numt_dir / "rCRS_renamed.fna"
    records = list(SeqIO.parse(rCRS_fa_source, "fasta"))
    records[0].id = "rCRS"
    records[0].description = ""
    SeqIO.write(records, rCRS_renamed, "fasta")

    # Combine hg38_nochrM + rCRS
    with open(ref_fa, "w") as out_f:
        with open(hg38_nochrM) as f1:
            out_f.write(f1.read())
        with open(rCRS_renamed) as f2:
            out_f.write(f2.read())

    # Index the reference
    subprocess.run(["samtools", "faidx", str(ref_fa)], check=True)

    # Clean up temporary files
    hg38_nochrM.unlink()
    rCRS_renamed.unlink()

# =========================
# 2) Build minimap2 index
# =========================
if not mmi.exists():
    print(">>> Building minimap2 index ...")
    subprocess.run(["minimap2", "-d", str(mmi), str(ref_fa)], check=True)

# =========================
# 3) Align FASTQ -> SAM -> sorted BAM
# =========================
for fq in sorted(fastq_dir.glob("*.fastq")):
    sample = fq.stem
    print(f"\n>>> Processing sample: {sample}")

    sam = sam_dir / f"{sample}.sam"
    bam = bam_dir / f"{sample}.bam"
    sorted_bam = bam_dir / f"{sample}.sorted.bam"

    subprocess.run(
        ["minimap2", "-t", str(THREADS), "-ax", "map-ont", str(mmi), str(fq)],
        stdout=open(sam, "w"),
        check=True
    )

    subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "sort", "-o", str(sorted_bam), str(bam)], check=True)
    subprocess.run(["samtools", "index", str(sorted_bam)], check=True)

    sam.unlink()
    bam.unlink()

print("\n✅ All samples processed: sorted BAM + index generated.")

# =========================
# 4) NUMTs Analysis
# =========================
def parse_bed(bed_path):
    return pd.read_csv(bed_path, sep="\t", header=None, names=["chrom","start","end","name"])

def contig_category(contig):
    if re.match(r"^chr[0-9XY]+$", contig):
        return "primary"
    return "alt/decoy"

summary_all = []

for bam_file in sorted(bam_dir.glob("*.sorted.bam")):
    sample = bam_file.stem.replace(".sorted","")
    print(f"\n>>> Analyzing NUMTs for sample: {sample}")

    bam = pysam.AlignmentFile(bam_file, "rb")

    mt_reads, nuc_reads, all_reads = set(), set(), set()
    read_alignments = {}

    for read in bam.fetch(until_eof=True):
        if read.is_unmapped: 
            continue
        if read.mapping_quality < MAPQ_THRESHOLD: 
            continue

        all_reads.add(read.query_name)
        aln_info = {
            "contig": read.reference_name,
            "start": read.reference_start,
            "end": read.reference_end,
            "ref_span": read.reference_end - read.reference_start,
            "query_len": read.query_alignment_length,
            "mapq": read.mapping_quality,
            "flag": read.flag
        }
        read_alignments.setdefault(read.query_name, []).append(aln_info)

        if read.reference_name == RCRS_CONTIG:
            mt_reads.add(read.query_name)
        else:
            nuc_reads.add(read.query_name)

    mt_only = mt_reads - nuc_reads
    nuc_only = nuc_reads - mt_reads
    both_reads = mt_reads & nuc_reads
    total_reads = len(all_reads)

    # Save sample summary
    summary_df = pd.DataFrame([{
        "Sample": sample,
        "Total_reads": total_reads,
        "MT_reads": len(mt_reads),
        "Nuclear_reads": len(nuc_reads),
        "Both_reads": len(both_reads),
        "MT_only": len(mt_only),
        "Nuclear_only": len(nuc_only),
        "MT_pct": len(mt_reads)/total_reads*100 if total_reads else 0,
        "Nuclear_pct": len(nuc_reads)/total_reads*100 if total_reads else 0,
        "Both_pct": len(both_reads)/total_reads*100 if total_reads else 0
    }])
    summary_all.append(summary_df)
    summary_df.to_excel(numt_dir/f"numt_summary_{sample}.xlsx", index=False)

    # Save chromosome counts
    chrom_counts = {}
    for readname, alns in read_alignments.items():
        for aln in alns:
            chrom_counts.setdefault(aln["contig"], set()).add(readname)
    chrom_df = pd.DataFrame([{
        "Contig": c,
        "Category": contig_category(c),
        "Unique_reads": len(s)
    } for c,s in chrom_counts.items()])
    chrom_df.to_excel(numt_dir/f"chrom_counts_{sample}.xlsx", index=False)

    # Save reads aligned to both MT and nuclear
    both_details = []
    for readname in both_reads:
        alns = read_alignments[readname]
        mt_alns = [a for a in alns if a["contig"]==RCRS_CONTIG]
        nuc_alns = [a for a in alns if a["contig"]!=RCRS_CONTIG]
        for m in mt_alns:
            for n in nuc_alns:
                both_details.append({
                    "Read": readname,
                    "MT_contig": m["contig"],
                    "MT_start": m["start"],
                    "MT_end": m["end"],
                    "MT_ref_span": m["ref_span"],
                    "MT_query_len": m["query_len"],
                    "MT_mapq": m["mapq"],
                    "Nuclear_contig": n["contig"],
                    "Nuclear_start": n["start"],
                    "Nuclear_end": n["end"],
                    "Nuclear_ref_span": n["ref_span"],
                    "Nuclear_query_len": n["query_len"],
                    "Nuclear_mapq": n["mapq"],
                    "Nuclear_category": contig_category(n["contig"])
                })
    both_df = pd.DataFrame(both_details)
    both_df.to_excel(numt_dir/f"both_reads_details_{sample}.xlsx", index=False)

# =========================
# 5) Combine summary for all samples
# =========================
summary_all_df = pd.concat(summary_all, ignore_index=True)
summary_all_df.to_excel(numt_dir/"numt_summary_all.xlsx", index=False)
print(f"\n✅ Combined summary saved to {numt_dir/'numt_summary_all.xlsx'}")
