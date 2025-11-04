#!/usr/bin/env python3
import pandas as pd
import os
import subprocess
import re

input_file = "output_mtdna2/variants.annotated.txt"
output_dir = "vcf"
os.makedirs(output_dir, exist_ok=True)

VCF_HEADER = """##fileformat=VCFv4.2
##reference=NC_012920.1
##contig=<ID=NC_012920.1,length=16569>
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=FAIL,Description="Fail the site if all alleles fail but for different reasons.">
##FILTER=<ID=base_qual,Description="alt median base quality">
##FILTER=<ID=clustered_events,Description="Clustered events observed in the tumor">
##FILTER=<ID=contamination,Description="contamination">
##FILTER=<ID=duplicate,Description="evidence for alt allele is overrepresented by apparent duplicates">
##FILTER=<ID=fragment,Description="abs(ref - alt) median fragment length">
##FILTER=<ID=germline,Description="Evidence indicates this site is germline, not somatic">
##FILTER=<ID=haplotype,Description="Variant near filtered variant on same haplotype.">
##FILTER=<ID=low_allele_frac,Description="Allele fraction is below specified threshold">
##FILTER=<ID=map_qual,Description="ref - alt median mapping quality">
##FILTER=<ID=multiallelic,Description="Site filtered because too many alt alleles pass tumor LOD">
##FILTER=<ID=n_ratio,Description="Ratio of N to alt exceeds specified ratio">
##FILTER=<ID=normal_artifact,Description="artifact_in_normal">
##FILTER=<ID=orientation,Description="orientation bias detected by the orientation bias mixture model">
##FILTER=<ID=panel_of_normals,Description="Blacklisted site in panel of normals">
##FILTER=<ID=position,Description="median distance of alt variants from end of reads">
##FILTER=<ID=possible_numt,Description="Allele depth is below expected coverage of NuMT in autosome">
##FILTER=<ID=slippage,Description="Site filtered due to contraction of short tandem repeat region">
##FILTER=<ID=strand_bias,Description="Evidence for alt allele comes from one read direction only">
##FILTER=<ID=strict_strand,Description="Evidence for alt allele is not represented in both directions">
##FILTER=<ID=weak_evidence,Description="Mutation does not meet likelihood threshold">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for ref and alt alleles">
##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele frequency of the alt allele">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency of the alt allele">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total read depth at the locus">
##INFO=<ID=SOURCE,Number=1,Type=String,Description="Derived from mtDNA-Server annotated.txt">
"""

df = pd.read_csv(input_file, sep="\t")
df = df.dropna(subset=["Pos", "Ref", "Variant"])
df["Sample"] = df["ID"].apply(lambda x: re.sub(r"\.sorted\.bam$", "", str(x)))

vcf_files = []

for sample, subdf in df.groupby("Sample"):
    sample_name = sample.split("/")[-1]
    output_vcf = os.path.join(output_dir, f"{sample_name}.vcf")

    with open(output_vcf, "w") as f:
        f.write(VCF_HEADER)
        f.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n")

        for _, row in subdf.iterrows():
            chrom = "NC_012920.1"
            pos = int(row["Pos"])
            ref = str(row["Ref"]).strip()
            alt_raw = str(row["Variant"]).strip()
            typ = int(row["Type"]) if "Type" in row and pd.notnull(row["Type"]) else 1

            if typ == 3:
                if alt_raw.startswith("-"):
                    deleted = alt_raw[1:]
                    ref = ref + deleted
                    alt_raw = row["Ref"]
                elif alt_raw.startswith("+"):
                    inserted = alt_raw[1:]
                    alt_raw = ref + inserted

            filt = row["Filter"] if pd.notnull(row["Filter"]) else "PASS"
            dp = row["Coverage"] if "Coverage" in row and pd.notnull(row["Coverage"]) else "."
            gt = row["GT"] if pd.notnull(row["GT"]) else "./."

            af_raw = str(row["VariantLevel"]) if "VariantLevel" in row else "."
            alts = [a.strip() for a in alt_raw.split(",") if a.strip()]
            afs = [a.strip() for a in af_raw.split(",") if a.strip()]

            try:
                dp_val = float(dp)
            except ValueError:
                dp_val = 0

            fmt = "GT:AD:AF:DP"

            for i, alt in enumerate(alts):
                af = afs[i] if i < len(afs) else "."
                af_val = float(af) if af != "." else 0
                ad_alt = int(dp_val * af_val) if dp_val > 0 else 0
                ad_ref = int(dp_val - ad_alt) if dp_val > 0 else 0
                sample_field = f"{gt}:{ad_ref},{ad_alt}:{af}:{dp}"
                info = f"AF={af};DP={dp};SOURCE=annotated_txt"
                f.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t{info}\t{fmt}\t{sample_field}\n")

    subprocess.run(["bgzip", "-f", output_vcf], check=True)
    subprocess.run(["tabix", "-p", "vcf", f"{output_vcf}.gz"], check=True)
    vcf_files.append(f"{output_vcf}.gz")

if len(vcf_files) > 1:
    merged_vcf = os.path.join(output_dir, "merged_samples.vcf.gz")
    subprocess.run(["bcftools", "merge", "-Oz", "-o", merged_vcf] + vcf_files, check=True)
    subprocess.run(["tabix", "-p", "vcf", merged_vcf], check=True)
    print(f"✔ All samples merged: {merged_vcf}")
else:
    print("⚠ Only one sample VCF, no merge needed.")

print("✔ Conversion complete.")
print(f"Output directory: {output_dir}")
