import pandas as pd
import re

# --- Entrées Snakemake ---
vcf_path = snakemake.input["vcf"]
output_path = snakemake.output["txt"]
gene = snakemake.wildcards["gene"]
sample_id = snakemake.wildcards["id"]

# --- Lire les SNPs cibles depuis le TSV ---
snp_df = pd.read_csv("data/references/snp_targets.tsv", sep="\t")
snp_list = snp_df[snp_df["gene"] == gene]["snps"].values[0].split(",")

# --- Initialiser dictionnaire de résultats ---
results = {snp: "NA (GT=NA)" for snp in snp_list}

with open(vcf_path, "r") as f:
    for line in f:
        if line.startswith("#"):
            continue
        fields = line.strip().split("\t")
        chrom, pos, _id, ref, alt, _, _, info, fmt, sample = fields[:10]

        # Essayer de récupérer l'ID via la colonne INFO (si champ 3 vide)
        match = re.search(r"ID=([^;]+)", info)
        snp_id = match.group(1) if match else _id

        if snp_id not in snp_list:
            continue

        fmt_fields = fmt.split(":")
        sample_fields = sample.split(":")

        if "GT" not in fmt_fields:
            continue

        gt_idx = fmt_fields.index("GT")
        gt = sample_fields[gt_idx]

        if gt in ["./.", "."]:
            continue

        alleles = gt.replace("|", "/").split("/")
        all_bases = [ref] + alt.split(",")

        try:
            call = "/".join([all_bases[int(i)] for i in alleles])
        except:
            call = "NA"

        results[snp_id] = f"{call} (GT={gt})"

# --- Écriture du fichier de sortie ---
with open(output_path, "w") as out:
    out.write(f"Sample: {sample_id}\n")
    for snp in snp_list:
        out.write(f"{snp}: {results[snp]}\n")