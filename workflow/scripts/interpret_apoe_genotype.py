# Script Snakemake pour interpréter les génotypes d'APOE
vcf_path = snakemake.input["vcf"]
output_path = snakemake.output[0]
sample_id = snakemake.wildcards["id"]

# Positions hg38 -> SNP ID
SNPs = {
    45411941: "rs429358",
    45412079: "rs7412"
}

results = { snp: ("NA", "NA") for snp in SNPs.values() }

def get_genotype(gt_field, ref, alt):
    if gt_field in {"0/0", "0|0"}:
        return f"{ref}/{ref}"
    elif gt_field in {"1/1", "1|1"}:
        return f"{alt}/{alt}"
    elif gt_field in {"0/1", "1/0", "0|1", "1|0"}:
        return f"{ref}/{alt}"
    else:
        return "NA"

with open(vcf_path, "r") as vcf:
    for line in vcf:
        if line.startswith("#"):
            continue
        fields = line.strip().split("\t")
        pos = int(fields[1])
        if pos in SNPs:
            snp_id = SNPs[pos]
            ref = fields[3]
            alt = fields[4]
            gt = fields[9].split(":")[0]
            allele_str = get_genotype(gt, ref, alt)
            results[snp_id] = (allele_str, gt)

with open(output_path, "w") as out:
    out.write(f"Sample: {sample_id}\n")
    for snp_id, (allele, gt) in results.items():
        out.write(f"{snp_id}: {allele} (GT={gt})\n")