import glob
import os

# Récupérer tous les fichiers *_genotype.txt
genotype_files = sorted(glob.glob("results/genotyping/*/sh2b3_genotype.txt"))

# Collecte
samples = []
snp_names = []
data = {}

for filepath in genotype_files:
    with open(filepath) as f:
        lines = f.readlines()
        sample_id = lines[0].strip().split(":")[1].strip()
        samples.append(sample_id)
        data[sample_id] = {}

        for line in lines[1:]:
            if line.strip():
                snp_id, rest = line.strip().split(":", 1)
                genotype = rest.strip().split("(")[0].strip()
                data[sample_id][snp_id] = genotype
                if snp_id not in snp_names:
                    snp_names.append(snp_id)

# Écrire le fichier TSV de sortie
with open(snakemake.output["summary"], "w") as out:
    out.write("Sample\t" + "\t".join(snp_names) + "\n")
    for sample in samples:
        genotypes = [data[sample].get(snp, "NA") for snp in snp_names]
        out.write(sample + "\t" + "\t".join(genotypes) + "\n")
