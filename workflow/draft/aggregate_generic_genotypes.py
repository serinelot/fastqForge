import pandas as pd
import os

# --- Entrées depuis Snakemake ---
txt_files = snakemake.input
output_file = snakemake.output[0]

# --- Construire une table avec les résultats ---
data = {}

for txt in txt_files:
    with open(txt) as f:
        lines = f.read().strip().splitlines()
        sample = lines[0].split(":")[1].strip()
        snp_calls = {}
        for line in lines[1:]:
            if ":" in line:
                snp_id, call = line.split(":")
                snp_calls[snp_id.strip()] = call.strip().split(" ")[0]  # garde que le génotype ex: A/G
        data[sample] = snp_calls

# --- Convertir en DataFrame ---
df = pd.DataFrame.from_dict(data, orient="index")
df.index.name = "Sample"
df = df.sort_index()

# --- Sauvegarder ---
df.to_csv(output_file, sep="\t")