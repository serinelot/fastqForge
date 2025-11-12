import pandas as pd
from pathlib import Path

# Chemins depuis config/config.json
fastq_dir   = config["path"]["fastq"].rstrip("/") + "/"       # e.g. "data/fastq/"
sra_list    = config["fastq"]["sra_list"]                     # e.g. "data/references/sra_id_wget.txt"

# ─── Règle 1 : téléchargement ────────────────────────────────────────────────────
rule fastq_download:
    """
    Télécharger tous les FASTQ listés dans sra_list vers data/fastq/,
    puis marquer la fin avec data/references/download_fastq.done
    """
    input:
        sra = sra_list
    output:
        touch("data/references/download_fastq.done")
    run:
        # Créer le dossier de destination
        Path(fastq_dir).mkdir(parents=True, exist_ok=True)

        # Lancer wget
        shell(f"wget -i {input.sra} -P {fastq_dir}")

        # Vérifier qu’au moins un .fastq.gz est présent
        fastqs = list(Path(fastq_dir).glob("*.fastq.gz"))
        if not fastqs:
            raise RuntimeError(f"Aucun FASTQ téléchargé dans {fastq_dir}")

        # Créer le marqueur
        Path(output[0]).touch()