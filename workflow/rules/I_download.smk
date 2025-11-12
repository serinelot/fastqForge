rule download_human_genome:
    """
    Télécharger le génome de référence humain (fichier fasta)
    depuis les serveurs FTP d’ENSEMBL, le décompresser
    puis le déplacer à son emplacement final.
    """
    output:
        genome = "data/references/genome_fa/Homo_sapiens.GRCh38.115.dna.primary_assembly.fa"
    params:
        link = config["download"]["human_genome_fa"]
    log:
        "logs/download/genome_fa.log"
    message: "Downloading and preparing human reference genome"
    shell:
        r"""
        mkdir -p data/references/genome_fa
        wget -O data/references/genome_fa/temp.fa.gz {params.link} \
          &> {log}
        gunzip -f data/references/genome_fa/temp.fa.gz \
          &>> {log}
        mv data/references/genome_fa/temp.fa {output.genome}
        """

rule download_human_gtf:
    """
    Téléchargement du fichier d'annotation depuis ENSEMBL (ou autre lien config),
    en conservant le nom original du fichier GTF.
    """
    output:
        gtf = "data/references/gtf/Homo_sapiens.GRCh38.115.gtf"
    params:
        link = config["download"]["human_gtf"]
    log:
        "logs/download/gtf.log"
    message: "Downloading and preparing human GTF"
    shell:
        r"""
        mkdir -p data/references/gtf
        wget -O data/references/gtf/temp.gtf.gz {params.link} &> {log}
        gunzip -f data/references/gtf/temp.gtf.gz &>> {log}
        mv data/references/gtf/temp.gtf {output.gtf}
        """

rule clone_coco:
    """
    Cloner le dépôt COCO pour la quantification des reads.
    """
    output:
        repo_dir = directory("git_repos/coco")
    params:
        url = config["path"]["coco_git_link"]
    log:
        "logs/download/coco_clone.log"
    message:
        "Cloning COCO repository"
    shell:
        r"""
        mkdir -p git_repos
        git clone {params.url} {output.repo_dir} &> {log}
        """

rule fai_to_chromsizes:
    """
    Génère le fichier .chrom.sizes à partir de l'index fasta (.fai).
    """
    input:
        fai = "data/references/genome_fa/Homo_sapiens.GRCh38.115.dna.primary_assembly.fa.fai"
    output:
        chrom_sizes = config["path"]["fai_to_chromsizes"]
    message:
        "Extraction des tailles de chromosomes depuis le .fai"
    shell:
        """
        cut -f1,2 {input.fai} > {output.chrom_sizes}
        """
