rule call_sh2b3_genotype:
    """
    Utilise FreeBayes pour appeler plusieurs SNPs dans SH2B3.
    Exemples : rs3184504 (chr12:111404730), rs7310615 (chr12:111446804)
    """
    input:
        bam = "results/alignment/star/{id}/Aligned.sortedByCoord.out.bam",
        bai = "results/alignment/star/{id}/Aligned.sortedByCoord.out.bam.bai",
        ref = rules.download_human_genome.output.genome
    output:
        vcf = "results/genotyping/{id}/sh2b3.vcf"
    params:
        region = "12:111400000-111450000" 
    conda:
        "../envs/freebayes.yml"
    threads: 1
    log:
        "logs/genotyping/sh2b3_{id}.log"
    shell:
        r"""
        mkdir -p $(dirname {output.vcf})
        freebayes -f {input.ref} -r {params.region} {input.bam} > {output.vcf} 2>> {log}
        """

rule interpret_sh2b3_genotype:
    """
    Interprète les génotypes de plusieurs SNPs dans SH2B3 à partir du VCF FreeBayes.
    """
    input:
        vcf = "results/genotyping/{id}/sh2b3.vcf"
    output:
        txt = "results/genotyping/{id}/sh2b3_genotype.txt"
    conda:
        "../envs/samtools.yml"
    threads: 1
    resources:
        mem_mb = 128,
        time = "00:01:00"
    script:
        "../scripts/interpret_sh2b3_genotype.py"

rule aggregate_sh2b3_genotypes:
    """
    Agrège tous les fichiers *_genotype.txt en un seul TSV global pour SH2B3.
    """
    input:
        expand("results/genotyping/{id}/sh2b3_genotype.txt", id = id_list)
    output:
        summary = "results/genotyping/summary/sh2b3_all_genotypes.tsv"
    conda:
        "../envs/samtools.yml" 
    threads: 1
    script:
        "../scripts/aggregate_sh2b3_genotypes.py"

rule call_apoe_genotype:
    """
    Utilise FreeBayes pour appeler rs429358 et rs7412 dans APOE.
    Positions hg38 : 19:45411941 et 19:45412079.
    """
    input:
        bam = "results/alignment/star/{id}/Aligned.sortedByCoord.out.bam",
        bai = "results/alignment/star/{id}/Aligned.sortedByCoord.out.bam.bai",
        ref = rules.download_human_genome.output.genome
    output:
        vcf = "results/genotyping/{id}/apoe.vcf"
    params:
        region = "19:45411000-45413000" 
    conda:
        "../envs/freebayes.yml"
    threads: 1
    log:
        "logs/genotyping/apoe_{id}.log"
    shell:
        r"""
        mkdir -p $(dirname {output.vcf})
        freebayes -f {input.ref} -r {params.region} {input.bam} > {output.vcf} 2>> {log}
        """

rule interpret_apoe_genotype:
    """
    Interprète les génotypes de rs429358 et rs7412 (APOE) à partir du VCF FreeBayes.
    """
    input:
        vcf = "results/genotyping/{id}/apoe.vcf"
    output:
        txt = "results/genotyping/{id}/apoe_genotype.txt"
    conda:
        "../envs/samtools.yml"
    threads: 1
    resources:
        mem_mb = 128,
        time = "00:01:00"
    script:
        "../scripts/interpret_apoe_genotype.py"

rule aggregate_apoe_genotypes:
    """
    Agrège tous les fichiers *_genotype.txt en un seul TSV global pour APOE.
    """
    input:
        expand("results/genotyping/{id}/apoe_genotype.txt", id=id_list)
    output:
        summary = "results/genotyping/summary/apoe_all_genotypes.tsv"
    conda:
        "../envs/samtools.yml"
    threads: 1
    script:
        "../scripts/aggregate_apoe_genotypes.py"


