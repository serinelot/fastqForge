rule interpret_gene_genotype:
    input:
        vcf = "results/genotyping/{id}/{gene}.vcf"
    output:
        txt = "results/genotyping/{id}/{gene}_genotype.txt"
    conda:
        "../envs/samtools.yml"
    threads: 1
    script:
        "../scripts/interpret_generic_genotype.py"