rule aggregate_gene_genotypes:
    input:
        lambda wildcards: expand("results/genotyping/{id}/{gene}_genotype.txt", id=id_list, gene=[wildcards.gene])
    output:
        summary = "results/genotyping/summary/{gene}_all_genotypes.tsv"
    conda:
        "../envs/samtools.yml"
    threads: 1
    script:
        "../scripts/aggregate_generic_genotypes.py"