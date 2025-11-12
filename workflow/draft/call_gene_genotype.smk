rule call_gene_genotype:
    input:
        bam = "results/alignment/star/{id}/Aligned.sortedByCoord.out.bam",
        bai = "results/alignment/star/{id}/Aligned.sortedByCoord.out.bam.bai",
        ref = rules.download_human_genome.output.genome
    output:
        vcf = "results/genotyping/{id}/{gene}.vcf"
    params:
        region = lambda wildcards: snp_df.set_index("gene").loc[wildcards.gene, "region"]
    conda:
        "../envs/freebayes.yml"
    threads: 1
    log:
        "logs/genotyping/{gene}_{id}.log"
    shell:
        r"""
        mkdir -p $(dirname {output.vcf})
        freebayes -f {input.ref} -r {params.region} {input.bam} > {output.vcf} 2>> {log}
        """