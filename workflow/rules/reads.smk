
rule fastqc:
    input:
        r1 = lambda wc: config["species"][wc.species].get("hic_mixed").get("r1"),
        r2 = lambda wc: config["species"][wc.species].get("hic_mixed").get("r2"),
    output:
        odir=directory("results/fastqc/{species}/"),
    params:
        extra = ""
    log:
        "results/logs/fastqc/{species}.log"
    threads:
        8
    resources:
        runtime=60,
        mem_mb=20000,
        cpus_per_task=8
    shell:
        """
        mkdir -p {output.odir}
        fastqc -t {threads} -o {output.odir} {params.extra} {input.r1} {input.r2} &> {log}
        """

# ------------------------------------------------------------------------------
# trimming illumina
# ------------------------------------------------------------------------------
localrules: get_hic_reads
rule get_hic_reads:
    input:
        r1 = lambda wc: config["species"][wc.species].get("hic_mixed").get("r1"),
        r2 = lambda wc: config["species"][wc.species].get("hic_mixed").get("r2"),
    output:
        r1concat = temp("results/reads/hic_mixed/{species}_r1.concat.fastq.gz"),
        r2concat = temp("results/reads/hic_mixed/{species}_r2.concat.fastq.gz"),
    shell:
        """
        cat {input.r1} > {output.r1concat} &&
        cat {input.r2} > {output.r2concat}
        """

rule trimmomatic_hic:
    input:
        r1 = rules.get_hic_reads.output.r1concat,
        r2 = rules.get_hic_reads.output.r2concat,
    output:
        r1p="results/reads/hic_mixed/{species}_r1.trimmed.fastq.gz",
        r2p="results/reads/hic_mixed/{species}_r2.trimmed.fastq.gz",
        r1u=temp("results/reads/hic_mixed/{species}_r1.trimmed.unpaired.fastq.gz"),
        r2u=temp("results/reads/hic_mixed/{species}_r2.trimmed.unpaired.fastq.gz"),
    threads:
        32
    resources:
        runtime=480,
        mem_mb=12000,
        cpus=32
    singularity:
        config.get("TRIMMOMATIC_CONTAINER")
    params:
        trimmo_arg = config.get("extra_tool_args").get("trimmomatic_hic")
    shell:
        """
        trimmomatic PE -threads {threads} -phred33 {input.r1} {input.r2} {output.r1p} {output.r1u} {output.r2p} {output.r2u} {params.trimmo_arg}
        """


    