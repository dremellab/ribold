###################################################################################
# bowtie2 index (built against the on-the-fly mRNA reference)
###################################################################################

rule bowtie2_index:
    input:
        fasta=join(REF_DIR, "ribold_mrna_reference.fa"),
    output:
        expand(join(REF_DIR, "ribold_mrna_reference.fa.{ext}.bt2"), ext=["1", "2", "3", "4", "rev.1", "rev.2"]),
    params:
        prefix=join(REF_DIR, "ribold_mrna_reference.fa"),
    threads: _get_threads("bowtie2_index", profile_config)
    container:
        config["containers"]["bowtie2"]
    log:
        join(_logdir("bowtie2_index"), "bowtie2_index.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        # TODO: implement -- bowtie2-build against {input.fasta}
        echo "TODO: implement bowtie2_index"
        for ext in 1 2 3 4 rev.1 rev.2; do
          touch "{params.prefix}.${{ext}}.bt2"
        done
        """


###################################################################################
# bowtie2 alignment -- high-stringency, tuned for short Ribo-seq reads
###################################################################################

rule bowtie2_align:
    input:
        trimmed=join(RESULTSDIR, "{sample}", "trim", "{sample}.trimmed.fastq.gz"),
        index=expand(join(REF_DIR, "ribold_mrna_reference.fa.{ext}.bt2"), ext=["1", "2", "3", "4", "rev.1", "rev.2"]),
    output:
        bam=join(RESULTSDIR, "{sample}", "align", "{sample}.aligned.sorted.bam"),
    params:
        sample="{sample}",
        prefix=join(REF_DIR, "ribold_mrna_reference.fa"),
        preset=config["bowtie2_align"]["preset"],
        k=str(config["bowtie2_align"]["k"]),
        extra_args=config["bowtie2_align"]["extra_args"],
    threads: _get_threads("bowtie2_align", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("bowtie2_align", profile_config, attempt),
    container:
        config["containers"]["bowtie2"]
    log:
        join(_logdir("bowtie2_align"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {output.bam})"
        # TODO: implement -- high-stringency bowtie2 alignment of {params.sample}
        # against {params.prefix} ({params.preset}, -k {params.k}), sorted BAM output.
        echo "TODO: implement bowtie2_align for {params.sample}"
        touch {output.bam}
        """
