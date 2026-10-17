###################################################################################
# raw-read QC
###################################################################################

rule fastqc_raw:
    input:
        fastq=get_fastq,
    output:
        html=join(RESULTSDIR, "{sample}", "fastqc", "{sample}.raw_fastqc.html"),
        zip=join(RESULTSDIR, "{sample}", "fastqc", "{sample}.raw_fastqc.zip"),
    params:
        sample="{sample}",
    threads: _get_threads("fastqc_raw", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("fastqc_raw", profile_config, attempt),
    container:
        config["containers"]["fastqc"]
    log:
        join(_logdir("fastqc_raw"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {output.html})"
        # TODO: implement -- run fastqc on the raw Ribo-seq fastq
        echo "TODO: implement fastqc_raw for {params.sample}"
        touch {output.html} {output.zip}
        """


###################################################################################
# adapter trimming
###################################################################################

rule trim_adapters:
    input:
        fastq=get_fastq,
    output:
        trimmed=join(RESULTSDIR, "{sample}", "trim", "{sample}.trimmed.fastq.gz"),
        html=join(RESULTSDIR, "{sample}", "trim", "{sample}.fastp_report.html"),
        json=join(RESULTSDIR, "{sample}", "trim", "{sample}.fastp_report.json"),
    params:
        sample="{sample}",
        length_required=str(config["trim"]["length_required"]),
        qualified_quality_phred=str(config["trim"]["qualified_quality_phred"]),
    threads: _get_threads("trim_adapters", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("trim_adapters", profile_config, attempt),
    container:
        config["containers"]["fastp"]
    log:
        join(_logdir("trim_adapters"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {output.trimmed})"
        # TODO: implement -- adapter trimming/QC tuned for Ribo-seq short reads
        echo "TODO: implement trim_adapters for {params.sample}"
        touch {output.trimmed} {output.html} {output.json}
        """
