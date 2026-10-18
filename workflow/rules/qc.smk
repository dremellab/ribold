###################################################################################
# riboWaltz P-site QC (transcriptome BAM); tunables come from config["ribowaltz"]
###################################################################################

RIBOWALTZ_ANNOTATION = join(REF_DIR, "ribowaltz_annotation.tsv")


rule ribowaltz_annotation:
    input:
        gtf=FIXED_GTF,
    output:
        annotation=RIBOWALTZ_ANNOTATION,
    params:
        script=join(SCRIPTS_DIR, "_ribowaltz_qc.R"),
    threads: _get_threads("ribowaltz_annotation", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("ribowaltz_annotation", profile_config, attempt),
    container:
        config["containers"]["ribowaltz"]
    log:
        join(_logdir("ribowaltz_annotation"), "ribowaltz_annotation.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        Rscript {params.script} annotation gtf={input.gtf} out={output.annotation}
        """


rule ribowaltz_qc:
    input:
        tx_bam=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.toTranscriptome.out.bam"),
        annotation=RIBOWALTZ_ANNOTATION,
    output:
        frame=join(RESULTSDIR, "ribowaltz", "{sample}", "{sample}.frame_summary.tsv"),
        offsets=join(RESULTSDIR, "ribowaltz", "{sample}", "{sample}.psite_offsets.tsv"),
    params:
        script=join(SCRIPTS_DIR, "_ribowaltz_qc.R"),
        outdir=join(RESULTSDIR, "ribowaltz", "{sample}"),
        len_min=config["ribowaltz"]["length_min"],
        len_max=config["ribowaltz"]["length_max"],
        min_cds_reads=config["ribowaltz"]["min_cds_reads"],
        flanking=config["ribowaltz"]["flanking"],
        extremity=config["ribowaltz"]["extremity"],
        utr5l=config["ribowaltz"]["metaprofile_utr5l"],
        cdsl=config["ribowaltz"]["metaprofile_cdsl"],
        utr3l=config["ribowaltz"]["metaprofile_utr3l"],
    threads: _get_threads("ribowaltz_qc", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("ribowaltz_qc", profile_config, attempt),
    container:
        config["containers"]["ribowaltz"]
    log:
        join(_logdir("ribowaltz_qc"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        Rscript {params.script} qc \
            tx_bam={input.tx_bam} \
            annotation={input.annotation} \
            sample={wildcards.sample} \
            outdir={params.outdir} \
            len_min={params.len_min} \
            len_max={params.len_max} \
            min_cds_reads={params.min_cds_reads} \
            flanking={params.flanking} \
            extremity={params.extremity} \
            utr5l={params.utr5l} \
            cdsl={params.cdsl} \
            utr3l={params.utr3l}
        """


###################################################################################
# MultiQC: explicit file lists so stray files cannot add duplicate samples
###################################################################################

rule multiqc:
    input:
        fastqc=expand(join(RESULTSDIR, "{sample}", "fastqc", "done.txt"), sample=SAMPLES),
        fastp=expand(join(RESULTSDIR, "{sample}", "trim", "{sample}.fastp.json"), sample=SAMPLES),
        bowtie2=expand(join(RESULTSDIR, "{sample}", "contaminants", "{sample}.bowtie2.log"), sample=SAMPLES),
        star=expand(join(RESULTSDIR, "{sample}", "star", "{sample}.Log.final.out"), sample=SAMPLES),
        counts=join(RESULTSDIR, "counts", "ribold_cds_counts.featureCounts.summary"),
    output:
        html=join(RESULTSDIR, "multiqc", "multiqc_report.html"),
    params:
        outdir=join(RESULTSDIR, "multiqc"),
        fastqc_dirs=lambda wildcards, input: " ".join(os.path.dirname(f) for f in input.fastqc),
    threads: _get_threads("multiqc", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("multiqc", profile_config, attempt),
    container:
        config["containers"]["multiqc"]
    log:
        join(_logdir("multiqc"), "multiqc.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        multiqc -f \
            -o {params.outdir} \
            -n multiqc_report.html \
            {params.fastqc_dirs} \
            {input.fastp} \
            {input.bowtie2} \
            {input.star} \
            {input.counts}
        """
