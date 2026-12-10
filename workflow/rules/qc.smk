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
# alignment summary: reads left after each step, per sample (as in HAROLD's
# alignmentqc/alignment_summary.tsv); idxstats splits mapped reads by contig
###################################################################################

rule bam_idxstats:
    input:
        bam=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam"),
        bai=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam.bai"),
    output:
        idxstats=join(RESULTSDIR, "{sample}", "star", "{sample}.idxstats.tsv"),
    threads: _get_threads("bam_idxstats", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("bam_idxstats", profile_config, attempt),
    container:
        config["containers"]["samtools"]
    log:
        join(_logdir("bam_idxstats"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        samtools idxstats {input.bam} > {output.idxstats}
        """


rule alignment_summary:
    input:
        fastp=expand(join(RESULTSDIR, "{sample}", "trim", "{sample}.fastp.json"), sample=SAMPLES),
        bowtie2=expand(join(RESULTSDIR, "{sample}", "contaminants", "{sample}.bowtie2.log"), sample=SAMPLES),
        star=expand(join(RESULTSDIR, "{sample}", "star", "{sample}.Log.final.out"), sample=SAMPLES),
        idxstats=expand(join(RESULTSDIR, "{sample}", "star", "{sample}.idxstats.tsv"), sample=SAMPLES),
        frames=expand(join(RESULTSDIR, "ribowaltz", "{sample}", "{sample}.frame_summary.tsv"), sample=SAMPLES),
        offsets=expand(join(RESULTSDIR, "ribowaltz", "{sample}", "{sample}.psite_offsets.tsv"), sample=SAMPLES),
        fc_summary=join(RESULTSDIR, "counts", "ribold_cds_counts.featureCounts.summary"),
        counts=join(RESULTSDIR, "counts", "ribold_cds_counts.tsv"),
        extra_fas=[ancient(f) for f in EXTRA_FAS],
        extra_gtfs=[ancient(g) for g in EXTRA_GTFS],
    output:
        summary=join(RESULTSDIR, "alignmentqc", "alignment_summary.tsv"),
        mqc=join(RESULTSDIR, "alignmentqc", "alignment_summary_mqc.tsv"),
    params:
        script=join(SCRIPTS_DIR, "_alignment_summary.py"),
        samples=" ".join(SAMPLES),
        rdna_contig=config["contaminants"]["rdna_contig"],
        extra_args=" ".join(
            f"--extra {e} {fa} {gtf}" for e, fa, gtf in zip(EXTRAS, EXTRA_FAS, EXTRA_GTFS)
        ),
    threads: _get_threads("alignment_summary", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("alignment_summary", profile_config, attempt),
    # pure-python script; the bowtie2 image has python 3.11
    container:
        config["containers"]["bowtie2"]
    log:
        join(_logdir("alignment_summary"), "alignment_summary.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        python3 -E {params.script} \
            --results-dir {RESULTSDIR} \
            --samples {params.samples} \
            --rdna-contig {params.rdna_contig} \
            {params.extra_args} \
            --fc-summary {input.fc_summary} \
            --counts {input.counts} \
            --output {output.summary} \
            --mqc-output {output.mqc}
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
        alignment_summary=join(RESULTSDIR, "alignmentqc", "alignment_summary_mqc.tsv"),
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
            {input.counts} \
            {input.alignment_summary}
        """
