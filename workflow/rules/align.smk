###################################################################################
# STAR alignment -- EndToEnd, tuned for ~30 nt Ribo-seq footprints
# all tunables come from config["star"]; the GTF goes in at mapping time, as in HAROLD
###################################################################################

from uuid import uuid4


rule star_align:
    input:
        fq=join(RESULTSDIR, "{sample}", "contaminants", "{sample}.clean.fastq.gz"),
        sa=join(STAR_INDEX_DIR, "SA"),
        gtf=FIXED_GTF,
    output:
        bam=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam"),
        tx_bam=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.toTranscriptome.out.bam"),
        log_final=join(RESULTSDIR, "{sample}", "star", "{sample}.Log.final.out"),
        gene_counts=join(RESULTSDIR, "{sample}", "star", "{sample}.ReadsPerGene.out.tab"),
    params:
        star_index=STAR_INDEX_DIR,
        out_prefix=join(RESULTSDIR, "{sample}", "star", "{sample}."),
        tmpdir=lambda wildcards: join(TEMPDIR, "star_align", wildcards.sample, str(uuid4())),
        multimap_nmax=config["star"]["multimap_nmax"],
        mismatch_nmax=config["star"]["mismatch_nmax"],
        align_ends_type=config["star"]["align_ends_type"],
        sjdb_overhang_min=config["star"]["sjdb_overhang_min"],
        sam_attributes=config["star"]["sam_attributes"],
        extra_args=config["star"]["extra_args"],
    threads: _get_threads("star_align", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("star_align", profile_config, attempt),
    container:
        config["containers"]["star"]
    log:
        join(_logdir("star_align"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        mkdir -p $(dirname {output.bam})

        # STAR's --outTmpDir must not exist at launch
        tmpdir_parent=$(dirname "{params.tmpdir}")
        mkdir -p "$tmpdir_parent"
        test -w "$tmpdir_parent" || {{ echo "STAR tempdir parent not writable: $tmpdir_parent" >&2; exit 1; }}
        rm -rf "{params.tmpdir}"
        trap 'rm -rf "{params.tmpdir}"' EXIT

        STAR \
            --genomeDir {params.star_index} \
            --readFilesIn {input.fq} \
            --readFilesCommand zcat \
            --runThreadN {threads} \
            --sjdbGTFfile {input.gtf} \
            --outFileNamePrefix {params.out_prefix} \
            --outTmpDir {params.tmpdir} \
            --alignEndsType {params.align_ends_type} \
            --alignSJDBoverhangMin {params.sjdb_overhang_min} \
            --outFilterMultimapNmax {params.multimap_nmax} \
            --outFilterMismatchNmax {params.mismatch_nmax} \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes {params.sam_attributes} \
            --quantMode TranscriptomeSAM GeneCounts \
            {params.extra_args}
        """


###################################################################################
# BAM index (the STAR image has no samtools)
###################################################################################

rule index_bam:
    input:
        bam=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam"),
    output:
        bai=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam.bai"),
    threads: _get_threads("index_bam", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("index_bam", profile_config, attempt),
    container:
        config["containers"]["samtools"]
    log:
        join(_logdir("index_bam"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        samtools index -@ {threads} {input.bam} {output.bai}
        """
