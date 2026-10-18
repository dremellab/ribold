###################################################################################
# CDS count matrix (featureCounts over all genome BAMs)
# all tunables come from config["counting"]; columns follow the sample sheet order
###################################################################################

rule count_matrix:
    input:
        bams=expand(join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam"), sample=SAMPLES),
        gtf=FIXED_GTF,
    output:
        counts=join(RESULTSDIR, "counts", "ribold_cds_counts.tsv"),
        summary=join(RESULTSDIR, "counts", "ribold_cds_counts.featureCounts.summary"),
    params:
        raw=join(RESULTSDIR, "counts", "featureCounts.raw.txt"),
        feature_type=config["counting"]["feature_type"],
        attribute_type=config["counting"]["attribute_type"],
        strandedness=config["counting"]["strandedness"],
        extra_args=config["counting"]["extra_args"],
        counts_header="\t".join(["gene_id"] + SAMPLES),
        summary_header="\t".join(["Status"] + SAMPLES),
    threads: _get_threads("count_matrix", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("count_matrix", profile_config, attempt),
    container:
        config["containers"]["featurecounts"]
    log:
        join(_logdir("count_matrix"), "count_matrix.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        mkdir -p $(dirname {output.counts})
        featureCounts \
            -T {threads} \
            -t {params.feature_type} \
            -g {params.attribute_type} \
            -s {params.strandedness} \
            {params.extra_args} \
            -a {input.gtf} \
            -o {params.raw} \
            {input.bams}
        # featureCounts names columns by BAM path; use sample names instead
        {{ printf '%s\n' '{params.counts_header}'; tail -n +3 {params.raw} | cut -f1,7-; }} > {output.counts}
        {{ printf '%s\n' '{params.summary_header}'; tail -n +2 {params.raw}.summary; }} > {output.summary}
        rm -f {params.raw} {params.raw}.summary
        """
