###################################################################################
# read counting / annotation into a count matrix
###################################################################################

rule count_matrix:
    input:
        bams=expand(join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam"), sample=SAMPLES),
    output:
        counts=join(RESULTSDIR, "counts", "ribold_count_matrix.tsv"),
    params:
        feature_type=config["counting"]["feature_type"],
        attribute_type=config["counting"]["attribute_type"],
        extra_args=config["counting"]["extra_args"],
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
        mkdir -p "$(dirname {output.counts})"
        # TODO: implement -- featureCounts/annotation of {input.bams} into a
        # single sample x feature count matrix ({params.feature_type}/{params.attribute_type}).
        echo "TODO: implement count_matrix"
        touch {output.counts}
        """
