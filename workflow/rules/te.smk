###################################################################################
###################################################################################
# Translation efficiency (TE) from RIBOLD Ribo-seq and HAROLD RNA-seq CDS counts
# runs only when te.rna_counts is set; samples are paired per groupName
###################################################################################

rule translation_efficiency:
    input:
        ribo_counts=join(RESULTSDIR, "counts", "ribold_cds_counts.tsv"),
        ribo_samples=MANIFEST_FILE,
        rna_counts=TE_RNA_COUNTS,
        rna_samples=TE_RNA_SAMPLES,
        gtf=FIXED_GTF,
        extra_gtfs=[ancient(g) for g in EXTRA_GTFS],
    output:
        long=join(RESULTSDIR, "te", "te_by_group.tsv"),
        matrix=join(RESULTSDIR, "te", "te_matrix.tsv"),
        log=join(RESULTSDIR, "te", "te_pairing.log"),
    params:
        script=join(SCRIPTS_DIR, "_te.py"),
        host=HOST,
        library_size=config["te"].get("library_size", "all"),
        min_count=config["te"].get("min_count", 10),
        reference_group=str(config["te"].get("reference_group", "") or ""),
        extra_args=" ".join(f"--extra {e} {gtf}" for e, gtf in zip(EXTRAS, EXTRA_GTFS)),
    threads: _get_threads("translation_efficiency", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("translation_efficiency", profile_config, attempt),
    # pure-python script; the bowtie2 image has python 3.11
    container:
        config["containers"]["bowtie2"]
    log:
        join(_logdir("translation_efficiency"), "translation_efficiency.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        python3 -E {params.script} \
            --ribo-counts {input.ribo_counts} \
            --ribo-samples {input.ribo_samples} \
            --rna-counts {input.rna_counts} \
            --rna-samples {input.rna_samples} \
            --gtf {input.gtf} \
            {params.extra_args} \
            --host {params.host} \
            --library-size {params.library_size} \
            --min-count {params.min_count} \
            --reference-group "{params.reference_group}" \
            --output {output.long} \
            --matrix-output {output.matrix} \
            --log-output {output.log}
        """
