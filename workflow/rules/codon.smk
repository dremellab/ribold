###################################################################################
###################################################################################
# Codon usage of host and virus CDSs (sequence based) and, with te.rna_counts set,
# codon usage vs translation efficiency. Runs only when codon.counts is set.
###################################################################################

CODON_SEQ_DIR = join(RESULTSDIR, "codon_analysis", "sequence_based")
CODON_INT_DIR = join(RESULTSDIR, "codon_analysis", "integration")
CODON_SEQ_PLOTS = [
    "codon_frequency_host_vs_virus",
    "rscu_heatmap",
    "synonymous_codon_usage",
    "cai_distributions",
    "gc3_vs_cai",
    "codon_usage_pca",
]
CODON_INT_TABLES = [
    "gene_codon_TE_matrix",
    "codon_TE_correlations",
    "regression_results",
    "high_TE_genes",
    "low_TE_genes",
    "host_virus_like_codon_usage",
    "stratification_tests",
    "timecourse_codon_TE_analysis",
    "integration_summary",
]
CODON_INT_PLOTS = [
    "cai_vs_log2_te",
    "gc3_vs_log2_te",
    "correlation_timecourse",
    "regression_coefficients",
    "stratification_cai_hpi8_hsv1",
]


rule codon_sequence_usage:
    input:
        host_fa=HOST_FA,
        host_gtf=HOST_GTF,
        virus_fa=CODON_VIRUS_FA,
        virus_gtf=CODON_VIRUS_GTF,
        counts=CODON_COUNTS,
    output:
        fasta=join(CODON_SEQ_DIR, "cds_sequences.fasta"),
        validation=join(CODON_SEQ_DIR, "cds_validation.tsv"),
        counts_table=join(CODON_SEQ_DIR, "gene_codon_counts.tsv"),
        frequencies=join(CODON_SEQ_DIR, "gene_codon_frequencies.tsv"),
        rscu=join(CODON_SEQ_DIR, "gene_rscu.tsv"),
        cai=join(CODON_SEQ_DIR, "gene_cai.tsv"),
        gc=join(CODON_SEQ_DIR, "gene_gc_content.tsv"),
        aa=join(CODON_SEQ_DIR, "gene_amino_acid_composition.tsv"),
        weights=join(CODON_SEQ_DIR, "codon_reference_weights.tsv"),
        sensitivity=join(CODON_SEQ_DIR, "cai_reference_sensitivity.tsv"),
        host_vs_virus=join(CODON_SEQ_DIR, "host_vs_virus_codon_usage.tsv"),
        metrics=join(CODON_SEQ_DIR, "host_vs_virus_gene_metrics.tsv"),
        composition=join(CODON_SEQ_DIR, "host_vs_virus_composition.tsv"),
        plots=expand(join(CODON_SEQ_DIR, "plots", "{plot}.png"), plot=CODON_SEQ_PLOTS),
    params:
        script=join(SCRIPTS_DIR, "codon", "run_sequence_based.py"),
        outdir=CODON_SEQ_DIR,
        mock_cols=" ".join(CODON_MOCK_COLS),
        n_ref=config["codon"].get("n_ref", 500),
        n_ref_large=config["codon"].get("n_ref_large", 1000),
        virus_prefix=config["codon"].get("virus_prefix", ""),
    threads: _get_threads("codon_sequence_usage", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("codon_sequence_usage", profile_config, attempt),
    # python 3.11 with numpy, scipy and matplotlib
    container:
        config["containers"]["deeptools"]
    log:
        join(_logdir("codon_sequence_usage"), "codon_sequence_usage.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        python3 -E {params.script} \
            --host-gtf {input.host_gtf} \
            --host-fasta {input.host_fa} \
            --virus-gtf {input.virus_gtf} \
            --virus-fasta {input.virus_fa} \
            --counts {input.counts} \
            --mock-cols {params.mock_cols} \
            --n-ref {params.n_ref} \
            --n-ref-large {params.n_ref_large} \
            --virus-prefix "{params.virus_prefix}" \
            --outdir {params.outdir}
        """


if RUN_CODON_TE:

    rule codon_te_integration:
        input:
            te_matrix=join(RESULTSDIR, "te", "te_matrix.tsv"),
            te_by_group=join(RESULTSDIR, "te", "te_by_group.tsv"),
            gc=join(CODON_SEQ_DIR, "gene_gc_content.tsv"),
            cai=join(CODON_SEQ_DIR, "gene_cai.tsv"),
        output:
            tables=expand(join(CODON_INT_DIR, "{name}.tsv"), name=CODON_INT_TABLES),
            plots=expand(join(CODON_INT_DIR, "{name}.png"), name=CODON_INT_PLOTS),
        params:
            script=join(SCRIPTS_DIR, "codon", "run_integration.py"),
            codon_dir=CODON_SEQ_DIR,
            outdir=CODON_INT_DIR,
            n_boot=config["codon"].get("n_boot", 2000),
        threads: _get_threads("codon_te_integration", profile_config)
        resources:
            runtime=lambda wildcards, attempt: _get_runtime_with_retries("codon_te_integration", profile_config, attempt),
        container:
            config["containers"]["deeptools"]
        log:
            join(_logdir("codon_te_integration"), "codon_te_integration.log")
        shell:
            r"""
            set -exo pipefail
            mkdir -p $(dirname {log})
            exec > >(tee -a {log}) 2>&1
            python3 -E {params.script} \
                --te-matrix {input.te_matrix} \
                --te-by-group {input.te_by_group} \
                --codon-dir {params.codon_dir} \
                --outdir {params.outdir} \
                --n-boot {params.n_boot}
            """
