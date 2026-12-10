###################################################################################
###################################################################################
# Codon usage of host and virus CDSs (sequence based) and, with te.rna_counts set,
# codon usage vs translation efficiency. Runs only when codon.counts is set.
###################################################################################

CODON_SEQ_DIR = join(RESULTSDIR, "codon_analysis", "sequence_based")
CODON_INT_DIR = join(RESULTSDIR, "codon_analysis", "integration")
CODON_OCC_DIR = join(RESULTSDIR, "codon_analysis", "occupancy")
CODON_OCC_FILES = [
    "footprint_length_distribution",
    "gene_psite_frames",
    "gene_codon_psite_counts",
    "codon_occupancy",
    "run_summary",
]
CODON_OCC_AGG_FILES = [
    "occupancy_by_sample.tsv",
    "occupancy_vs_reference.tsv",
    "replicate_concordance.tsv",
    "a_site_replicate_scatter.png",
    "a_site_log2fc_heatmap.png",
]
CODON_OCC_TE_FILES = [
    "occupancy_vs_cai_weight.tsv",
    "gene_slowness_scores.tsv",
    "slowness_vs_te_cai.tsv",
    "a_site_occupancy_vs_cai_weight.png",
    "slowness_vs_log2_te.png",
]
CODON_DEMAND_DIR = join(RESULTSDIR, "codon_analysis", "demand")
CODON_DEMAND_FILES = [
    "rna_weighted_codon_demand.tsv",
    "ribo_weighted_codon_demand.tsv",
    "host_virus_codon_demand.tsv",
    "codon_supply_demand_ratios.tsv",
    "demand_occupancy_correlations.tsv",
    "viral_share_of_demand.png",
    "supply_vs_demand.png",
    "ratio_vs_pause_score.png",
    "weighted_sequence_metrics.tsv",
    "weighted_cai_gc3.png",
]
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


# codon occupancy from Ribo-seq P-sites (Module B): genome BAM, riboWaltz offsets and the Module A CDSs
rule codon_occupancy:
    input:
        bam=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam"),
        bai=join(RESULTSDIR, "{sample}", "star", "{sample}.Aligned.sortedByCoord.out.bam.bai"),
        offsets=join(RESULTSDIR, "ribowaltz", "{sample}", "{sample}.psite_offsets.tsv"),
        cds=join(CODON_SEQ_DIR, "cds_sequences.fasta"),
        host_gtf=HOST_GTF,
        virus_gtf=CODON_VIRUS_GTF,
    output:
        tables=expand(join(CODON_OCC_DIR, "{{sample}}", "{name}.tsv"), name=CODON_OCC_FILES),
    params:
        script=join(SCRIPTS_DIR, "codon", "codon_occupancy.py"),
        cds_dir=CODON_SEQ_DIR,
        outdir=join(CODON_OCC_DIR, "{sample}"),
        virus_prefix=config["codon"].get("virus_prefix", ""),
        len_min=config["ribowaltz"]["length_min"],
        len_max=config["ribowaltz"]["length_max"],
        min_gene_reads=config["codon"].get("occupancy_min_gene_reads", 100),
        excl_start=config["codon"].get("occupancy_excl_start", 10),
        excl_end=config["codon"].get("occupancy_excl_end", 5),
        min_frame0=config["codon"].get("occupancy_min_frame0", 0.6),
    threads: _get_threads("codon_occupancy", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("codon_occupancy", profile_config, attempt),
    # pysam, numpy
    container:
        config["containers"]["deeptools"]
    log:
        join(_logdir("codon_occupancy"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        python3 -E {params.script} \
            --bam {input.bam} \
            --offsets {input.offsets} \
            --cds-dir {params.cds_dir} \
            --gtf {input.host_gtf} {input.virus_gtf} \
            --virus-prefix "{params.virus_prefix}" \
            --len-min {params.len_min} \
            --len-max {params.len_max} \
            --min-gene-reads {params.min_gene_reads} \
            --excl-start {params.excl_start} \
            --excl-end {params.excl_end} \
            --min-frame0 {params.min_frame0} \
            --outdir {params.outdir}
        """


# joins the per-sample occupancy tables and compares groups within replicate (replicates are not pooled)
rule codon_occupancy_aggregate:
    input:
        tables=expand(join(CODON_OCC_DIR, "{sample}", "{name}.tsv"), sample=SAMPLES, name=["codon_occupancy", "run_summary"]),
    output:
        files=expand(join(CODON_OCC_DIR, "aggregate", "{name}"), name=CODON_OCC_AGG_FILES),
    params:
        script=join(SCRIPTS_DIR, "codon", "codon_occupancy_aggregate.py"),
        occ_dir=CODON_OCC_DIR,
        manifest=MANIFEST_FILE,
        reference=config["codon"].get("occupancy_reference_group", "mock"),
        outdir=join(CODON_OCC_DIR, "aggregate"),
    threads: _get_threads("codon_occupancy_aggregate", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("codon_occupancy_aggregate", profile_config, attempt),
    # numpy, scipy, matplotlib
    container:
        config["containers"]["deeptools"]
    log:
        join(_logdir("codon_occupancy_aggregate"), "codon_occupancy_aggregate.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        python3 -E {params.script} \
            --occupancy-dir {params.occ_dir} \
            --manifest {params.manifest} \
            --reference-group {params.reference} \
            --outdir {params.outdir}
        """


if RUN_CODON_TE:
    # A-site occupancy against CAI weights, and a per-gene slowness score against CAI and TE

    rule codon_occupancy_te:
        input:
            by_sample=join(CODON_OCC_DIR, "aggregate", "occupancy_by_sample.tsv"),
            weights=join(CODON_SEQ_DIR, "codon_reference_weights.tsv"),
            counts=join(CODON_SEQ_DIR, "gene_codon_counts.tsv"),
            te=join(CODON_INT_DIR, "gene_codon_TE_matrix.tsv"),
        output:
            files=expand(join(CODON_OCC_DIR, "te", "{name}"), name=CODON_OCC_TE_FILES),
        params:
            script=join(SCRIPTS_DIR, "codon", "codon_occupancy_te.py"),
            codon_dir=CODON_SEQ_DIR,
            reference=config["codon"].get("occupancy_reference_group", "mock"),
            outdir=join(CODON_OCC_DIR, "te"),
        threads: _get_threads("codon_occupancy_te", profile_config)
        resources:
            runtime=lambda wildcards, attempt: _get_runtime_with_retries("codon_occupancy_te", profile_config, attempt),
        # numpy, scipy, matplotlib
        container:
            config["containers"]["deeptools"]
        log:
            join(_logdir("codon_occupancy_te"), "codon_occupancy_te.log")
        shell:
            r"""
            set -exo pipefail
            mkdir -p $(dirname {log})
            exec > >(tee -a {log}) 2>&1
            python3 -E {params.script} \
                --by-sample {input.by_sample} \
                --codon-dir {params.codon_dir} \
                --te-matrix {input.te} \
                --reference-group {params.reference} \
                --outdir {params.outdir}
            """


if RUN_CODON_TE:
    # expression-weighted codon demand (RNA and Ribo-seq) and a supply proxy comparison

    rule codon_demand:
        input:
            te=join(CODON_INT_DIR, "gene_codon_TE_matrix.tsv"),
            counts=join(CODON_SEQ_DIR, "gene_codon_counts.tsv"),
            by_sample=join(CODON_OCC_DIR, "aggregate", "occupancy_by_sample.tsv"),
        output:
            files=expand(join(CODON_DEMAND_DIR, "{name}"), name=CODON_DEMAND_FILES),
        params:
            script=join(SCRIPTS_DIR, "codon", "codon_demand.py"),
            reference=config["codon"].get("occupancy_reference_group", "mock"),
            supply=lambda wildcards: (
                "--supply " + str(config["codon"]["supply"]) if str(config["codon"].get("supply", "") or "").strip() else ""
            ),
            outdir=CODON_DEMAND_DIR,
        threads: _get_threads("codon_demand", profile_config)
        resources:
            runtime=lambda wildcards, attempt: _get_runtime_with_retries("codon_demand", profile_config, attempt),
        # numpy, scipy, matplotlib
        container:
            config["containers"]["deeptools"]
        log:
            join(_logdir("codon_demand"), "codon_demand.log")
        shell:
            r"""
            set -exo pipefail
            mkdir -p $(dirname {log})
            exec > >(tee -a {log}) 2>&1
            python3 -E {params.script} \
                --te-matrix {input.te} \
                --counts {input.counts} \
                --by-sample {input.by_sample} \
                --reference-group {params.reference} \
                {params.supply} \
                --outdir {params.outdir}
            """
