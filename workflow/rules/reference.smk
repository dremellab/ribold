###################################################################################
# composite reference: host + additives + viruses (as in HAROLD's ref/ref.fa, ref/ref.gtf)
# additive/viral GTFs without CDS rows get exon rows copied as CDS (_build_ref_gtf.py)
###################################################################################

rule build_ref:
    input:
        fastas=[ancient(f) for f in [HOST_FA] + EXTRA_FAS],
        host_gtf=ancient(HOST_GTF),
        extra_gtfs=[ancient(g) for g in EXTRA_GTFS],
    output:
        fasta=temp(REF_FA),
        gtf=REF_GTF,
    params:
        script=join(SCRIPTS_DIR, "_build_ref_gtf.py"),
        extra_args=" ".join(f"--extra-gtf {g}" for g in EXTRA_GTFS),
    threads: _get_threads("build_ref", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("build_ref", profile_config, attempt),
    # _build_ref_gtf.py needs python >= 3.7; star_ucsc_cufflinks only has 3.6
    container:
        config["containers"]["bowtie2"]
    log:
        join(_logdir("build_ref"), "build_ref.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        # sequence names must be unique across host, additives and viruses
        dups=$(grep -h '^>' {input.fastas} | awk '{{print $1}}' | sort | uniq -d)
        if [[ -n "$dups" ]]; then
            echo "ERROR: sequence names found in more than one FASTA: $dups" >&2
            exit 1
        fi
        cat {input.fastas} > {output.fasta}
        python3 -E {params.script} --host-gtf {input.host_gtf} {params.extra_args} --out {output.gtf}
        """


###################################################################################
# STAR genome index + fixed GTF (ported from HAROLD create_index.smk)
# the GTF is supplied at mapping time via --sjdbGTFfile, as in HAROLD
###################################################################################

rule create_star_index:
    input:
        fasta=REF_FA,
        gtf=REF_GTF,
    output:
        sa=join(STAR_INDEX_DIR, "SA"),
        fixed_gtf=FIXED_GTF,
    params:
        star_index=STAR_INDEX_DIR,
        script=join(SCRIPTS_DIR, "_fix_gtf.py"),
    threads: _get_threads("create_star_index", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("create_star_index", profile_config, attempt),
    container:
        config["containers"]["star_ucsc_cufflinks"]
    log:
        join(_logdir("create_star_index"), "create_star_index.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        python -E {params.script} --ingtf {input.gtf} --outgtf {output.fixed_gtf}
        mkdir -p {params.star_index}
        STAR \
            --runThreadN {threads} \
            --runMode genomeGenerate \
            --genomeDir {params.star_index} \
            --genomeFastaFiles {input.fasta} \
            --outFileNamePrefix {params.star_index}/
        """


###################################################################################
# contaminant FASTA (rRNA + 45S rDNA unit, tRNA, snoRNA, snRNA) and bowtie2 index
###################################################################################

rule build_contaminant_fasta:
    input:
        fasta=ancient(HOST_FA),
        host_gtf=ancient(HOST_GTF),
        gtfs=[ancient(g) for g in config["contaminants"]["gtfs"]],
        rdna_fasta=ancient(config["contaminants"]["rdna_fasta"]),
    output:
        fasta=CONTAM_FA,
    params:
        script=join(SCRIPTS_DIR, "_build_contaminant_fasta.py"),
        gtf_args=" ".join(f"--gtf {g}" for g in config["contaminants"]["gtfs"]),
        biotypes=",".join(config["contaminants"]["host_gtf_biotypes"]),
        rdna_contig=config["contaminants"]["rdna_contig"],
    threads: _get_threads("build_contaminant_fasta", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("build_contaminant_fasta", profile_config, attempt),
    container:
        config["containers"]["bowtie2"]
    log:
        join(_logdir("build_contaminant_fasta"), "build_contaminant_fasta.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        python3 -I {params.script} \
            --host-fasta {input.fasta} \
            {params.gtf_args} \
            --host-gtf {input.host_gtf} \
            --biotypes {params.biotypes} \
            --rdna-fasta {input.rdna_fasta} \
            --rdna-contig {params.rdna_contig} \
            --out {output.fasta}
        """


rule build_contaminant_index:
    input:
        fasta=CONTAM_FA,
    output:
        CONTAM_IDX_FILES,
    params:
        prefix=CONTAM_IDX,
    threads: _get_threads("build_contaminant_index", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("build_contaminant_index", profile_config, attempt),
    container:
        config["containers"]["bowtie2"]
    log:
        join(_logdir("build_contaminant_index"), "build_contaminant_index.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        bowtie2-build --threads {threads} {input.fasta} {params.prefix}
        """
