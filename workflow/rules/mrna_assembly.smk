###################################################################################
# custom on-the-fly mRNA-based transcript assembly / reference prep
# TODO: exact algorithm/inputs not yet decided -- stub shell for now
###################################################################################

rule mrna_assembly_reference:
    input:
        trimmed=expand(join(RESULTSDIR, "{sample}", "trim", "{sample}.trimmed.fastq.gz"), sample=SAMPLES),
    output:
        reference=join(REF_DIR, "ribold_mrna_reference.fa"),
    params:
        host=HOST,
        extra_args=config["mrna_assembly"]["extra_args"],
    threads: _get_threads("mrna_assembly_reference", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries(
            "mrna_assembly_reference", profile_config, attempt
        ),
    container:
        config["containers"]["mrna_assembly"]
    log:
        join(_logdir("mrna_assembly_reference"), "mrna_assembly_reference.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {output.reference})"
        # TODO: implement -- assemble/prep an mRNA-based transcript reference
        # on the fly from trimmed reads (+ host annotation) for Ribo-seq alignment.
        echo "TODO: implement mrna_assembly_reference"
        touch {output.reference}
        """
