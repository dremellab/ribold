from _trim_cmds import fastp_commands, min_reads_guard, pass1_path, trim_mode


def _trim_mode(wildcards):
    return trim_mode(SAMPLE2LAYOUT[wildcards.sample], PE_MODE)


def _trim_cmds(wildcards, input, output, threads):
    return fastp_commands(
        _trim_mode(wildcards),
        input.r1,
        input.r2 if SAMPLE2LAYOUT[wildcards.sample] == "PE" else "",
        output.trimmed,
        output.json,
        output.html,
        config["trim"],
        threads,
    )


###################################################################################
# raw-read QC
###################################################################################

rule fastqc_raw:
    input:
        fastqs=get_raw_fastqs,
    output:
        done=join(RESULTSDIR, "{sample}", "fastqc", "done.txt"),
    params:
        outdir=join(RESULTSDIR, "{sample}", "fastqc"),
    threads: _get_threads("fastqc_raw", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("fastqc_raw", profile_config, attempt),
    container:
        config["containers"]["fastqc"]
    log:
        join(_logdir("fastqc_raw"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        mkdir -p {params.outdir}
        fastqc -t {threads} -o {params.outdir} {input.fastqs}
        touch {output.done}
        """


###################################################################################
# adapter trimming: two fastp passes (see workflow/scripts/_trim_cmds.py)
# SE and pe_r1 -> R1 only; pe_merge -> merged pairs only
###################################################################################

rule trim_adapters:
    input:
        unpack(lambda wildcards: dict(zip(["r1", "r2"], get_raw_fastqs(wildcards)))),
    output:
        trimmed=temp(join(RESULTSDIR, "{sample}", "trim", "{sample}.trimmed.fastq.gz")),
        json=join(RESULTSDIR, "{sample}", "trim", "{sample}.fastp.json"),
        html=join(RESULTSDIR, "{sample}", "trim", "{sample}.fastp.html"),
    params:
        mode=_trim_mode,
        cmds=lambda wildcards, input, output, threads: _trim_cmds(wildcards, input, output, threads),
        guard=lambda wildcards, output: min_reads_guard(
            output.trimmed, wildcards.sample, output.json, int(config["trim"]["min_reads"])
        ),
        pass1=lambda wildcards, output: pass1_path(output.trimmed),
    threads: _get_threads("trim_adapters", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("trim_adapters", profile_config, attempt),
    container:
        config["containers"]["fastp"]
    log:
        join(_logdir("trim_adapters"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        mkdir -p $(dirname {output.trimmed})
        echo "trim mode: {params.mode}"
        {params.cmds[0]}
        {params.cmds[1]}
        rm -f {params.pass1}
        {params.guard}
        """


###################################################################################
# contaminant removal: keep reads that do not align to rRNA/tRNA/snoRNA/snRNA
###################################################################################

rule remove_contaminants:
    input:
        trimmed=join(RESULTSDIR, "{sample}", "trim", "{sample}.trimmed.fastq.gz"),
        idx=CONTAM_IDX_FILES,
    output:
        clean=join(RESULTSDIR, "{sample}", "contaminants", "{sample}.clean.fastq.gz"),
        log=join(RESULTSDIR, "{sample}", "contaminants", "{sample}.bowtie2.log"),
    params:
        idx=CONTAM_IDX,
        seed_length=config["contaminants"].get("seed_length", 10),
        seed_mismatches=config["contaminants"].get("seed_mismatches", 1),
    threads: _get_threads("remove_contaminants", profile_config)
    resources:
        runtime=lambda wildcards, attempt: _get_runtime_with_retries("remove_contaminants", profile_config, attempt),
    container:
        config["containers"]["bowtie2"]
    log:
        join(_logdir("remove_contaminants"), "{sample}.log")
    shell:
        r"""
        set -exo pipefail
        mkdir -p $(dirname {log})
        exec > >(tee -a {log}) 2>&1
        mkdir -p $(dirname {output.clean})
        # bowtie2's alignment summary goes to stderr; MultiQC parses {output.log}
        bowtie2 \
            -p {threads} \
            --very-sensitive -L {params.seed_length} -N {params.seed_mismatches} \
            -x {params.idx} \
            -U {input.trimmed} \
            --un-gz {output.clean} \
            --no-unal \
            -S /dev/null \
            2> {output.log}
        cat {output.log}
        """
