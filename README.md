# RIBOLD

Snakemake pipeline for Ribo-seq (ribosome profiling) data, built for UVA
Rivanna and the Dremel Lab. Sibling pipeline to
[HAROLD](https://github.com/dremellab/HAROLD) (RNA-seq) and
[chroma2](https://github.com/dremellab/chroma2) (ATAC-seq).

## Status

Early development. First-pass goal: a quantified, annotated count matrix per
sample, built on:

- a custom on-the-fly mRNA-based assembly
- high-stringency alignment tuned for short reads (bowtie/bowtie2)

P-site identification tools are being evaluated as an optional add-on branch
for a later version, not required for v1.

## Platform

Runs on UVA Rivanna (SLURM) only, account `dremel_lab`, partition
`standard-rivanna`, using the shared `pipelines` mamba environment and
Apptainer containers from `/project/dremel_lab/workflows/singularity_images`.

## Usage

TBD — wrapper and config are not yet implemented.

## Layout

Follows the HAROLD/chroma2 convention:

```
ribold                  # wrapper script (entry point)
workflow/Snakefile
workflow/rules/         # one .smk per stage
workflow/scripts/
config/config.yaml
config/rivanna/         # cluster profile
docs/                   # Quarto docs
tests/
```

## Changelog

See [CHANGELOG.md](CHANGELOG.md).
