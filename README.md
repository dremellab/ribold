# RIBOLD

Snakemake pipeline for Ribo-seq (ribosome profiling) data, built for UVA
Rivanna and the Dremel Lab. Sibling pipeline to
[HAROLD](https://github.com/dremellab/HAROLD) (RNA-seq) and
[chroma2](https://github.com/dremellab/chroma2) (ATAC-seq).

## Status

v0.1.0, in validation. From raw Ribo-seq FASTQs (single-end, paired-end, or
both in one run) RIBOLD produces a CDS-level count matrix, riboWaltz P-site
QC and a MultiQC report. The design follows the core of nf-core/riboseq.

## Workflow

![RIBOLD Ribo-seq analysis pipeline](docs/assets/images/RIBOLD%20Ribo-seq%20Analysis%20Pipeline.png)

In short:

```text
FASTQ ─► FastQC
      └► fastp (2 passes; PE pairs merged or R1 only) ─► bowtie2 vs rRNA/tRNA/snoRNA/snRNA/rDNA
          ─► STAR (EndToEnd, unique) ─┬► featureCounts (CDS) ─► count matrix
                                      └► riboWaltz (transcriptome BAM) ─► P-site offsets, frame, plots
all ─► MultiQC
```

Every tool setting (adapters, length window, PE handling, STAR stringency,
strandedness, riboWaltz windows) is set in `config.yaml`.

## Usage

```bash
source /project/dremel_lab/scripts/.sh_common
mamba activate pipelines

ribold -w /scratch/$USER/my_riboseq -m init -g hg38 -s /path/to/samples.tsv
# host + virus (and spike-ins), as in HAROLD: add -v NC_009333.1 [-a ERCC]
# set trim.adapter_sequence (and trim_front/trim_tail for 4N kits) in config.yaml
ribold -w /scratch/$USER/my_riboseq -m dryrun
ribold -w /scratch/$USER/my_riboseq -m run
```

Documentation: [usage](docs/usage.qmd), [inputs](docs/inputs.qmd),
[outputs](docs/outputs.qmd), [prerequisites](docs/prereq.qmd),
[help](docs/help.qmd).

## Platform

Runs on UVA Rivanna (SLURM) only, account `dremel_lab`, partition
`standard-rivanna`, using the shared `pipelines` mamba environment and
Apptainer containers from `/project/dremel_lab/workflows/singularity_images`.

## Future work

- Translational efficiency with paired RNA-seq (deltaTE / DESeq2 interaction),
  including RNA-seq read-length equalization
- ORF detection with Ribo-seQC + ORFquant ([#2](https://github.com/dremellab/ribold/issues/2))
- All containers as `seqinfomics` images ([#1](https://github.com/dremellab/ribold/issues/1))
- UMI extraction and deduplication
- bigWig coverage tracks
- Custom on-the-fly mRNA assembly
- `mm39` host, once its contaminant GTFs are confirmed
- S3 transfer

## Layout

Follows the HAROLD/chroma2 convention:

```
ribold                  # wrapper script (entry point)
workflow/Snakefile
workflow/rules/         # one .smk per stage
workflow/scripts/       # helper scripts (_*.py, _*.R)
config/config.yaml      # config template
config/rivanna/         # cluster profile
docs/                   # Quarto docs
tests/                  # pytest + dryrun.sh
```

Run the tests with:

```bash
module load apptainer
python -m pytest tests -q     # container tests skip without apptainer
bash tests/dryrun.sh all      # SE, PE and mixed dry runs
```

## Changelog

See [CHANGELOG.md](CHANGELOG.md).
