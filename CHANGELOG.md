# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [v0.1.0] - 2026-10-18

First working version of the RIBOLD Ribo-seq pipeline.

### Added

- `ribold` Python wrapper (init, dryrun, run, runlocal, unlock, reconfig,
  reset, recluster, touch, printbinds) with run-state markers and a
  Rivanna SLURM profile.
- Sample sheets with single-end, paired-end or mixed samples; the layout is
  detected per sample and the sheet is validated at init.
- Two-pass fastp trimming: adapter, quality and 5' trimming (plus PE merging)
  first, then 3' trimming and the length window. PE samples are merged
  (`pe_mode: merge`) or reduced to R1 (`pe_mode: r1`); samples with too few
  reads after trimming fail with a clear message.
- Contaminant removal with bowtie2 against rRNA, the 45S rDNA unit (chrR),
  mitochondrial and nuclear tRNA, snoRNA and snRNA, built once per workdir.
- STAR alignment (EndToEnd, unique by default) to the genome, with sorted
  genome BAM, transcriptome BAM and gene counts.
- CDS count matrix from featureCounts with sample-named columns.
- riboWaltz P-site QC per sample: offsets, CDS frame summary and length,
  frame, metaprofile and region plots, with a placeholder path for
  low-count samples.
- MultiQC report over FastQC, fastp, bowtie2, STAR and featureCounts.
- Every tool setting configurable in `config.yaml`.
- Usage, inputs, outputs, prerequisites and help docs; pytest tests and
  SE/PE/mixed dry-run script.

### Changed

- **Breaking:** the default host is `hg38` (GRCh38 plus the chrR rDNA contig)
  instead of `hg38_basic`, whose FASTA lacks chrR.

### Removed

- The scaffold's on-the-fly mRNA assembly and bowtie2 genome alignment; both
  are future work.
