# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Optional S3 deposit, ported from HAROLD: with `push_to_s3: true` and
  `s3_sample_set_name` set, the new `s3_transfer_if_enabled` rule copies the
  configs, QC (alignment summary, MultiQC), counts, TE, codon analysis and
  riboWaltz outputs to `s3://<bucket>/_HTS/RIBOLD/<sample set>/` after every
  other target has finished. BAMs are not transferred. Off by default.

## [v1.0.0] - 2026-12-10

First tagged release. The v0.1.0 and v0.2.0 entries below were internal
development versions that were never tagged. For HSV-1 work use the
quantification GTF `KT899744delRR.BK012101.quant` from
[hsv1-annotation](https://github.com/dremellab/hsv1-annotation) v0.2.0.

### Added

- `codon_demand` also writes `weighted_sequence_metrics.tsv` and
  `weighted_cai_gc3.png`: mean CAI, GC3 and GC of host and viral genes per
  time point, unweighted and weighted by RNA and Ribo-seq CPM (all viral ORFs).
- GitHub Actions workflows that render the Quarto docs and publish them to
  GitHub Pages, as in HAROLD: `docs-dev.yml` (pushes to `dev`, under `/dev/`)
  and `docs-release.yml` (`v*` tags, under `/<version>/`).
- Alignment summary, as in HAROLD: new `bam_idxstats` and
  `alignment_summary` rules write `results/alignmentqc/alignment_summary.tsv`
  with the reads left after each step per sample (fastp, bowtie2, STAR
  outcome, reads on host / rDNA contig / each additive and virus, CDS counts
  per genome, riboWaltz read length, P-site offset and frame). Its key
  columns are shown as a table in the MultiQC report.
- Translation efficiency (TE) from HAROLD RNA-seq CDS counts (#8): with the
  new `te.rna_counts` and `te.rna_samples` options pointing at HAROLD's
  `results/counts/cds_counts_matrix.tsv` and `samples.tsv`, the new
  `translation_efficiency` rule pairs samples by `groupName` and writes
  `results/te/te_by_group.tsv` (mean counts, CPM, TE and log2 TE per gene
  and group, optionally relative to `te.reference_group`),
  `results/te/te_matrix.tsv` and `results/te/te_pairing.log`. The CPM
  library size is all CDS-assigned reads or host genes only
  (`te.library_size`); TE is NA below `te.min_count`. Off by default.
- Codon occupancy (#12): the new per-sample `codon_occupancy` rule turns unique
  genome alignments into P-sites with the riboWaltz offsets, places them in the
  Module A CDSs and writes in-frame codon counts, per-gene reading-frame counts,
  and pooled P-, A- and E-site codon occupancy with a pause score to
  `results/codon_analysis/occupancy/<sample>/`. New optional keys
  `codon.occupancy_min_gene_reads`, `occupancy_excl_start`, `occupancy_excl_end` and
  `occupancy_min_frame0`. `footprint_length_distribution.tsv` reports the in-frame share
  per footprint length, and `run_summary.tsv` flags samples with weak periodicity.
- Expression-weighted codon demand (#5): with `te.rna_counts` set, the new
  `codon_demand` rule writes `results/codon_analysis/demand/`: codon demand
  per group weighted by RNA-seq and by Ribo-seq CPM (host, virus, combined),
  the viral share of demand, demand against a supply proxy (the host demand of
  the reference group, or `codon.supply`), and the link of the ratios to A-site
  occupancy and pause scores. No tRNA measurements are used. New optional key
  `codon.supply`.
- A-site occupancy vs CAI and TE (#12): with `te.rna_counts` set, the new
  `codon_occupancy_te` rule writes `occupancy/te/`: codon-level correlation of
  A-site occupancy with CAI weights, a per-gene slowness score (mean A-site pause
  score of its codons, host scale) and its correlation with CAI and log2 TE,
  also after removing CAI.
- Codon occupancy across samples (#12): the new `codon_occupancy_aggregate`
  rule joins the per-sample tables into `occupancy/aggregate/` and compares
  each group with `codon.occupancy_reference_group` (default `mock`) within
  replicate, without pooling replicates: log2 ratios per replicate, the
  mean and whether replicates agree in direction, replicate concordance, and
  two A-site plots.
- Codon usage analysis (#10, #11, #13): with the new `codon.counts` option
  pointing at HAROLD's `results/counts/cds_counts_matrix.tsv`, the new
  `codon_sequence_usage` rule extracts the host and viral CDSs and writes
  codon counts (all 64 codons), frequencies, RSCU, amino acid composition,
  GC, GC3, CAI with a reference-set sensitivity check, the host vs virus
  comparisons (codon usage, CAI/GC/GC3/length tests, and how much of the
  difference follows amino acid composition vs synonymous choice) and six
  figures to `results/codon_analysis/sequence_based/`. With `te.rna_counts`
  also set, the `codon_te_integration` rule relates CAI, GC3, GC and CDS
  length to TE (correlations, regressions, high/low-TE strata, time
  course) in `results/codon_analysis/integration/`. Needs exactly one entry
  in `viruses` and `containers.deeptools`. Off by default.

### Changed

- Contaminant removal uses bowtie2 `-L 10 -N 1` (was `-L 15 -N 0`), set by
  the new `contaminants.seed_length` and `contaminants.seed_mismatches`
  options. With `-L 15 -N 0`, reads with a non-templated 5' base plus one
  mismatch found no exact seed and escaped removal (e.g. rRNA reads later
  placed on `chrR` by STAR). `-N 1` is several times slower than `-N 0`;
  set `seed_mismatches: 0` to trade a little sensitivity for speed.
  Existing workdirs re-run contaminant removal and everything downstream on
  the next run.

### Fixed

- `build_ref` runs in the bowtie2 image (Python 3.11); the previous image
  had Python 3.6, which cannot run `_build_ref_gtf.py`.
- The Rivanna profile no longer lists `params` in `rerun-triggers`, so
  resubmitting a workdir no longer re-runs every STAR alignment (its temp
  path is new on each submission).
- `ribowaltz_qc` memory raised from 32 to 96 GB; a 131 M read sample ran out
  of memory at 32 GB.
- `ribold` can be run from any directory: dryrun, unlock and the SLURM head
  job pass the cluster profile as an absolute path (`WORKDIR/config/<profile>`)
  instead of `config/<profile>`, which only worked from inside WORKDIR.
- `ribold` accepts HAROLD-style `-w=PATH` (and `-m=MODE` etc.), as its usage
  text already stated; argparse had read `-w=PATH` as the value `=PATH`.
- `ribold -m dryrun` and `-m runlocal` now exit non-zero when Snakemake fails;
  the output was piped through `tee` without `pipefail`, so the exit code was
  always `tee`'s.

## [v0.2.0] - 2026-10-26

### Added

- Host + virus references, as in HAROLD: `ribold -m init` takes
  `-a/--additives` (ERCC, BAC16Insert, 4SU1) and `-v/--viruses` (e.g.
  `NC_009333.1`), written to `additives`/`viruses` in `config.yaml`. Both
  default to empty (host only).
- New `build_ref` rule combines host, additive and viral FASTAs/GTFs into
  `ref/ref.fa` (temporary) and `ref/ref.gtf`; the STAR index and fixed GTF
  are built from these. Additive/viral GTFs without CDS rows get each exon
  copied as a CDS row so they are counted by featureCounts and treated as
  coding by riboWaltz. The rule fails if a sequence name or `gene_id`
  appears in more than one genome.
- Run metadata records the additives and viruses.

### Changed

- The STAR index now depends on `ref/ref.gtf`, so existing v0.1.0 workdirs
  rebuild the index, alignments and downstream outputs on the next run.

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
