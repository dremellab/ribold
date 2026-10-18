# RIBOLD MVP (v0.1.0) design

Date: 2026-10-17
Status: draft for review

## Goal

A working Ribo-seq pipeline on Rivanna within a day. It should produce the
outputs biologists expect first:

- a CDS-level count matrix
- read-length, contaminant and alignment QC
- P-site offsets, frame (3-nt periodicity), metagene and region
  distribution plots from riboWaltz
- one MultiQC report

The design follows the core of nf-core/riboseq 2.0.0 (trim, rRNA removal,
STAR genome + transcriptome, riboWaltz, counts, MultiQC). It is built in the
HAROLD/chroma2 Snakemake style, and the existing `ribold` wrapper is reused.

## Scope

In scope:

- Host `hg38` only (GENCODE v38 GTF, the same file as `hg38_basic.gtf`, plus
  the chrR 45S rDNA contig in the FASTA), validated end to end. Code is kept
  host-generic.
  `mm39_basic` comes later, once its contaminant GTFs are confirmed.
- Ribo-seq libraries only.
- Single-end and paired-end input, mixed within one run.
- No UMIs.

Out of scope for v0.1.0, planned later:

- translational efficiency with paired RNA-seq (deltaTE / DESeq2
  interaction, v0.2). This includes an RNA-seq-only read-length equalization
  option, on by default: hard-trim RNA-seq reads to the Ribo-seq length so
  both assays have the same mappability, as nf-core's
  `--equalise_read_lengths` does.
- UMI extraction and deduplication
- bigWig coverage tracks
- Ribo-TISH quality cross-check
- ORF calling (Ribo-TISH / RiboCode / ribotricer)
- the custom on-the-fly mRNA assembly; `mrna_assembly.smk` and the bowtie2
  genome alignment are removed from v0.1.0 and listed as future work in the
  README
- S3 transfer

## Success criteria

1. `ribold -m dryrun` is clean for an SE-only, a PE-only and a mixed
   `samples.tsv`.
2. A real run on Rivanna completes for one small hg38 SE Ribo-seq sample and
   one small PE Ribo-seq sample, both subsampled public data.
3. riboWaltz shows a dominant P-site frame (above 50% of CDS P-sites in one
   frame) and a read-length peak around 28–30 nt on the test data.
4. `results/counts/ribold_cds_counts.tsv` and `results/multiqc/` exist and
   are non-empty.

## Inputs

### samples.tsv

The file is tab-delimited with this header:

```
sampleName	groupName	path_to_R1	path_to_R2
```

- `path_to_R2` is optional per row. An empty value means the sample is
  single-end. A missing column means every sample is single-end.
- Layout is decided per sample in `init.smk`, which builds `SAMPLESDF` with a
  derived `layout` column (`SE`/`PE`) and checks that every listed file
  exists.
- `sampleName` must be unique and must match `^[A-Za-z0-9_.-]+$`.
- The wrapper's `write_samples_template` and `docs/inputs.qmd` are updated to
  this header.

### config.yaml additions and changes

```yaml
trim:
  adapter_sequence: "AGATCGGAAGAGCACACGTCT" # R1 3' adapter; set per kit
  adapter_sequence_r2: "auto" # PE only; "auto" -> --detect_adapter_for_pe
  trim_front: 0 # bases removed from 5' end (e.g. 4 for 4N kits)
  trim_tail: 0 # bases removed from 3' end after adapter removal
  min_len: 20 # length window kept after trimming (merged insert for PE)
  max_len: 40
  qualified_quality_phred: 15
  pe_mode: "merge" # PE handling: "merge" (default) or "r1"

contaminants:
  rdna_fasta: "REFS_DIR/hg38.fa" # FASTA holding the rDNA contig
  rdna_contig: "chrR" # 45S rDNA unit (44.8 kb)
  gtfs: # regions extracted from the host FASTA
    - "REFS_DIR/hg38_basic.rRNA_only.gtf"
    - "REFS_DIR/hg38_basic.chrM_tRNA.gtf"
    - "REFS_DIR/hg38.tRNAs.hg38chroms.gtf"
  host_gtf_biotypes: ["snoRNA", "snRNA"] # also pulled from the host GTF

star:
  multimap_nmax: 1 # high-stringency default (nf-core uses 20)
  mismatch_nmax: 2
  extra_args: ""

counting:
  feature_type: "CDS"
  attribute_type: "gene_id"
  strandedness: 1 # featureCounts -s; most ligation Ribo-seq kits are sense
  extra_args: ""

ribowaltz:
  length_min: 25
  length_max: 35
```

`host_fasta` and `host_gtf` resolve to `REFS_DIR/<host>.fa` and
`REFS_DIR/<host>.gtf`, the same convention as HAROLD.

## Paired-end strategy

A Ribo-seq insert (about 28–35 nt) is shorter than any read, so R1 and R2
fully overlap. Downstream steps only need the footprint sequence, so PE data
is reduced to single-end reads at trimming. Every rule after
`trim_adapters` therefore sees one FASTQ per sample.

- `pe_mode: merge` (default): run fastp in PE mode with `--merge`, keeping
  only the merged reads (`--merged_out`). Adapters are found by overlap
  analysis, and the merged read is the exact insert with consensus base
  qualities. Pairs that do not merge are discarded, and their count is
  reported from the fastp JSON.
- `pe_mode: r1`: ignore R2 and process R1 as single-end. This is the
  fallback for runs where merging behaves badly, e.g. kits with
  non-template additions on R2.
- Orientation: fastp writes merged reads in R1 orientation, so
  `counting.strandedness` means the same thing for SE and PE. Implementation
  must verify this on the PE test sample: CDS assignment with `-s 1` should
  be well above `-s 2`.
- Length window: `min_len`/`max_len` apply to the final reads (the merged
  insert for PE). fastp's length filter runs on the reads before merging,
  and its `--trim_tail` runs before adapter removal. Trimming therefore
  always takes two fastp passes, in the same rule and container:

  - pass 1 removes adapters, applies `trim_front` and quality trimming, and
    merges PE reads
  - pass 2 applies `trim_tail` (SE and `r1` mode) and the length window

  In PE merge mode, `trim_tail` is applied in pass 1 as `--trim_front2`,
  because the insert's 3′ end is at the 5′ end of R2.

## Rules and data flow

```
samples.tsv
  │
  ├─ fastqc_raw ............ FastQC on R1 (and R2 if PE)
  │
  └─ trim_adapters ......... fastp; SE: adapter + trim_front/tail + length window
       │                     PE merge: --merge → merged reads → length window
       │                     PE r1: as SE on R1
       ▼  results/{s}/trim/{s}.trimmed.fastq.gz (temp)
     remove_contaminants ... bowtie2 --very-sensitive -L 15 vs contaminant index,
       │                     keep --un-gz; log parsed by MultiQC
       ▼  results/{s}/contaminants/{s}.clean.fastq.gz
     star_align ............ STAR --alignEndsType EndToEnd
       │                     --outFilterMultimapNmax {multimap_nmax}
       │                     --outFilterMismatchNmax {mismatch_nmax}
       │                     --sjdbGTFfile ref.fixed.gtf
       │                     --quantMode TranscriptomeSAM GeneCounts
       │                     --outSAMtype BAM SortedByCoordinate; samtools index
       ├─► count_matrix .... featureCounts -t CDS -g gene_id -s {strandedness}
       │                     over all genome BAMs → one matrix + summary
       └─► ribowaltz_qc .... per sample: transcriptome BAM + GTF →
                             offsets, length/frame/metaprofile/region plots
  all ─► multiqc ........... fastqc, fastp, bowtie2, STAR, featureCounts
```

Reference preparation runs once per workdir, under `WORKDIR/ref/`:

- `create_star_index`, ported from HAROLD `create_index.smk`. It indexes the
  host FASTA without a GTF and writes `ref.fixed.gtf` using HAROLD's
  `_fix_gtf.py`, copied into `workflow/scripts/`. Splice junctions come in at
  mapping time through `--sjdbGTFfile`, as in HAROLD.
- `build_contaminant_index`:

  1. Run `workflow/scripts/_build_contaminant_fasta.py`.
  2. That script writes a BED of exon (or transcript, when no exons exist)
     regions from `contaminants.gtfs`, plus host-GTF genes whose `gene_type`
     is in `host_gtf_biotypes`.
  3. The regions are extracted from the host FASTA with
     `samtools faidx --region-file` (strand-aware via `-i` per strand).
  4. The `rdna_contig` is appended from `rdna_fasta`.
  5. Duplicate entries are dropped, then `bowtie2-build` runs.

  Implementation must check that the chromosome names in each GTF match the
  host FASTA, and fail with a clear message listing any that do not.

  bowtie2 is used here instead of SortMeRNA, nf-core's default. nf-core also
  offers bowtie2 as an option (`--ribo_removal_tool bowtie2`). SortMeRNA's
  databases cover rRNA only, while in Ribo-seq tRNA and snoRNA fragments are
  a large share of the remaining contamination. The bowtie2 index is also
  faster to run, and it is built from the lab's existing GTFs, so there are
  no extra database files to version. SortMeRNA can come later as a
  `contaminants.tool` switch if anyone needs it.

Files:

- `workflow/rules/preprocess.smk`: `fastqc_raw`, `trim_adapters`,
  `remove_contaminants`
- `workflow/rules/reference.smk`: `create_star_index`,
  `build_contaminant_index`
- `workflow/rules/align.smk`: `star_align`
- `workflow/rules/count_matrix.smk`: `count_matrix`
- `workflow/rules/qc.smk`: `ribowaltz_qc`, `multiqc`
- `workflow/scripts/_build_contaminant_fasta.py`,
  `workflow/scripts/_ribowaltz_qc.R`, `workflow/scripts/_fix_gtf.py`
- delete `workflow/rules/mrna_assembly.smk`
- `config/rivanna/config.yaml`: `set-threads`/`set-resources` for the new
  rules, removing the mrna_assembly and bowtie2_align entries. STAR gets
  16 threads and 64 GB, the same as HAROLD.

### riboWaltz script (`_ribowaltz_qc.R`)

Inputs are one transcriptome BAM, `ref.fixed.gtf` and the length range. The
script runs these steps:

1. `create_annotation(gtf)`
2. `bamtolist()`
3. `length_filter()` to the configured window
4. `psite()` for offsets, then `psite_info()`

Outputs go to `results/ribowaltz/{s}/`:

- `{s}.psite_offsets.tsv`
- `{s}.length_distribution.{pdf,png}`
- `{s}.frame_psite_region.{pdf,png}`
- `{s}.metaprofile_start_stop.{pdf,png}`
- `{s}.region_psite.{pdf,png}`
- `{s}.frame_summary.tsv`, the percentage of P-sites per frame in the CDS,
  which feeds success criterion 3

The script exits 0 with an empty-plot notice when fewer than 1,000
CDS-assigned reads remain, so a weak sample does not kill the run.

## Containers

Reused:

- fastqc: `docker://seqinfomics/fastqc:0.12.1`
- fastp: `docker://staphb/fastp:0.24.1`
- bowtie2: `docker://biocontainers/bowtie2:v2.5.1_cv1`
- multiqc: `docker://multiqc/multiqc:v1.25`
- featurecounts: `docker://seqinfomics/featurecounts:2.0.6`
- star: `docker://nciccbr/ccbr_star_2.7.6a:latest` (HAROLD)
- star_ucsc_cufflinks: `docker://nciccbr/charlie_star_ucsc_cufflinks:v0.4.1`
  (HAROLD; samtools, gtfToGenePred, python for reference prep)

New, pending approval:

- ribowaltz: `docker://quay.io/biocontainers/ribowaltz:2.0--r44hdfd78af_1`.
  Confirm it pulls to the SIF cache before implementation; fall back to
  nf-core's `2.0--r43hdfd78af_0`.

The `mrna_assembly` container entry is removed.

## Outputs

```
WORKDIR/
  ref/                         STAR index, ref.fixed.gtf, contaminant FASTA + bt2 index
  results/{s}/fastqc/
  results/{s}/trim/            fastp html/json (trimmed FASTQ is temp)
  results/{s}/contaminants/    clean FASTQ, bowtie2 log
  results/{s}/star/            genome BAM + bai, transcriptome BAM, Log.final.out, ReadsPerGene
  results/counts/ribold_cds_counts.tsv (+ .summary)
  results/ribowaltz/{s}/
  results/multiqc/multiqc_report.html
```

`PIPELINE_TARGETS` contains the count matrix, every sample's
`frame_summary.tsv` and the MultiQC report.

## Error handling

- `init.smk` fails fast in these cases:
  - a FASTQ is missing
  - a sampleName is duplicated or invalid
  - `pe_mode` is unknown
  - the adapter is left as "auto" for an SE sample. fastp's SE
    auto-detection is unreliable on short inserts, so the kit adapter must be
    set.
- Every shell block uses `set -exo pipefail` and logs to `_logdir(rule)`.
- `trim_adapters` fails if fewer than 10,000 reads survive, the same
  threshold as nf-core, with a message naming the sample and the fastp JSON.
- STAR's `--outTmpDir` lives under TEMPDIR with a `uuid4()` suffix and is not
  pre-created.
- Profile defaults stay `restart-times: 3`, `keep-going`,
  `latency-wait: 300`.

## Testing

- `tests/test_build_contaminant_fasta.py` (pytest) uses a tiny FASTA and a
  GTF fixture. It checks strand-aware extraction, biotype selection,
  appending the rDNA contig, dropping duplicates and the error on mismatched
  chromosome names.
- `tests/test_samples.py` (pytest) checks layout detection for SE, PE and
  mixed sheets, and rejects bad rows.
- Pipeline check: dryrun on the three sheets, then real runs on the two
  subsampled public samples. The run then checks success criteria 3–4 by
  inspecting `frame_summary.tsv`, the featureCounts summary and MultiQC.

## Documentation and release

- `README.md` covers status, usage and the future-work list.
- `docs/inputs.qmd` covers `samples.tsv`, SE/PE and adapter guidance.
- `docs/outputs.qmd` lists the output tree above.
- `CHANGELOG.md` gets a v0.1.0 "Added" entry, and `VERSION` becomes
  `v0.1.0`.
