# Sequence-based codon usage for host and HSV-1 CDSs

**Issue:** https://github.com/dremellab/ribold/issues/11

Parent: https://github.com/dremellab/ribold/issues/10 (codon usage, tRNA and
TE analysis; plan in `2026-11-27-codon-trna-te-analysis.md`).

## 1. Scope and inputs

- **In scope:** codon usage for the host (hg38) and HSV-1 (KT899744delRR)
  genes. Metrics: codon counts, relative frequencies, RSCU, CAI and GC3.
  Nothing that needs Ribo-seq reads.
- **Host input:** `hg38.fa` and `hg38.gtf` from `reference_data/fasta_gtf`,
  the same GTF HAROLD and RIBOLD use, so CDS IDs match. Per gene, the
  longest CDS across its transcripts.
- **Viral input:** the **master** HSV-1 annotation
  (`KT899744delRR.master.gtf` from dremellab/hsv1-annotation), not the
  quantification GTF. The quantification GTF omits embedded ORFs such as
  UL26.5, and this analysis needs complete CDSs. Per ORF, the longest CDS.
- **CAI reference set:** the top 500 host genes by mean mock CPM across the
  mock replicates of GSE59717 (HAROLD counts), each with its longest CDS.
  Weights are computed once from this set and applied to host and viral
  genes alike.
- **Excluded from codon counts:** stop codons. Met and Trp are excluded from
  RSCU and CAI (single-codon amino acids). Non-coding biotypes are excluded.

## 2. Components and outputs

Python 3.11 standard library. Biopython only if the `pipelines` env already
provides it; otherwise plain Python.

1. `cds_extract.py`: reads a GTF and FASTA, selects the longest CDS per gene,
   writes CDS sequences. Checks reading frame, internal stops and length
   divisible by 3; writes `cds_validation.tsv` for any CDS that fails.
2. `codon_metrics.py`: codon counts, relative frequencies, RSCU, GC and GC3
   per CDS.
3. `cai.py`: builds CAI weights from the reference set, scores every host and
   viral CDS.
4. `compare_host_virus.py`: aggregate comparisons and summary tables.

Outputs, in `codon_analysis/sequence_based/` of the workdir:

- `cds_sequences.fasta`, `cds_validation.tsv`
- `gene_codon_counts.tsv`, `gene_codon_frequencies.tsv`, `gene_rscu.tsv`
- `gene_cai.tsv`, `gene_gc_content.tsv`
- `codon_reference_weights.tsv`, `host_vs_virus_codon_usage.tsv`

Every file is keyed by gene ID, using the same CDS IDs as HAROLD and RIBOLD.

## 3. Testing and validation

Unit tests (synthetic):

- The longest-CDS choice picks the longer of two transcripts of one gene.
- A CDS with an internal stop, or a length not divisible by 3, is flagged and
  excluded.
- RSCU is 1 when all synonymous codons are used equally.
- CAI is 1 for a sequence built only from the reference's top codons.
- Stop codons and Met/Trp are excluded from RSCU and CAI.
- Embedded viral ORFs are still included, since complete CDSs are used.

Real-data checks:

- Every HSV-1 ORF yields a valid CDS (no internal stops); the count is
  reported.
- The CAI reference set has exactly 500 genes, none viral.
- Host GC3 and CAI distributions look plausible for human genes. This is a
  sanity check, not a pass/fail threshold.

Sensitivity: rerun CAI with a 1,000-gene reference set and report how host and
viral CAI rankings change.

Reproducibility: two identical runs give identical outputs.

## 4. Rollout

- **Repo:** `ribold`, under `workflow/scripts/codon/`, as an optional module,
  off by default. Existing CDS quantification and TE steps are unchanged.
- **Config:** `codon_analysis.sequence_based.enabled`, following the block in
  the parent plan (Module F).
- **Outputs:** `codon_analysis/sequence_based/` in the workdir, so results
  stay with their data.
- **Branch:** `feat/codon-sequence` from `init`, merged after review.
- **Done when:** all unit tests pass; the real-data checks pass; the summary
  table and a short README section are written; #11 is closed.
- **Not in scope:** Ribo-seq occupancy (#12) and TE correlation (#13). Both
  reuse this module's outputs and start after #11.
