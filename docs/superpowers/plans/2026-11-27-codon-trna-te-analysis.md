# RIBO: Codon Usage, tRNA Analysis and Translation Efficiency

**Issue:** https://github.com/dremellab/ribold/issues/10

## 1. Background

During HSV-1 infection, viral transcripts account for a substantially
different proportion of sequencing reads in Ribo-seq compared with
RNA-seq.

We want to investigate whether codon usage, tRNA availability and
ribosome occupancy contribute to preferential translation of viral
transcripts during infection.

The existing RIBO and HAROLD pipelines provide the foundation for
this analysis through CDS-level quantification and translation
efficiency (TE) calculations.

## 2. Objectives

- Characterize codon usage differences between host and HSV-1 genes.
- Quantify codon-level ribosome occupancy from Ribo-seq data.
- Identify codons potentially associated with ribosome pausing.
- Characterize host tRNA decoding capacity.
- Investigate the relationship between codon usage and TE.
- Evaluate changes in codon demand and occupancy during infection.
- Generate reproducible reports and machine-readable results.

## 3. Biological questions

1. Do HSV-1 genes preferentially use specific synonymous codons?
2. Are viral codons better adapted to the host tRNA pool?
3. Are particular codons associated with increased ribosome occupancy?
4. Does codon occupancy change over the course of HSV-1 infection?
5. Are codon adaptation metrics associated with translation efficiency?
6. Do host genes with virus-like codon usage maintain higher relative
   translation efficiency during infection?
7. Can changes in codon demand explain some of the observed differences
   between host and viral translation?

## 4. Required inputs

| Input | Source | Required |
|---|---|---|
| Host reference FASTA | Reference genome bundle | Yes |
| HSV-1 reference FASTA | Viral reference bundle | Yes |
| Host CDS GTF | Reference genome bundle | Yes |
| HSV-1 CDS GTF | Viral reference bundle | Yes |
| Ribo-seq BAM files | RIBO | Yes |
| RNA-seq CDS count matrix | HAROLD | Yes |
| Ribo-seq CDS count matrix | RIBO | Yes |
| Translation efficiency matrix | RIBO | Yes |
| Sample manifest | RIBO | Yes |
| Host tRNA annotations | GtRNAdb or equivalent | Yes for tRNA analysis |
| tRNA-seq abundance matrix | Experimental data | Optional |
| Charged tRNA measurements | Experimental data | Optional |

## 5. Proposed workflow

    Reference FASTA + CDS GTF
                 |
                 v
         CDS sequence extraction
                 |
                 v
       Sequence-based codon usage --------+
                                          |
    Ribo-seq BAM files                    |
                 |                        |
                 v                        |
         P-site offset estimation         |
                 |                        |
                 v                        |
         Codon-level occupancy -----------+
                                          |
    Host tRNA annotations                 |
    Optional tRNA-seq data                |
                 |                        |
                 v                        |
         tRNA supply analysis ------------+
                                          |
    HAROLD RNA-seq counts                 |
    RIBO CDS counts                       |
                 |                        |
                 v                        |
       Translation efficiency ------------+
                                          |
                                          v
                           Integrated codon/TE analysis
                                          |
                                          v
                                HTML/Quarto report

---

## Module A: Sequence-based codon usage

### Objective

Characterize intrinsic codon usage in host and HSV-1 coding sequences,
independent of sequencing coverage.

### A1. CDS sequence extraction

- [ ] Extract CDS sequences from reference FASTA and GTF files.
- [ ] Respect transcript strand and CDS exon ordering.
- [ ] Handle GTF phase correctly.
- [ ] Validate CDS reading frames.
- [ ] Identify incomplete or invalid CDSs.
- [ ] Identify internal stop codons.
- [ ] Record transcript-to-gene relationships.
- [ ] Define a consistent transcript selection strategy.
- [ ] Maintain compatibility with HAROLD and RIBO CDS identifiers.
- [ ] Use complete biological CDS sequences rather than fragmented
      unique-region counting annotations.

### A2. Calculate codon usage metrics

For each CDS, calculate:

- [ ] Absolute counts for all 64 codons.
- [ ] Relative frequencies for the 61 sense codons.
- [ ] Stop codon usage.
- [ ] Relative synonymous codon usage (RSCU).
- [ ] Codon adaptation index (CAI).
- [ ] GC content.
- [ ] GC content at third codon positions (GC3).
- [ ] Amino acid composition.
- [ ] CDS length in nucleotides and codons.

### A3. Relative synonymous codon usage (RSCU)

Calculate RSCU as:

    RSCU(codon) =
        Observed codon count /
        Expected codon count assuming equal usage
        of synonymous codons

Interpretation:

- RSCU > 1: preferentially used codon.
- RSCU = 1: usage consistent with equal synonymous usage.
- RSCU < 1: underrepresented codon.

### A4. Codon adaptation index (CAI)

- [ ] Define the host reference gene set.
- [ ] Calculate relative synonymous codon weights.
- [ ] Calculate CAI for each host and viral CDS.
- [ ] Document the reference gene set used.
- [ ] Evaluate sensitivity to the choice of reference gene set.

Use the same host-derived reference weights when comparing host and
viral genes.

### A5. Host versus virus comparison

- [ ] Compare aggregate codon frequencies.
- [ ] Compare aggregate RSCU profiles.
- [ ] Compare synonymous codon preferences.
- [ ] Compare CAI distributions.
- [ ] Compare GC and GC3 distributions.
- [ ] Identify overrepresented and underrepresented viral codons.
- [ ] Evaluate whether differences are explained by nucleotide
      composition or amino acid composition.

### Expected outputs

    sequence_based/
    ├── cds_sequences.fasta
    ├── cds_validation.tsv
    ├── gene_codon_counts.tsv
    ├── gene_codon_frequencies.tsv
    ├── gene_rscu.tsv
    ├── gene_cai.tsv
    ├── gene_gc_content.tsv
    ├── gene_amino_acid_composition.tsv
    ├── host_vs_virus_codon_usage.tsv
    └── codon_reference_weights.tsv

### Expected visualizations

- Host versus virus codon frequency bar plots.
- RSCU heatmaps.
- Synonymous codon usage comparison plots.
- CAI distributions.
- GC3 versus CAI scatter plots.
- PCA of gene-level codon usage profiles.

---

## Module B: Ribo-seq-based codon occupancy

### Objective

Determine which codons are occupied by translating ribosomes and
investigate relative codon-specific ribosome accumulation.

### B1. Ribo-seq quality control

- [ ] Generate footprint length distributions.
- [ ] Identify informative footprint lengths.
- [ ] Evaluate CDS enrichment.
- [ ] Evaluate three-nucleotide periodicity.
- [ ] Generate metagene plots around start codons.
- [ ] Generate metagene plots around stop codons.
- [ ] Quantify reading-frame enrichment.
- [ ] Identify samples unsuitable for codon-level analysis.

### B2. P-site offset estimation

- [ ] Estimate P-site offsets for individual footprint lengths.
- [ ] Estimate offsets separately for each sample where appropriate.
- [ ] Validate inferred offsets using metagene profiles.
- [ ] Validate reading-frame periodicity after offset correction.
- [ ] Exclude footprint lengths with unreliable offsets.
- [ ] Store offset values in a reusable TSV file.

### B3. Codon assignment

For each retained ribosome-protected footprint:

- [ ] Identify its genomic alignment.
- [ ] Infer the ribosomal P-site.
- [ ] Map the P-site to transcript/CDS coordinates.
- [ ] Identify the corresponding P-site codon.
- [ ] Infer the A-site codon.
- [ ] Optionally identify the E-site codon.
- [ ] Validate reading-frame assignment.
- [ ] Exclude ambiguous transcript/CDS assignments.
- [ ] Handle strand and spliced CDS coordinates correctly.

### B4. Calculate codon occupancy

Calculate occupancy at multiple levels:

- Individual codon positions within each CDS.
- Individual codon types within each gene.
- Aggregate codon types across host genes.
- Aggregate codon types across viral genes.
- Individual biological samples.
- Infection time points.
- Experimental groups.

- [ ] Generate raw codon occupancy counts.
- [ ] Normalize occupancy for codon frequency.
- [ ] Normalize for gene-level ribosome coverage.
- [ ] Evaluate minimum coverage thresholds.
- [ ] Evaluate sensitivity to exclusion of start/stop-proximal codons.
- [ ] Retain biological replicate information.

### B5. Codon pausing analysis

- [ ] Identify codons with elevated normalized A-site occupancy.
- [ ] Identify codons with elevated normalized P-site occupancy.
- [ ] Compare occupancy between synonymous codons.
- [ ] Compare host and viral codon occupancy.
- [ ] Evaluate occupancy changes over infection time.
- [ ] Investigate reproducibility across biological replicates.

IMPORTANT:

Increased ribosome occupancy may indicate slower elongation or
ribosome pausing rather than increased translation efficiency.

### Candidate tools

| Tool | Purpose |
|---|---|
| riboWaltz | P-site offset estimation and codon analysis |
| RiboVIEW | Codon occupancy and relative dwell-time analysis |
| pysam | BAM processing and custom footprint extraction |
| Biopython | CDS extraction and codon manipulation |
| pandas/polars | Aggregation and integration |

Evaluate existing tools before developing custom implementations.

### Expected outputs

    riboseq_based/
    ├── footprint_length_distribution.tsv
    ├── psite_offsets.tsv
    ├── reading_frame_periodicity.tsv
    ├── cds_position_occupancy.tsv.gz
    ├── gene_codon_psite_counts.tsv
    ├── gene_codon_asite_counts.tsv
    ├── codon_psite_counts.tsv
    ├── codon_asite_counts.tsv
    ├── codon_occupancy.tsv
    ├── codon_pause_scores.tsv
    └── codon_occupancy_by_group.tsv

### Expected visualizations

- Footprint length distributions.
- P-site offset heatmaps.
- Reading-frame periodicity plots.
- Start and stop codon metagene profiles.
- A-site and P-site codon occupancy heatmaps.
- Host versus virus codon occupancy plots.
- Codon pausing plots.
- Codon occupancy time-course plots.

---

## Module C: tRNA supply and codon demand

### Objective

Investigate whether host tRNA decoding capacity is associated with
host and viral codon usage and translation efficiency.

### C1. Host tRNA reference annotations

- [ ] Retrieve host tRNA annotations.
- [ ] Identify tRNA genes and anticodons.
- [ ] Identify tRNA isoacceptors and isodecoders.
- [ ] Distinguish nuclear and mitochondrial tRNAs.
- [ ] Exclude mitochondrial tRNAs from cytosolic translation analysis.
- [ ] Evaluate handling of predicted tRNA pseudogenes.
- [ ] Calculate tRNA gene copy numbers by anticodon.
- [ ] Record annotation sources and versions.

Candidate reference resources:

- GtRNAdb
- tRNAscan-SE
- Experimentally validated tRNA annotations, if available.

### C2. Codon-to-anticodon mapping

- [ ] Build a codon-to-anticodon lookup table.
- [ ] Account for Watson-Crick pairing.
- [ ] Account for wobble base pairing.
- [ ] Account for relevant anticodon modifications where supported.
- [ ] Document assumptions and decoding weights.
- [ ] Identify codons decoded by multiple tRNA species.

### C3. tRNA adaptation index (tAI)

- [ ] Calculate codon-specific tRNA adaptation weights.
- [ ] Calculate gene-level tAI.
- [ ] Compare host and viral tAI distributions.
- [ ] Compare tAI with CAI and GC3.
- [ ] Evaluate associations between tAI and TE.

If experimental tRNA abundance data are unavailable, calculate a
reference-based tAI using tRNA gene copy numbers.

Clearly distinguish reference-based tAI from abundance-based tAI.

### C4. Experimental tRNA abundance (optional)

If suitable tRNA-seq data are available:

- [ ] Obtain sample-level tRNA abundance estimates.
- [ ] Verify experimental compatibility with Ribo-seq samples.
- [ ] Normalize tRNA abundance across samples.
- [ ] Aggregate tRNA abundance by anticodon.
- [ ] Handle multimapping among highly similar tRNA sequences.
- [ ] Evaluate tRNA abundance changes during infection.
- [ ] Calculate condition-specific codon decoding capacity.
- [ ] Calculate abundance-based tAI.

IMPORTANT:

Standard Ribo-seq and conventional RNA-seq do not directly provide
reliable measurements of mature or charged tRNA abundance.

tRNA gene copy numbers represent a genomic proxy and should not be
interpreted as condition-specific functional tRNA concentrations.

### C5. Expression-weighted codon demand

For each codon and sample, estimate demand using:

    Codon demand =
        Sum across genes of:
        CDS codon count × RNA abundance

Additionally, generate a ribosome-occupancy-weighted codon demand
metric using Ribo-seq abundance.

- [ ] Calculate host codon demand.
- [ ] Calculate viral codon demand.
- [ ] Calculate combined host and viral codon demand.
- [ ] Calculate demand by infection time point.
- [ ] Calculate relative viral contribution to codon demand.
- [ ] Evaluate differences in RNA-weighted and Ribo-weighted demand.
- [ ] Compare codon demand with estimated tRNA supply.

Treat ribosome-weighted demand as a proxy rather than a direct
measurement of protein synthesis rate.

### C6. Supply-demand analysis

- [ ] Calculate relative codon decoding capacity.
- [ ] Calculate relative codon demand.
- [ ] Calculate exploratory supply-demand ratios.
- [ ] Identify potentially limiting decoding resources.
- [ ] Investigate associations with codon occupancy.
- [ ] Investigate associations with ribosome pausing.
- [ ] Investigate associations with TE.

Only calculate condition-specific supply-demand ratios when the
available tRNA measurements support that interpretation.

### Expected outputs

    trna_analysis/
    ├── trna_reference_annotations.tsv
    ├── trna_gene_copy_numbers.tsv
    ├── codon_anticodon_mapping.tsv
    ├── codon_decoding_weights.tsv
    ├── trna_supply.tsv
    ├── gene_tai.tsv
    ├── rna_weighted_codon_demand.tsv
    ├── ribo_weighted_codon_demand.tsv
    ├── host_virus_codon_demand.tsv
    └── codon_supply_demand_ratios.tsv

### Expected visualizations

- tRNA abundance by anticodon.
- Codon-to-anticodon decoding heatmaps.
- Host versus virus tAI distributions.
- Codon demand time-course plots.
- Viral contribution to total codon demand.
- tRNA supply versus codon demand scatter plots.
- Codon occupancy versus supply-demand ratio.

---

## Module D: Integration with translation efficiency

### Objective

Integrate sequence-based codon metrics, ribosome occupancy and
tRNA-related metrics with gene-level translation efficiency.

### D1. Integrated gene-level matrix

Create a gene-level analysis matrix containing:

| Column | Source |
|---|---|
| gene_id | GTF |
| gene_name | GTF |
| transcript_id | GTF |
| organism | Reference annotation |
| cds_length | Module A |
| effective_countable_length | Quantification annotation |
| gc_content | Module A |
| gc3_content | Module A |
| codon_counts | Module A |
| codon_frequencies | Module A |
| rscu | Module A |
| cai | Module A |
| tai | Module C |
| rna_abundance | HAROLD |
| ribo_abundance | RIBO |
| translation_efficiency | RIBO |
| log2_translation_efficiency | RIBO |
| sample_id | Sample manifest |
| biological_replicate | Sample manifest |
| infection_time | Sample manifest |

### D2. Correlation analysis

- [ ] Calculate CAI versus TE correlations.
- [ ] Calculate tAI versus TE correlations.
- [ ] Calculate GC3 versus TE correlations.
- [ ] Calculate codon frequency versus TE correlations.
- [ ] Compare host and viral correlations separately.
- [ ] Evaluate correlations at individual infection time points.
- [ ] Apply multiple-testing correction.
- [ ] Report effect sizes and confidence intervals.

### D3. Regression analysis

Evaluate exploratory models such as:

    log2_TE ~ CAI + tAI + GC3 + CDS_length + organism

For time-course data, extend the models to account for infection
time, biological replicates and relevant interactions.

- [ ] Evaluate potential confounding by RNA abundance.
- [ ] Evaluate collinearity between CAI, tAI and GC3.
- [ ] Account for differences in CDS length.
- [ ] Account for repeated measurements of genes and samples.
- [ ] Evaluate model assumptions.
- [ ] Perform sensitivity analyses.

### D4. Translation efficiency stratification

- [ ] Identify highly translated viral genes.
- [ ] Identify poorly translated viral genes.
- [ ] Compare codon usage between high- and low-TE groups.
- [ ] Evaluate differences in CAI and tAI.
- [ ] Identify host genes with virus-like codon usage.
- [ ] Investigate whether these host genes retain higher relative TE.

### D5. Time-course analysis

Evaluate available infection time points, including:

- 2 HPI
- 4 HPI
- 6 HPI
- 8 HPI

- [ ] Compare codon demand across time points.
- [ ] Compare codon occupancy across time points.
- [ ] Compare TE across time points.
- [ ] Evaluate changes in host and viral translation.
- [ ] Report missing or unmatched samples.
- [ ] Evaluate sensitivity to minimum expression thresholds.
- [ ] Evaluate the impact of requiring genes to be expressed across
      all time points.

### Expected outputs

    integration/
    ├── gene_codon_TE_matrix.tsv
    ├── codon_TE_correlations.tsv
    ├── cai_TE_correlations.tsv
    ├── tai_TE_correlations.tsv
    ├── regression_results.tsv
    ├── high_TE_genes.tsv
    ├── low_TE_genes.tsv
    ├── host_virus_like_codon_usage.tsv
    └── timecourse_codon_TE_analysis.tsv

### Expected visualizations

- CAI versus log2 TE.
- tAI versus log2 TE.
- GC3 versus log2 TE.
- Codon-TE correlation heatmaps.
- High- versus low-TE codon usage heatmaps.
- Host versus viral TE distributions.
- Time-course correlation plots.
- Regression coefficient and confidence interval plots.

---

## Module E: Normalization and interpretation

### E1. Compositional bias

The relative contribution of host and viral reads can differ
substantially between RNA-seq and Ribo-seq libraries.

This may affect translation efficiency estimates based on
library-size-normalized counts.

- [ ] Quantify host and viral read fractions for each sample.
- [ ] Report RNA-seq and Ribo-seq library composition.
- [ ] Investigate compositional effects on TE.
- [ ] Compare alternative normalization approaches.
- [ ] Distinguish within-sample from across-time-point comparisons.
- [ ] Document the limitations of normalization without spike-ins.
- [ ] Avoid interpreting relative TE as absolute translation rates.
- [ ] Evaluate spike-in-based normalization if suitable experimental
      data become available.

### E2. Overlapping HSV-1 CDSs

- [ ] Maintain consistent CDS identifiers between modules.
- [ ] Use complete CDS sequences for sequence-based codon analysis.
- [ ] Use unambiguous CDS assignments for read-based analysis.
- [ ] Exclude completely embedded CDSs where independent read
      quantification is not possible.
- [ ] Retain partially overlapping CDSs with unique countable regions.
- [ ] Evaluate the impact of effective countable CDS length.
- [ ] Document excluded genes and ambiguous codon positions.

### E3. Statistical considerations

- [ ] Retain biological replicates throughout the analysis.
- [ ] Define minimum expression and coverage thresholds.
- [ ] Document handling of zero counts and pseudocounts.
- [ ] Apply multiple-testing correction where appropriate.
- [ ] Evaluate sensitivity to normalization choices.
- [ ] Avoid treating sequencing reads as independent biological
      replicates.
- [ ] Distinguish exploratory correlations from causal conclusions.
- [ ] Report limitations arising from small sample sizes.

---

## Module F: Pipeline integration

### Objective

Implement the analysis as an optional extension of RIBO without
disrupting existing CDS quantification and TE workflows.

### Proposed configuration

    codon_analysis:
      enabled: true

      sequence_based:
        enabled: true
        calculate_rscu: true
        calculate_cai: true
        calculate_gc3: true

      riboseq_based:
        enabled: true
        estimate_psite_offsets: true
        calculate_asite_occupancy: true
        calculate_psite_occupancy: true
        calculate_pause_scores: true

      trna_analysis:
        enabled: true
        calculate_tai: true
        trna_reference: ""
        trna_abundance_matrix: ""
        calculate_codon_demand: true

      integration:
        enabled: true
        correlate_with_te: true
        timecourse_analysis: true

      report:
        enabled: true

This configuration is proposed and should be adapted to existing
RIBO configuration conventions.

### Implementation tasks

- [ ] Review existing RIBO outputs and scripts.
- [ ] Review the existing GitHub issue related to codon usage.
- [ ] Identify reusable P-site and codon-level outputs.
- [ ] Evaluate existing external tools.
- [ ] Implement independent analysis modules.
- [ ] Integrate modules into the existing workflow.
- [ ] Add configuration validation.
- [ ] Add dependency management.
- [ ] Add logging and provenance tracking.
- [ ] Add unit tests.
- [ ] Add integration tests.
- [ ] Validate against existing HSV-1 datasets.
- [ ] Document pipeline usage.
- [ ] Release a versioned implementation.

## 7. Proposed output directory

    codon_analysis/
    ├── sequence_based/
    ├── riboseq_based/
    ├── trna_analysis/
    ├── integration/
    ├── normalization/
    ├── qc/
    ├── figures/
    ├── logs/
    ├── analysis_parameters.yaml
    ├── software_versions.tsv
    ├── README.md
    └── codon_analysis_report.html

## 8. Quarto report

Generate a self-contained HTML report with the following sections:

1. Executive summary
2. Input datasets and reference annotations
3. Ribo-seq quality control
4. CDS sequence validation
5. Host versus virus codon usage
6. Relative synonymous codon usage
7. Codon adaptation index
8. P-site offset estimation
9. Codon-level ribosome occupancy
10. Codon pausing analysis
11. Host tRNA decoding capacity
12. tRNA adaptation index
13. Expression-weighted codon demand
14. Supply-demand analysis, where supported
15. Integration with translation efficiency
16. Infection time-course analysis
17. Normalization and compositional bias
18. Statistical analysis
19. Biological interpretation
20. Limitations
21. Software versions and reproducibility

---

## 9. Implementation priorities

### Phase 1: Sequence-based analysis

Priority: Critical

- [ ] Extract and validate CDS sequences.
- [ ] Calculate codon frequencies.
- [ ] Calculate RSCU.
- [ ] Calculate CAI and GC3.
- [ ] Generate host versus virus comparisons.

Deliverable: Sequence-based codon usage report.

### Phase 2: Ribo-seq codon occupancy

Priority: Critical

- [ ] Review existing RIBO outputs.
- [ ] Estimate and validate P-site offsets.
- [ ] Calculate A-site and P-site codon occupancy.
- [ ] Calculate normalized codon occupancy.
- [ ] Generate codon occupancy and pausing reports.

Deliverable: Codon-level ribosome occupancy report.

### Phase 3: Reference-based tRNA analysis

Priority: High

- [ ] Obtain host tRNA reference annotations.
- [ ] Generate codon-to-anticodon mappings.
- [ ] Calculate reference-based tAI.
- [ ] Calculate expression-weighted codon demand.

Deliverable: Reference-based tRNA adaptation and demand report.

### Phase 4: Integration with TE

Priority: High

- [ ] Integrate gene-level codon metrics with TE.
- [ ] Perform correlation and regression analyses.
- [ ] Evaluate host versus viral differences.
- [ ] Evaluate infection time-course trends.

Deliverable: Integrated codon usage and TE report.

### Phase 5: Experimental tRNA analysis

Priority: Conditional

- [ ] Confirm availability of suitable tRNA-seq data.
- [ ] Calculate condition-specific tRNA abundance.
- [ ] Calculate abundance-based tAI.
- [ ] Evaluate condition-specific supply-demand relationships.

Deliverable: Experimental tRNA supply and demand report, if data
are available.

### Phase 6: Production release

Priority: High

- [ ] Integrate all validated modules into RIBO.
- [ ] Add configuration options.
- [ ] Add automated tests.
- [ ] Generate the final Quarto report.
- [ ] Update documentation.
- [ ] Release a new RIBO version.

## 10. Questions for Sarah

- [ ] Is sequence-based codon usage the primary objective?
- [ ] Is codon-level ribosome occupancy also required?
- [ ] Is Sarah interested specifically in A-site occupancy or
      ribosome pausing?
- [ ] Are dedicated tRNA-seq datasets available?
- [ ] Are tRNA abundance measurements available across infection
      time points?
- [ ] Are charged tRNA measurements available?
- [ ] Is there a particular publication or analytical method that
      should be followed?
- [ ] Should RNA-seq and Ribo-seq be used to estimate relative
      codon demand?
- [ ] Which biological hypotheses should be prioritized?
- [ ] Are spike-in experiments planned for TE normalization?

## 11. Acceptance criteria

- [ ] Reproducible CDS sequence extraction.
- [ ] Validated gene-level codon usage metrics.
- [ ] Host versus HSV-1 codon usage comparisons.
- [ ] Validated P-site offsets and reading-frame periodicity.
- [ ] Codon-level A-site and P-site occupancy estimates.
- [ ] Reference-based tRNA adaptation metrics.
- [ ] Expression-weighted codon demand estimates.
- [ ] Integration with gene-level translation efficiency.
- [ ] Infection time-course analysis where supported by the data.
- [ ] Explicit reporting of normalization limitations.
- [ ] Machine-readable output tables.
- [ ] Comprehensive HTML/Quarto report.
- [ ] Automated tests and reproducible implementation.
- [ ] Version-controlled code and documentation.

## 12. References and resources

- riboWaltz:
  https://github.com/LabTranslationalArchitectomics/riboWaltz

- RiboVIEW:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC6954398/

- GtRNAdb:
  https://gtrnadb.ucsc.edu/

- tRNAscan-SE:
  https://github.com/UCSC-LoweLab/tRNAscan-SE

- pysam:
  https://github.com/pysam-developers/pysam

- Biopython:
  https://biopython.org/

## 13. Meeting references

### October 2, 2026

- 25:24–32:17: Initial Ribo-seq pipeline requirements,
  CDS quantification, translation efficiency and P-site discussion.

### November 13, 2026

- 14:12–20:09: TE normalization and compositional bias.
- 15:48: Codon usage and tRNA analysis identified as next steps.
- 23:14–24:10: RIBO extension and implementation planning.
- 37:24: Commitment to complete tRNA analysis.

## 14. Scope clarification

The meeting established codon usage and tRNA analysis as upcoming
development priorities.

The detailed metrics, analysis modules, statistical models,
configuration structure and deliverables in this document represent
a proposed implementation plan rather than requirements explicitly
approved by Sarah.

Experimental tRNA analysis remains conditional on the availability
of appropriate tRNA measurements.
