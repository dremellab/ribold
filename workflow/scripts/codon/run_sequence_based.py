#!/usr/bin/env python3
"""Run the full sequence-based codon usage module for host and HSV-1.

Writes all outputs listed in the design into --outdir
(normally <workdir>/results/codon_analysis/sequence_based).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import cai
import cds_extract
import codon_metrics
import compare_distributions
import compare_host_virus


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--host-gtf", required=True, type=Path)
    ap.add_argument("--host-fasta", required=True, type=Path)
    ap.add_argument("--virus-gtf", required=True, type=Path, help="viral quantification GTF")
    ap.add_argument("--virus-fasta", required=True, type=Path)
    ap.add_argument("--counts", required=True, type=Path)
    ap.add_argument("--mock-cols", nargs="+", default=["mock_rep1", "mock_rep2"])
    ap.add_argument("--virus-prefix", default="KT899744delRR_")
    ap.add_argument("--n-ref", type=int, default=500)
    ap.add_argument("--n-ref-large", type=int, default=1000, help="larger reference set for the sensitivity check")
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)

    host_cds = cds_extract.extract_cds(a.host_fasta, a.host_gtf)
    virus_cds = cds_extract.extract_cds(a.virus_fasta, a.virus_gtf)
    if a.virus_prefix:  # empty prefix: every CDS in the viral GTF is viral
        virus_cds = {g: r for g, r in virus_cds.items() if g.startswith(a.virus_prefix)}
        host_cds = {g: r for g, r in host_cds.items() if not g.startswith(a.virus_prefix)}
    cds_extract.write_outputs({**host_cds, **virus_cds}, a.outdir)
    seqs = codon_metrics.read_fasta(a.outdir / "cds_sequences.fasta")
    host = {g: s for g, s in seqs.items() if g in host_cds}
    virus = {g: s for g, s in seqs.items() if g in virus_cds}

    codon_metrics.main(["--fasta", str(a.outdir / "cds_sequences.fasta"), "--outdir", str(a.outdir)])
    cai.run(host, virus, a.counts, a.mock_cols, a.n_ref, a.outdir)
    compare_host_virus.write_table(
        compare_host_virus.compare(host, virus), a.outdir / "host_vs_virus_codon_usage.tsv"
    )
    sens = cai.sensitivity(host, virus, a.counts, a.mock_cols, a.n_ref, a.n_ref_large)
    cai.write_sensitivity(sens, a.n_ref, a.n_ref_large, a.outdir / "cai_reference_sensitivity.tsv")
    compare_distributions.main(["--seq-dir", str(a.outdir)])
    if not a.no_plots:
        import plot_sequence_based

        plot_sequence_based.main(["--indir", str(a.outdir), "--outdir", str(a.outdir / "plots")])
    return 0


if __name__ == "__main__":
    sys.exit(main())
