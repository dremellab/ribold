#!/usr/bin/env python3
"""CAI reference weights and per-CDS CAI scores.

Weights are w = count / max synonymous count in the reference set, computed
once and applied to host and viral CDSs. Codons never seen in the reference
are given a count of 0.5 so that the geometric mean stays defined. Stop
codons, Met and Trp are excluded.
"""
from __future__ import annotations

import argparse
import math
import sys
from collections import Counter
from pathlib import Path

from codon_metrics import SCORABLE_AA, SYNONYMOUS, count_codons, fmt, read_fasta

PSEUDOCOUNT = 0.5


def build_weights(ref_seqs: dict[str, str]) -> dict[str, float]:
    total: Counter = Counter()
    for seq in ref_seqs.values():
        total.update(count_codons(seq))
    w: dict[str, float] = {}
    for aa in SCORABLE_AA:
        cods = SYNONYMOUS[aa]
        counts = {c: total.get(c, 0) or PSEUDOCOUNT for c in cods}
        top = max(counts.values())
        for c in cods:
            w[c] = counts[c] / top
    return w


def cai(seq: str, weights: dict[str, float]) -> float:
    cnt = count_codons(seq)
    n = 0
    s = 0.0
    for cod, k in cnt.items():
        if cod in weights:
            s += k * math.log(weights[cod])
            n += k
    return math.exp(s / n) if n else float("nan")


def select_reference(cpm: dict[str, float], n: int, exclude: set[str]) -> list[str]:
    """Top-n genes by CPM (ties broken by gene ID), skipping excluded IDs."""
    ranked = sorted((g for g in cpm if g not in exclude), key=lambda g: (-cpm[g], g))
    return ranked[:n]


def read_mean_cpm(counts_tsv: Path, mock_cols: list[str]) -> dict[str, float]:
    """Mean CPM over the given mock columns of a gene x sample counts table."""
    with open(counts_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = [header.index(c) for c in mock_cols]
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    totals = [sum(float(r[i]) for r in rows) for i in idx]
    return {
        r[0]: sum(float(r[i]) / t * 1e6 for i, t in zip(idx, totals)) / len(idx)
        for r in rows
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--host-fasta", required=True, type=Path)
    ap.add_argument("--virus-fasta", required=True, type=Path)
    ap.add_argument("--counts", required=True, type=Path, help="host gene counts TSV")
    ap.add_argument("--mock-cols", required=True, nargs="+")
    ap.add_argument("--n-ref", type=int, default=500)
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)
    a.outdir.mkdir(parents=True, exist_ok=True)
    host = read_fasta(a.host_fasta)
    virus = read_fasta(a.virus_fasta)
    cpm = {g: v for g, v in read_mean_cpm(a.counts, a.mock_cols).items() if g in host}
    ref_ids = select_reference(cpm, a.n_ref, exclude=set(virus))
    w = build_weights({g: host[g] for g in ref_ids})
    with open(a.outdir / "codon_reference_weights.tsv", "w") as fh:
        fh.write("codon\tweight\n")
        for c in sorted(w):
            fh.write(f"{c}\t{w[c]:.6g}\n")
    with open(a.outdir / "gene_cai.tsv", "w") as fh:
        fh.write("gene_id\tsource\tin_reference\tcai\n")
        for src, seqs in (("host", host), ("virus", virus)):
            for g in sorted(seqs):
                fh.write(f"{g}\t{src}\t{int(g in ref_ids)}\t{fmt(cai(seqs[g], w))}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
