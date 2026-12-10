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
    for c, t in zip(mock_cols, totals):
        if t == 0:
            raise ValueError(f"mock column {c} has no counts in {counts_tsv}")
    return {
        r[0]: sum(float(r[i]) / t * 1e6 for i, t in zip(idx, totals)) / len(idx)
        for r in rows
    }


def _require_reference(ids: list[str], n: int) -> None:
    """Fail on an empty reference set and warn when it is smaller than asked."""
    if not ids:
        raise ValueError(
            "no CAI reference genes: counts-matrix gene IDs do not match the GTF gene IDs"
        )
    if len(ids) < n:
        print(f"warning: only {len(ids)} of {n} CAI reference genes found", file=sys.stderr)


def run(
    host: dict[str, str],
    virus: dict[str, str],
    counts: Path,
    mock_cols: list[str],
    n_ref: int,
    outdir: Path,
) -> list[str]:
    """Write codon_reference_weights.tsv and gene_cai.tsv; return reference IDs."""
    outdir.mkdir(parents=True, exist_ok=True)
    cpm = {g: v for g, v in read_mean_cpm(counts, mock_cols).items() if g in host}
    ref_ids = select_reference(cpm, n_ref, exclude=set(virus))
    _require_reference(ref_ids, n_ref)
    w = build_weights({g: host[g] for g in ref_ids})
    with open(outdir / "codon_reference_weights.tsv", "w") as fh:
        fh.write("codon\tweight\n")
        for c in sorted(w):
            fh.write(f"{c}\t{w[c]:.6g}\n")
    ref_set = set(ref_ids)
    with open(outdir / "gene_cai.tsv", "w") as fh:
        fh.write("gene_id\tsource\tin_reference\tcai\n")
        for src, seqs in (("host", host), ("virus", virus)):
            for g in sorted(seqs):
                fh.write(f"{g}\t{src}\t{int(g in ref_set)}\t{fmt(cai(seqs[g], w))}\n")
    return ref_ids


def sensitivity(
    host: dict[str, str],
    virus: dict[str, str],
    counts: Path,
    mock_cols: list[str],
    n_small: int = 500,
    n_large: int = 1000,
) -> dict:
    """Compare CAI from an n_small vs n_large reference set."""
    cpm = {g: v for g, v in read_mean_cpm(counts, mock_cols).items() if g in host}
    small = select_reference(cpm, n_small, set(virus))
    large = select_reference(cpm, n_large, set(virus))
    _require_reference(small, n_small)
    ws = build_weights({g: host[g] for g in small})
    wl = build_weights({g: host[g] for g in large})
    vs = {g: cai(s, ws) for g, s in virus.items()}
    vl = {g: cai(s, wl) for g, s in virus.items()}
    vs = {g: v for g, v in vs.items() if v == v}
    rank_s = sorted(vs, key=lambda g: (-vs[g], g))
    rank_l = sorted((g for g in vs if vl[g] == vl[g]), key=lambda g: (-vl[g], g))
    hs = {g: cai(host[g], ws) for g in host}
    hl = {g: cai(host[g], wl) for g in host}
    return {
        "overlap": len(set(small) & set(large)),
        "n_small": len(small),
        "top20_small": rank_s[:20],
        "top20_large": rank_l[:20],
        "top20_shared": len(set(rank_s[:20]) & set(rank_l[:20])),
        "viral_spearman": spearman([vs[g] for g in rank_s], [vl[g] for g in rank_s]),
        "host_spearman": spearman(
            [hs[g] for g in sorted(host) if hs[g] == hs[g]],
            [hl[g] for g in sorted(host) if hs[g] == hs[g]],
        ),
    }


def write_sensitivity(res: dict, n_small: int, n_large: int, path: Path) -> None:
    """Write the reference-set sensitivity result as a metric/value table."""
    rows = [
        ("reference_n_small", n_small),
        ("reference_n_large", n_large),
        ("reference_genes_small", res["n_small"]),
        ("reference_overlap", res["overlap"]),
        ("top20_viral_shared", res["top20_shared"]),
        ("viral_cai_rank_spearman", fmt(res["viral_spearman"])),
        ("host_cai_rank_spearman", fmt(res["host_spearman"])),
        ("top20_viral_small", ";".join(res["top20_small"])),
        ("top20_viral_large", ";".join(res["top20_large"])),
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in rows:
            fh.write(f"{k}\t{v}\n")


def _ranks(x: list[float]) -> list[float]:
    order = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0] * len(x)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and x[order[j + 1]] == x[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(a: list[float], b: list[float]) -> float:
    ra, rb = _ranks(a), _ranks(b)
    n = len(ra)
    if n < 2:
        return float("nan")
    ma, mb = sum(ra) / n, sum(rb) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = math.sqrt(sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb))
    return num / den if den else float("nan")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--host-fasta", required=True, type=Path)
    ap.add_argument("--virus-fasta", required=True, type=Path)
    ap.add_argument("--counts", required=True, type=Path, help="host gene counts TSV")
    ap.add_argument("--mock-cols", required=True, nargs="+")
    ap.add_argument("--n-ref", type=int, default=500)
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)
    run(read_fasta(a.host_fasta), read_fasta(a.virus_fasta), a.counts, a.mock_cols, a.n_ref, a.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
