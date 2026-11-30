#!/usr/bin/env python3
"""Host vs virus comparison of gene-level metrics and of what drives codon differences.

Writes two tables into --outdir (normally <workdir>/codon_analysis/sequence_based):

host_vs_virus_gene_metrics.tsv
    Distribution of CAI, GC, GC3 and CDS length in codons for host and viral
    genes, with a Mann-Whitney U test, BH-adjusted p-values and the
    rank-biserial effect size (positive: host larger).

host_vs_virus_composition.tsv
    Whether the per-codon host/virus frequency differences follow amino acid
    composition or synonymous (within amino acid) choice, and whether the
    synonymous choice follows the third-position nucleotide.
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

from codon_metrics import CODON_TABLE, SENSE, SYNONYMOUS, frequencies, read_fasta
from compare_host_virus import pooled
from integration import _num, bh_adjust, read_table, wilcoxon_effect, write_tsv

METRICS = ("cai", "gc", "gc3", "length_codons")
METRIC_COLS = ["metric", "n_host", "n_virus", "median_host", "median_virus", "U", "p", "p_adj_bh", "rank_biserial"]
COMPOSITION_COLS = ["analysis", "term", "value"]


def metric_comparison(host: dict[str, dict], virus: dict[str, dict]) -> list[dict]:
    """Rank-sum test of each metric between host and viral genes.

    ``host`` and ``virus`` map gene_id to a dict holding the metrics (None = missing).
    """
    rows = []
    for met in METRICS:
        a = [m[met] for m in host.values() if m.get(met) is not None]
        b = [m[met] for m in virus.values() if m.get(met) is not None]
        r = wilcoxon_effect(a, b)
        rows.append(
            {
                "metric": met,
                "n_host": r["n_a"],
                "n_virus": r["n_b"],
                "median_host": r["median_a"],
                "median_virus": r["median_b"],
                "U": r["U"],
                "p": r["p"],
                "rank_biserial": r["rank_biserial"],
            }
        )
    for r, adj in zip(rows, bh_adjust([r["p"] for r in rows])):
        r["p_adj_bh"] = adj
    return rows


def _wmean(vals: list[float], w: list[float]) -> float:
    return sum(v * x for v, x in zip(vals, w)) / sum(w)


def _r2(vals: list[float], w: list[float], groups: list[str]) -> float:
    """Weighted share of the variance of ``vals`` explained by group means."""
    mean = _wmean(vals, w)
    sst = sum(x * (v - mean) ** 2 for v, x in zip(vals, w))
    if sst == 0:
        return float("nan")
    sse = 0.0
    for g in set(groups):
        idx = [i for i, k in enumerate(groups) if k == g]
        gm = _wmean([vals[i] for i in idx], [w[i] for i in idx])
        sse += sum(w[i] * (vals[i] - gm) ** 2 for i in idx)
    return 1 - sse / sst


def composition_effects(host: dict[str, str], virus: dict[str, str]) -> list[dict]:
    """Split the per-codon log2(virus/host) frequency ratio into its two components.

    For codon c of amino acid a: log2(f_v/f_h) = log2(F_v/F_h) + log2(s_v/s_h), where F is the
    amino acid frequency and s = f/F is the codon's share within its amino acid. The first term
    is amino acid composition, the second is synonymous codon choice. Shares of the weighted
    sum of squares (weight: mean codon frequency) are reported; they add up to 1. The
    synonymous term is then related to the codon's third-position nucleotide.
    """
    fh, fv = frequencies(pooled(host)), frequencies(pooled(virus))
    codons = [c for c in SENSE if fh.get(c, 0) > 0 and fv.get(c, 0) > 0]
    aa_h = {a: sum(fh.get(c, 0) for c in cs) for a, cs in SYNONYMOUS.items()}
    aa_v = {a: sum(fv.get(c, 0) for c in cs) for a, cs in SYNONYMOUS.items()}
    d_tot, d_aa, d_syn, w, third, multi = [], [], [], [], [], []
    for c in codons:
        a = CODON_TABLE[c]
        t = math.log2(fv[c] / fh[c])
        x = math.log2(aa_v[a] / aa_h[a])
        d_tot.append(t)
        d_aa.append(x)
        d_syn.append(t - x)
        w.append((fh[c] + fv[c]) / 2)
        third.append(c[2])
        multi.append(len(SYNONYMOUS[a]) > 1)
    rows: list[dict] = []
    if not codons:
        return rows

    def add(analysis: str, term: str, value: float) -> None:
        rows.append({"analysis": analysis, "term": term, "value": value})

    ss_tot = sum(x * t * t for x, t in zip(w, d_tot))
    ss_aa = sum(x * a * a for x, a in zip(w, d_aa))
    ss_syn = sum(x * s * s for x, s in zip(w, d_syn))
    cross = 2 * sum(x * a * s for x, a, s in zip(w, d_aa, d_syn))
    add("log2_ratio_decomposition", "n_codons", float(len(codons)))
    add("log2_ratio_decomposition", "amino_acid_composition_share", ss_aa / ss_tot if ss_tot else float("nan"))
    add("log2_ratio_decomposition", "synonymous_choice_share", ss_syn / ss_tot if ss_tot else float("nan"))
    add("log2_ratio_decomposition", "covariance_share", cross / ss_tot if ss_tot else float("nan"))

    keep = [i for i, m in enumerate(multi) if m]  # single-codon amino acids have no synonymous choice
    vals = [d_syn[i] for i in keep]
    wk = [w[i] for i in keep]
    base = [third[i] for i in keep]
    gc = ["GC" if b in "GC" else "AT" for b in base]
    add("synonymous_log2_ratio_by_third_base", "n_codons", float(len(keep)))
    if keep:
        add("synonymous_log2_ratio_by_third_base", "r2_third_base", _r2(vals, wk, base))
        add("synonymous_log2_ratio_by_third_base", "r2_gc_vs_at", _r2(vals, wk, gc))
        for b in "ACGT":
            idx = [i for i, k in enumerate(base) if k == b]
            if idx:
                add("synonymous_log2_ratio_by_third_base", f"mean_log2_ratio_{b}_ending", _wmean([vals[i] for i in idx], [wk[i] for i in idx]))
    return rows


def _gene_metrics(seq_dir: Path) -> tuple[dict[str, dict], dict[str, dict]]:
    gc = {r["gene_id"]: r for r in read_table(seq_dir / "gene_gc_content.tsv")}
    host: dict[str, dict] = {}
    virus: dict[str, dict] = {}
    for r in read_table(seq_dir / "gene_cai.tsv"):
        g = gc.get(r["gene_id"])
        if g is None:
            continue
        m = {
            "cai": _num(r["cai"]),
            "gc": _num(g["gc"]),
            "gc3": _num(g["gc3"]),
            "length_codons": _num(g["length_codons"]),
        }
        (virus if r["source"] == "virus" else host)[r["gene_id"]] = m
    return host, virus


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seq-dir", required=True, type=Path, help="sequence_based dir with the module's tables")
    ap.add_argument("--outdir", type=Path, help="default: --seq-dir")
    a = ap.parse_args(argv)
    out = a.outdir or a.seq_dir
    out.mkdir(parents=True, exist_ok=True)
    host_m, virus_m = _gene_metrics(a.seq_dir)
    write_tsv(out / "host_vs_virus_gene_metrics.tsv", metric_comparison(host_m, virus_m), METRIC_COLS)
    seqs = read_fasta(a.seq_dir / "cds_sequences.fasta")
    host = {g: s for g, s in seqs.items() if g in host_m}
    virus = {g: s for g, s in seqs.items() if g in virus_m}
    write_tsv(out / "host_vs_virus_composition.tsv", composition_effects(host, virus), COMPOSITION_COLS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
