#!/usr/bin/env python3
"""Relate A-site codon occupancy to CAI and translation efficiency (Module B).

1. Codon level: per sample and organism, Spearman correlation of A-site occupancy and pause score
   with the host CAI weight of the codon (codon_reference_weights.tsv). Do the codons that host
   genes use most (high CAI weight) also move through the A site faster?
2. Gene level: each gene gets a slowness score, the mean A-site pause score of its codons, using
   the pause scores of the reference group measured on HOST genes (mean over replicates). The
   same host-derived scale is applied to host and viral genes. For each group the score is then
   correlated (Spearman) with CAI and with log2 TE, and with log2 TE after removing the effect of CAI
   (partial Spearman), since CAI and slowness both come from codon choice.

Caveat: Ribo-seq counts form the numerator of TE and the occupancy values, so TE and slowness are
not independent in the reference group itself; that group's rows are marked circular.

Inputs: occupancy/aggregate/occupancy_by_sample.tsv, sequence_based/{codon_reference_weights,
gene_codon_counts}.tsv and integration/gene_codon_TE_matrix.tsv.

Writes into --outdir:
  occupancy_vs_cai_weight.tsv        codon-level correlations per sample
  gene_slowness_scores.tsv           slowness per gene
  slowness_vs_te_cai.tsv             gene-level correlations per organism and group
  a_site_occupancy_vs_cai_weight.png codon-level scatter, host, reference group
  slowness_vs_log2_te.png            gene-level scatter, host, per group
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

from codon_occupancy_aggregate import fmt, num, read_tsv, write_rows


def spearman(x: list[float], y: list[float]):
    if len(x) < 5:
        return None, None
    from scipy.stats import spearmanr

    res = spearmanr(x, y)
    return (None, None) if res.correlation != res.correlation else (float(res.correlation), float(res.pvalue))


def partial_spearman(x: list[float], y: list[float], z: list[float]):
    """Spearman of x and y after removing the rank-linear effect of z; returns (rho, p)."""
    if len(x) < 8:
        return None, None
    import numpy as np
    from scipy.stats import rankdata, pearsonr

    rx, ry, rz = (rankdata(v) for v in (x, y, z))
    A = np.column_stack([np.ones(len(rz)), rz])
    res = lambda r: r - A @ np.linalg.lstsq(A, r, rcond=None)[0]  # noqa: E731
    rho, p = pearsonr(res(rx), res(ry))
    return (None, None) if rho != rho else (float(rho), float(p))


def codon_level(rows, weights):
    by = defaultdict(dict)  # (sample, group, rep, organism) -> codon -> (occupancy, pause)
    for r in rows:
        if r["site"] != "A":
            continue
        by[(r["sample"], r["group"], r["replicate"], r["organism"])][r["codon"]] = (num(r["occupancy"]), num(r["pause_score"]))
    out = []
    for (s, g, rep, org), d in sorted(by.items()):
        for k, name in ((0, "occupancy"), (1, "pause_score")):
            c = [c for c in d if d[c][k] is not None and c in weights]
            rho, p = spearman([weights[x] for x in c], [d[x][k] for x in c])
            out.append([s, g, rep, org, name, len(c), rho, p])
    return out


def reference_pause(rows, reference: str) -> dict[str, float]:
    acc = defaultdict(list)
    for r in rows:
        if r["group"] == reference and r["organism"] == "host" and r["site"] == "A" and num(r["pause_score"]) is not None:
            acc[r["codon"]].append(num(r["pause_score"]))
    return {c: sum(v) / len(v) for c, v in acc.items()}


def slowness(counts_file: Path, pause: dict[str, float]) -> dict[str, tuple[float, int]]:
    out = {}
    with open(counts_file, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            num_, n = 0.0, 0
            for c, p in pause.items():
                k = int(r.get(c, 0) or 0)
                num_ += k * p
                n += k
            if n:
                out[r["gene_id"]] = (num_ / n, n)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--by-sample", required=True, type=Path, help="occupancy/aggregate/occupancy_by_sample.tsv")
    ap.add_argument("--codon-dir", required=True, type=Path, help="Module A sequence_based dir")
    ap.add_argument("--te-matrix", required=True, type=Path, help="integration/gene_codon_TE_matrix.tsv")
    ap.add_argument("--reference-group", default="mock")
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)
    a.outdir.mkdir(parents=True, exist_ok=True)

    rows = read_tsv(a.by_sample)
    weights = {r["codon"]: num(r["weight"]) for r in read_tsv(a.codon_dir / "codon_reference_weights.tsv") if num(r["weight"]) is not None}
    write_rows(
        a.outdir / "occupancy_vs_cai_weight.tsv",
        ["sample", "group", "replicate", "organism", "metric", "n_codons", "spearman", "p_value"],
        codon_level(rows, weights),
    )

    pause = reference_pause(rows, a.reference_group)
    slow = slowness(a.codon_dir / "gene_codon_counts.tsv", pause)
    write_rows(a.outdir / "gene_slowness_scores.tsv", ["gene_id", "n_codons_scored", "slowness"], [[g, n, s] for g, (s, n) in sorted(slow.items())])

    te = read_tsv(a.te_matrix)
    pts = defaultdict(list)  # (organism, group) -> (slowness, cai, log2_te)
    for r in te:
        if r["gene_id"] in slow and num(r["cai"]) is not None:
            pts[(r["organism"], r["group"])].append((slow[r["gene_id"]][0], num(r["cai"]), num(r["log2_te"])))
    out = []
    for (org, grp), v in sorted(pts.items()):
        rc, pc = spearman([p[0] for p in v], [p[1] for p in v])
        t = [p for p in v if p[2] is not None]
        rt, pt = spearman([p[0] for p in t], [p[2] for p in t])
        rp, pp = partial_spearman([p[0] for p in t], [p[2] for p in t], [p[1] for p in t])
        out.append([org, grp, grp == a.reference_group, len(v), rc, pc, len(t), rt, pt, rp, pp])
    write_rows(
        a.outdir / "slowness_vs_te_cai.tsv",
        ["organism", "group", "circular", "n_genes_cai", "spearman_cai", "p_cai", "n_genes_te", "spearman_log2_te", "p_log2_te", "partial_spearman_te_given_cai", "p_partial"],
        out,
    )
    plots(rows, weights, pts, a.reference_group, a.outdir)
    return 0


def plots(rows, weights, pts, reference, outdir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sel = [r for r in rows if r["group"] == reference and r["organism"] == "host" and r["site"] == "A" and num(r["occupancy"]) is not None]
    reps = sorted({r["replicate"] for r in sel})
    if sel:
        fig, axes = plt.subplots(1, len(reps), figsize=(3.4 * len(reps), 3.2), squeeze=False, sharey=True)
        for ax, rep in zip(axes[0], reps):
            d = [r for r in sel if r["replicate"] == rep and r["codon"] in weights]
            ax.scatter([weights[r["codon"]] for r in d], [num(r["occupancy"]) for r in d], s=10, color="#4C78A8")
            ax.set_title(f"{reference} replicate {rep}", fontsize=9)
            ax.set_xlabel("CAI weight of the codon")
        axes[0][0].set_ylabel("host A-site occupancy")
        fig.tight_layout()
        fig.savefig(outdir / "a_site_occupancy_vs_cai_weight.png", dpi=150)
        plt.close(fig)
    groups = sorted(g for (o, g) in pts if o == "host")
    if groups:
        fig, axes = plt.subplots(1, len(groups), figsize=(2.6 * len(groups), 2.8), squeeze=False, sharex=True, sharey=True)
        for ax, g in zip(axes[0], groups):
            v = [p for p in pts[("host", g)] if p[2] is not None]
            ax.scatter([p[0] for p in v], [p[2] for p in v], s=2, alpha=0.3, color="#4C78A8", rasterized=True)
            ax.set_title(g, fontsize=9)
            ax.set_xlabel("slowness score")
        axes[0][0].set_ylabel("log2 TE")
        fig.tight_layout()
        fig.savefig(outdir / "slowness_vs_log2_te.png", dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
