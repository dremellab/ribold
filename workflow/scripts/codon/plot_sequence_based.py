#!/usr/bin/env python3
"""Plots for the sequence-based codon analysis (host vs virus)."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HOST_COLOR = "#4477aa"
VIRUS_COLOR = "#cc6677"
GC_COLOR = "#117733"
AT_COLOR = "#ddaa33"
META = {"Software": None}

REQUIRED = (
    "gene_cai.tsv",
    "gene_gc_content.tsv",
    "gene_codon_frequencies.tsv",
    "host_vs_virus_codon_usage.tsv",
)


def _num(x: str) -> float:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return float("nan")
    return v


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"required input file not found: {path}")
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def pca(x: np.ndarray, n_components: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """PCA via SVD on column-centred data.

    Returns (scores [n, k], explained variance ratio [k]).
    """
    x = np.asarray(x, dtype=float)
    xc = x - x.mean(axis=0)
    u, s, _vt = np.linalg.svd(xc, full_matrices=False)
    var = s**2
    total = var.sum()
    ratio = var / total if total > 0 else np.zeros_like(var)
    k = min(n_components, len(s))
    scores = u[:, :k] * s[:k]
    if k < n_components:
        scores = np.hstack([scores, np.zeros((scores.shape[0], n_components - k))])
        ratio = np.concatenate([ratio[:k], np.zeros(n_components - k)])
    return scores, ratio[:n_components]


def _save(fig, outdir: Path, name: str) -> None:
    fig.tight_layout()
    fig.savefig(outdir / name, dpi=120, metadata=META)
    plt.close(fig)


def _empty(outdir: Path, name: str, msg: str) -> None:
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.text(0.5, 0.5, msg, ha="center", va="center")
    ax.set_axis_off()
    _save(fig, outdir, name)


def _codon_order(usage: list[dict[str, str]]) -> list[dict[str, str]]:
    return sorted(usage, key=lambda r: (r["amino_acid"], r["codon"]))


def plot_codon_frequency(usage, outdir: Path) -> None:
    rows = _codon_order(usage)
    host = np.array([_num(r["host_frequency"]) for r in rows])
    virus = np.array([_num(r["virus_frequency"]) for r in rows])
    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(20, 5))
    w = 0.4
    if np.isfinite(host).any():
        ax.bar(x - w / 2, np.nan_to_num(host), w, color=HOST_COLOR, label="host")
    if np.isfinite(virus).any():
        ax.bar(x + w / 2, np.nan_to_num(virus), w, color=VIRUS_COLOR, label="virus")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r['codon']} {r['amino_acid']}" for r in rows], rotation=90, fontsize=7)
    ax.set_xlim(-1, len(rows))
    ax.set_xlabel("Codon (amino acid)")
    ax.set_ylabel("Relative codon frequency")
    ax.set_title("Codon frequency, host vs virus")
    ax.legend()
    _save(fig, outdir, "codon_frequency_host_vs_virus.png")


def plot_rscu_heatmap(usage, outdir: Path) -> None:
    rows = [r for r in _codon_order(usage) if np.isfinite(_num(r["host_rscu"])) and np.isfinite(_num(r["virus_rscu"]))]
    if not rows:
        _empty(outdir, "rscu_heatmap.png", "No RSCU values available")
        return
    mat = np.array([[_num(r["host_rscu"]), _num(r["virus_rscu"])] for r in rows])
    vmax = max(2.0, float(np.nanmax(mat)))
    from matplotlib.colors import TwoSlopeNorm

    fig, ax = plt.subplots(figsize=(4.5, max(6, len(rows) * 0.2)))
    im = ax.imshow(mat, aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=1.0, vmin=0.0, vmax=vmax), interpolation="nearest")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["host", "virus"])
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{r['amino_acid']} {r['codon']}" for r in rows], fontsize=6)
    prev = None
    for i, r in enumerate(rows):
        if prev is not None and r["amino_acid"] != prev:
            ax.axhline(i - 0.5, color="white", lw=1.2)
        prev = r["amino_acid"]
    cb = fig.colorbar(im, ax=ax, fraction=0.08, pad=0.04)
    cb.set_label("RSCU (1.0 = no bias)")
    ax.set_title("RSCU by codon")
    _save(fig, outdir, "rscu_heatmap.png")


def plot_synonymous(usage, outdir: Path) -> None:
    rows = [r for r in usage if np.isfinite(_num(r["host_rscu"])) and np.isfinite(_num(r["virus_rscu"]))]
    if not rows:
        _empty(outdir, "synonymous_codon_usage.png", "No RSCU values available")
        return
    hx = np.array([_num(r["host_rscu"]) for r in rows])
    vy = np.array([_num(r["virus_rscu"]) for r in rows])
    gc = np.array([r["codon"][2].upper() in "GC" for r in rows])
    fig, ax = plt.subplots(figsize=(7, 6.5))
    ax.scatter(hx[gc], vy[gc], color=GC_COLOR, s=30, label="G/C third base")
    ax.scatter(hx[~gc], vy[~gc], color=AT_COLOR, s=30, marker="s", label="A/T third base")
    lim = max(hx.max(), vy.max()) * 1.05
    ax.plot([0, lim], [0, lim], color="grey", ls="--", lw=1)
    for i in np.argsort(-np.abs(vy - hx))[:8]:
        ax.annotate(rows[i]["codon"], (hx[i], vy[i]), xytext=(4, 4), textcoords="offset points", fontsize=8)
    ax.set_xlabel("Host RSCU")
    ax.set_ylabel("Virus RSCU")
    ax.set_title("Synonymous codon usage, virus vs host")
    ax.legend()
    _save(fig, outdir, "synonymous_codon_usage.png")


def plot_cai(cai_rows, outdir: Path) -> None:
    groups = []
    for org, color in (("host", HOST_COLOR), ("virus", VIRUS_COLOR)):
        vals = np.array([_num(r["cai"]) for r in cai_rows if r["source"] == org])
        vals = vals[np.isfinite(vals)]
        if len(vals):
            groups.append((org, color, vals))
    if not groups:
        _empty(outdir, "cai_distributions.png", "No CAI values available")
        return
    fig, ax = plt.subplots(figsize=(5, 5))
    rng = np.random.default_rng(0)
    for i, (org, color, vals) in enumerate(groups):
        bp = ax.boxplot([vals], positions=[i], widths=0.5, patch_artist=True, showfliers=False)
        bp["boxes"][0].set(facecolor=color, alpha=0.35, edgecolor=color)
        for k in ("medians", "whiskers", "caps"):
            for ln in bp[k]:
                ln.set(color=color)
        if org == "virus" or len(vals) <= 200:
            ax.scatter(i + rng.uniform(-0.15, 0.15, len(vals)), vals, s=14, color=color, alpha=0.8, zorder=3)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"{g[0]}\n(n={len(g[2])})" for g in groups])
    ax.set_ylabel("CAI")
    ax.set_title("CAI distributions (all genes, incl. reference set)")
    _save(fig, outdir, "cai_distributions.png")


def _source_map(cai_rows) -> dict[str, str]:
    return {r["gene_id"]: r["source"] for r in cai_rows}


def plot_gc3_cai(cai_rows, gc_rows, outdir: Path) -> None:
    src = _source_map(cai_rows)
    cai = {r["gene_id"]: _num(r["cai"]) for r in cai_rows}
    fig, ax = plt.subplots(figsize=(6, 5))
    for org, color, s, a, ras in (("host", HOST_COLOR, 4, 0.4, True), ("virus", VIRUS_COLOR, 24, 0.85, False)):
        pts = [(_num(r["gc3"]), cai.get(r["gene_id"], float("nan"))) for r in gc_rows if src.get(r["gene_id"]) == org]
        pts = [p for p in pts if np.isfinite(p[0]) and np.isfinite(p[1])]
        if pts:
            a_ = np.array(pts)
            ax.scatter(a_[:, 0], a_[:, 1], s=s, alpha=a, color=color, rasterized=ras, label=f"{org} (n={len(pts)})")
    if ax.get_legend_handles_labels()[0]:
        ax.legend()
    ax.set_xlabel("GC3")
    ax.set_ylabel("CAI")
    ax.set_title("GC3 vs CAI")
    _save(fig, outdir, "gc3_vs_cai.png")


def plot_pca(cai_rows, freq_rows, outdir: Path) -> None:
    src = _source_map(cai_rows)
    codons = [c for c in (freq_rows[0].keys() if freq_rows else []) if c != "gene_id"]
    ids, mats = [], []
    for r in freq_rows:
        v = [_num(r[c]) for c in codons]
        if r["gene_id"] in src and np.all(np.isfinite(v)):
            ids.append(r["gene_id"])
            mats.append(v)
    if len(ids) < 3:
        _empty(outdir, "codon_usage_pca.png", "Too few genes for PCA")
        return
    scores, ratio = pca(np.array(mats), 2)
    org = np.array([src[i] for i in ids])
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    for name, color, s, a, ras in (("host", HOST_COLOR, 6, 0.4, True), ("virus", VIRUS_COLOR, 28, 0.9, False)):
        m = org == name
        if m.any():
            ax.scatter(scores[m, 0], scores[m, 1], s=s, alpha=a, color=color, rasterized=ras, label=f"{name} (n={int(m.sum())})")
    ax.legend()
    ax.set_xlabel(f"PC1 ({ratio[0] * 100:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({ratio[1] * 100:.1f}% variance)")
    ax.set_title("PCA of gene-level codon frequencies")
    _save(fig, outdir, "codon_usage_pca.png")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--indir", required=True, type=Path, help="sequence_based results directory")
    p.add_argument("--outdir", required=True, type=Path, help="output directory for PNG plots")
    a = p.parse_args(argv)
    try:
        data = {n: read_tsv(a.indir / n) for n in REQUIRED}
    except FileNotFoundError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    a.outdir.mkdir(parents=True, exist_ok=True)
    plot_codon_frequency(data["host_vs_virus_codon_usage.tsv"], a.outdir)
    plot_rscu_heatmap(data["host_vs_virus_codon_usage.tsv"], a.outdir)
    plot_synonymous(data["host_vs_virus_codon_usage.tsv"], a.outdir)
    plot_cai(data["gene_cai.tsv"], a.outdir)
    plot_gc3_cai(data["gene_cai.tsv"], data["gene_gc_content.tsv"], a.outdir)
    plot_pca(data["gene_cai.tsv"], data["gene_codon_frequencies.tsv"], a.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
