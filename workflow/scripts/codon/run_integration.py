#!/usr/bin/env python3
"""Run the codon usage vs translation efficiency integration (ribold#13).

Reads the sequence-based codon metrics and a TE matrix, and writes D1 to D5
tables and figures into --outdir (normally <workdir>/results/codon_analysis/integration).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import integration as ig


def _plots(rows: list[dict], corr: list[dict], tc: list[dict], reg: list[dict], outdir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    meta = {"Software": None}
    colors = {"host": "#4477aa", "HSV-1": "#cc6677"}
    for met, label in (("cai", "CAI"), ("gc3", "GC3")):
        fig, axes = plt.subplots(2, 5, figsize=(16, 6), sharey=True)
        for i, org in enumerate(("host", "HSV-1")):
            for j, grp in enumerate(ig.GROUPS):
                ax = axes[i][j]
                pts = [r for r in rows if r["organism"] == org and r["group"] == grp and r["log2_te"] is not None and r[met] is not None]
                ax.scatter([r[met] for r in pts], [r["log2_te"] for r in pts], s=3 if org == "host" else 10, alpha=0.4, color=colors[org], rasterized=True)
                ax.set_title(f"{org} {grp} (n={len(pts)})", fontsize=9)
                ax.set_xlabel(label)
                if j == 0:
                    ax.set_ylabel("log2 TE")
        fig.tight_layout()
        fig.savefig(outdir / f"{met}_vs_log2_te.png", dpi=120, metadata=meta)
        plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, org in zip(axes, ("host", "HSV-1")):
        for met in ig.METRICS:
            pts = [r for r in tc if r["organism"] == org and r["metric"] == met]
            xs = [ig.GROUPS.index(r["group"]) for r in pts if r["rho_all"] is not None]
            ax.plot(xs, [r["rho_all"] for r in pts if r["rho_all"] is not None], marker="o", label=met)
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_xticks(range(len(ig.GROUPS)))
        ax.set_xticklabels(ig.GROUPS)
        ax.set_title(org)
        ax.set_ylabel("Spearman rho with log2 TE")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / "correlation_timecourse.png", dpi=120, metadata=meta)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 5))
    terms = [t for t in ("cai", "gc3", "log10_cds_length", "organism_HSV1")]
    k = 0
    ticks, labels = [], []
    for grp in ig.GROUPS:
        for t in terms:
            r = next((x for x in reg if x["group"] == grp and x["model"] == "full" and x["term"] == t), None)
            if r is None or r["ci_low"] is None:
                continue
            ax.errorbar(r["coef"], k, xerr=[[r["coef"] - r["ci_low"]], [r["ci_high"] - r["coef"]]], fmt="o", color="#4477aa")
            ticks.append(k)
            labels.append(f"{grp} {t}")
            k += 1
    ax.axvline(0, color="grey", lw=0.5)
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("coefficient (log2 TE), full model, 95% CI")
    fig.tight_layout()
    fig.savefig(outdir / "regression_coefficients.png", dpi=120, metadata=meta)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--te-matrix", required=True, type=Path, help="results/te/te_matrix.tsv")
    ap.add_argument("--te-by-group", type=Path, help="te_by_group.tsv (default: next to the TE matrix)")
    ap.add_argument("--codon-dir", required=True, type=Path, help="codon_analysis/sequence_based")
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--no-plots", action="store_true")
    a = ap.parse_args(argv)

    by_group = a.te_by_group or a.te_matrix.with_name("te_by_group.tsv")
    a.outdir.mkdir(parents=True, exist_ok=True)
    metrics = ig.load_metrics(a.codon_dir)
    te = ig.load_te(a.te_matrix)
    cpm = ig.load_cpm(by_group)
    rows, js = ig.build_integrated(metrics, te, cpm, ig.excluded_ids())
    corr = ig.correlations(rows, a.n_boot, a.seed)
    reg = ig.regression(rows)
    org_reg = ig.organism_regression(rows)
    strat = ig.stratification(rows)
    tc = ig.timecourse(rows, a.n_boot, a.seed)
    summary = ig.build_summary(rows, te, metrics, js, str(a.te_matrix))

    o = a.outdir
    ig.write_tsv(o / "gene_codon_TE_matrix.tsv", rows, ["gene_id", "gene_name", "organism", "group", "cai", "gc3", "gc", "cds_length", "log2_te", "ribo_mean_cpm", "rna_mean_cpm"])
    ig.write_tsv(o / "codon_TE_correlations.tsv", corr, ["organism", "group", "metric", "n", "rho", "ci_low", "ci_high", "p", "p_adj_bh"])
    ig.write_tsv(
        o / "regression_results.tsv",
        [{"organism": "pooled", **r} for r in reg] + org_reg,
        ["organism", "group", "model", "term", "n", "coef", "se", "ci_low", "ci_high", "p", "vif", "r2", "note"],
    )
    gcols = ["gene_id", "gene_name", "organism", "group", "log2_te", "cai", "gc3", "gc", "cds_length"]
    ig.write_tsv(o / "high_TE_genes.tsv", strat["high"], gcols)
    ig.write_tsv(o / "low_TE_genes.tsv", strat["low"], gcols)
    te_at = {(r["gene_id"], r["group"]): r["log2_te"] for r in rows}
    like = []
    for g in sorted(strat["host_like"]):
        r = strat["host_all"][g]
        like.append({**{k: r[k] for k in ("gene_id", "gene_name", "organism", "cai", "gc3", "gc", "cds_length")}, **{f"log2_te_{grp}": te_at[(g, grp)] for grp in ig.GROUPS}})
    ig.write_tsv(o / "host_virus_like_codon_usage.tsv", like, ["gene_id", "gene_name", "organism", "cai", "gc3", "gc", "cds_length"] + [f"log2_te_{g}" for g in ig.GROUPS])
    ig.write_tsv(o / "stratification_tests.tsv", strat["tests"], ["analysis", "group", "variable", "n_a", "n_b", "median_a", "median_b", "U", "p", "rank_biserial"])
    ig.write_tsv(o / "timecourse_codon_TE_analysis.tsv", tc, ["organism", "metric", "group", "n_all", "rho_all", "n_common", "rho_common", "ci_low_common", "ci_high_common", "p_common", "p_adj_bh_common", "rho_change"])
    ig.write_tsv(o / "integration_summary.tsv", summary, ["step", "item", "organism", "value", "note"])
    if not a.no_plots:
        _plots(rows, corr, tc, reg, o)
        cai_p = next((t["p"] for t in strat["tests"] if t["analysis"] == "viral_high_vs_low_TE_hpi8" and t["variable"] == "cai"), None)
        ig.plot_stratification_cai(
            [r["cai"] for r in strat["high"] if r["cai"] is not None],
            [r["cai"] for r in strat["low"] if r["cai"] is not None],
            cai_p,
            o / "stratification_cai_hpi8_hsv1.png",
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
