#!/usr/bin/env python3
"""Expression-weighted codon demand and a supply-demand comparison (Module C, C5 and C6).

Demand: for each group and codon, the sum over genes of the codon's count in the CDS times the
gene's abundance, either RNA-seq CPM (RNA-weighted) or Ribo-seq CPM (ribosome-weighted, a proxy
for codon flux, not a measured synthesis rate). Computed for host genes, viral genes and both.

Supply: no tRNA measurements are used here. The default supply proxy is the host codon demand of
the reference group (RNA-weighted, host genes), on the idea that the host tRNA pool matches what
the host uses when uninfected. A table with columns codon and supply (--supply) replaces it, for
example a tRNA gene copy number or tRNA-seq summary. The ratios compare how much of the codon
demand each group puts on each codon with that supply, so they are exploratory and say nothing
about charged tRNA levels.

Inputs: integration/gene_codon_TE_matrix.tsv (gene, organism, group, rna_mean_cpm, ribo_mean_cpm),
sequence_based/gene_codon_counts.tsv and, for the occupancy link,
occupancy/aggregate/occupancy_by_sample.tsv.

Writes into --outdir:
  rna_weighted_codon_demand.tsv    group, organism, codon: demand and its share of the organism's demand
  ribo_weighted_codon_demand.tsv   the same weighted by Ribo-seq CPM
  host_virus_codon_demand.tsv      per group and codon: viral share of the demand, RNA and Ribo weighted, and per-group totals
  codon_supply_demand_ratios.tsv   supply, demand shares, ratios and synonymous shift per group and codon
  demand_occupancy_correlations.tsv  Spearman of the ratios with A-site occupancy and pause score
  weighted_sequence_metrics.tsv    per group and organism: mean CAI, GC3 and GC over genes, unweighted and weighted by RNA and Ribo-seq CPM
  viral_share_of_demand.png, supply_vs_demand.png, ratio_vs_pause_score.png, weighted_cai_gc3.png
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

from codon_metrics import CODON_TABLE, SENSE, SYNONYMOUS
from codon_occupancy_aggregate import num, read_tsv, write_rows

ORGS = ("host", "virus", "combined")
WEIGHTS = (("rna", "rna_mean_cpm"), ("ribo", "ribo_mean_cpm"))


def org_name(x: str) -> str:
    return "host" if x == "host" else "virus"


def demand(te_file: Path, counts_file: Path):
    """demand[(weight, group, organism)][codon] = sum of codon count x CPM; gene_count tallies genes used."""
    counts = {}
    with open(counts_file, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            counts[r["gene_id"]] = {c: int(r[c] or 0) for c in SENSE}
    dem: dict[tuple, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    for r in read_tsv(te_file):
        c = counts.get(r["gene_id"])
        if c is None:
            continue
        org = org_name(r["organism"])
        for w, col in WEIGHTS:
            v = num(r[col])
            if not v:
                continue
            for cod, k in c.items():
                if k:
                    dem[(w, r["group"], org)][cod] += k * v
                    dem[(w, r["group"], "combined")][cod] += k * v
    return dem


METRICS = ("cai", "gc3", "gc")


def weighted_metrics(te_file: Path):
    """Per (group, organism, metric): gene count, unweighted mean and CPM-weighted means.

    Every gene in the TE matrix is used (all viral ORFs). A gene enters a weighted mean only when
    its CPM is above 0; the weighted means answer what the cell is translating, the unweighted
    mean treats every ORF alike.
    """
    acc = defaultdict(lambda: {"n": 0, "sum": 0.0, "rna": [0.0, 0.0, 0], "ribo": [0.0, 0.0, 0]})
    for r in read_tsv(te_file):
        org = org_name(r["organism"])
        for m in METRICS:
            x = num(r[m])
            if x is None:
                continue
            a = acc[(r["group"], org, m)]
            a["n"] += 1
            a["sum"] += x
            for w, col in WEIGHTS:
                v = num(r[col])
                if v and v > 0:
                    a[w][0] += v * x
                    a[w][1] += v
                    a[w][2] += 1
    rows = []
    for (g, org, m), a in acc.items():
        rows.append(
            [g, org, m, a["n"], a["sum"] / a["n"]]
            + [x for w in ("rna", "ribo") for x in (a[w][2], a[w][0] / a[w][1] if a[w][1] else None)]
        )
    return rows


def shares(d: dict[str, float]) -> dict[str, float]:
    tot = sum(d.get(c, 0.0) for c in SENSE)
    return {c: (d.get(c, 0.0) / tot if tot else 0.0) for c in SENSE}


def synonymous_share(s: dict[str, float]) -> dict[str, float | None]:
    out = {}
    for aa, cods in SYNONYMOUS.items():
        t = sum(s.get(c, 0.0) for c in cods)
        for c in cods:
            out[c] = s.get(c, 0.0) / t if t else None
    return out


def log2r(a: float | None, b: float | None) -> float | None:
    return math.log2(a / b) if a and b and a > 0 and b > 0 else None


def supply_table(dem, reference: str, path: Path | None) -> dict[str, float]:
    if path:
        s = {r["codon"]: num(r["supply"]) for r in read_tsv(path)}
        tot = sum(v for v in s.values() if v)
        return {c: (s.get(c) or 0.0) / tot for c in SENSE}
    return shares(dem[("rna", reference, "host")])


def ratios(dem, supply: dict[str, float], groups: list[str]):
    sup_syn = synonymous_share(supply)
    rows = []
    for g in groups:
        sh = {w: shares(dem[(w, g, "combined")]) for w in ("rna", "ribo")}
        syn = {w: synonymous_share(sh[w]) for w in sh}
        for c in sorted(SENSE):
            row = [g, c, CODON_TABLE[c], supply[c]]
            for w in ("rna", "ribo"):
                row += [sh[w][c], log2r(sh[w][c], supply[c]), log2r(syn[w][c], sup_syn[c])]
            rows.append(row)
    return rows


def spearman(x, y):
    if len(x) < 8:
        return None, None
    from scipy.stats import spearmanr

    r = spearmanr(x, y)
    return (None, None) if r.correlation != r.correlation else (float(r.correlation), float(r.pvalue))


def occupancy_link(by_sample: Path, ratio_rows, groups):
    """Spearman of the log2 demand/supply ratio and the synonymous shift with host and viral A-site values."""
    hdr = ["group", "ratio", "weight", "organism", "occupancy_metric", "n_codons", "spearman", "p_value"]
    occ = defaultdict(lambda: defaultdict(list))  # (group, org, metric) -> codon -> values over replicates
    for r in read_tsv(by_sample):
        if r["site"] != "A":
            continue
        for m in ("occupancy", "pause_score"):
            v = num(r[m])
            if v is not None:
                occ[(r["group"], r["organism"], m)][r["codon"]].append(v)
    out = []
    for g in groups:
        rows = [r for r in ratio_rows if r[0] == g]
        for ri, (w, ratio) in zip((5, 6, 8, 9), (("rna", "ratio"), ("rna", "synonymous_shift"), ("ribo", "ratio"), ("ribo", "synonymous_shift"))):
            for org in ("host", "virus"):
                for m in ("occupancy", "pause_score"):
                    d = occ.get((g, org, m), {})
                    pts = [(r[ri], sum(d[r[1]]) / len(d[r[1]])) for r in rows if r[ri] is not None and r[1] in d]
                    rho, p = spearman([a for a, _ in pts], [b for _, b in pts])
                    out.append([g, ratio, w, org, m, len(pts), rho, p])
    return hdr, out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--te-matrix", required=True, type=Path)
    ap.add_argument("--counts", required=True, type=Path, help="sequence_based/gene_codon_counts.tsv")
    ap.add_argument("--by-sample", required=True, type=Path, help="occupancy/aggregate/occupancy_by_sample.tsv")
    ap.add_argument("--supply", type=Path, help="optional TSV with codon and supply columns; default is the host demand of the reference group")
    ap.add_argument("--reference-group", default="mock")
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)
    a.outdir.mkdir(parents=True, exist_ok=True)

    dem = demand(a.te_matrix, a.counts)
    groups = sorted({g for (_, g, _) in dem}, key=lambda g: (g != a.reference_group, g))
    if a.reference_group not in groups:
        raise SystemExit(f"reference group {a.reference_group!r} has no expression in the TE matrix")

    for w, _ in WEIGHTS:
        rows = []
        for g in groups:
            for org in ORGS:
                d = dem.get((w, g, org))
                if not d:
                    continue
                sh = shares(d)
                rows += [[g, org, c, CODON_TABLE[c], d.get(c, 0.0), sh[c]] for c in sorted(SENSE)]
        write_rows(a.outdir / f"{w}_weighted_codon_demand.tsv", ["group", "organism", "codon", "amino_acid", "demand", "share"], rows)

    hv = []
    for g in groups:
        tot = {w: {o: sum(dem.get((w, g, o), {}).values()) for o in ORGS} for w, _ in WEIGHTS}
        for c in sorted(SENSE):
            row = [g, c, CODON_TABLE[c]]
            for w, _ in WEIGHTS:
                t = dem.get((w, g, "combined"), {}).get(c, 0.0)
                row.append(dem.get((w, g, "virus"), {}).get(c, 0.0) / t if t else None)
            row += [tot["rna"]["virus"] / tot["rna"]["combined"] if tot["rna"]["combined"] else None, tot["ribo"]["virus"] / tot["ribo"]["combined"] if tot["ribo"]["combined"] else None]
            hv.append(row)
    write_rows(
        a.outdir / "host_virus_codon_demand.tsv",
        ["group", "codon", "amino_acid", "viral_share_rna", "viral_share_ribo", "group_viral_share_rna", "group_viral_share_ribo"],
        hv,
    )

    supply = supply_table(dem, a.reference_group, a.supply)
    rr = ratios(dem, supply, groups)
    write_rows(
        a.outdir / "codon_supply_demand_ratios.tsv",
        ["group", "codon", "amino_acid", "supply_share", "rna_demand_share", "log2_ratio_rna", "synonymous_shift_rna", "ribo_demand_share", "log2_ratio_ribo", "synonymous_shift_ribo"],
        rr,
    )
    hdr, link = occupancy_link(a.by_sample, rr, groups)
    write_rows(a.outdir / "demand_occupancy_correlations.tsv", hdr, link)
    wm = weighted_metrics(a.te_matrix)
    order = {g: i for i, g in enumerate(groups)}
    wm.sort(key=lambda r: (order.get(r[0], 99), r[1], METRICS.index(r[2])))
    write_rows(
        a.outdir / "weighted_sequence_metrics.tsv",
        ["group", "organism", "metric", "n_genes", "mean_unweighted", "n_expressed_rna", "mean_rna_weighted", "n_expressed_ribo", "mean_ribo_weighted"],
        wm,
    )
    weighted_plot(wm, groups, a.outdir)
    plots(hv, rr, supply, a.by_sample, groups, a.reference_group, a.outdir)
    return 0


def weighted_plot(wm, groups, outdir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.2))
    val = {(r[0], r[1], r[2]): r for r in wm}
    for ax, m in zip(axes, ("cai", "gc3")):
        for org, col in (("host", "#4C78A8"), ("virus", "#E45756")):
            for idx, ls, lab in ((6, "-", "RNA-weighted"), (8, "--", "Ribo-weighted")):
                xs = [g for g in groups if val.get((g, org, m)) and val[(g, org, m)][idx] is not None]
                ax.plot(xs, [val[(g, org, m)][idx] for g in xs], "o" + ls, color=col, ms=4, label=f"{org} {lab}")
        ax.set_ylabel(f"mean {m.upper()}")
    axes[0].legend(frameon=False, fontsize=6)
    fig.tight_layout()
    fig.savefig(outdir / "weighted_cai_gc3.png", dpi=150)
    plt.close(fig)


def plots(hv, rr, supply, by_sample: Path, groups, reference, outdir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    tot = {r[0]: (r[5], r[6]) for r in hv}
    ax.plot(groups, [tot[g][0] for g in groups], "o-", color="#4C78A8", label="RNA-weighted")
    ax.plot(groups, [tot[g][1] for g in groups], "o-", color="#E45756", label="Ribo-weighted")
    ax.set_ylabel("viral share of codon demand")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(outdir / "viral_share_of_demand.png", dpi=150)
    plt.close(fig)

    last = [g for g in groups if g != reference][-1:]
    if last:
        g = last[0]
        d = [r for r in rr if r[0] == g]
        fig, ax = plt.subplots(figsize=(4.2, 4))
        ax.scatter([r[3] for r in d], [r[4] for r in d], s=10, color="#4C78A8")
        lim = [min(min(r[3], r[4]) for r in d if r[3] and r[4]) * 0.8, max(max(r[3], r[4]) for r in d) * 1.2]
        ax.plot(lim, lim, color="grey", lw=0.8)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("supply proxy (share)")
        ax.set_ylabel(f"RNA-weighted demand share, {g}")
        fig.tight_layout()
        fig.savefig(outdir / "supply_vs_demand.png", dpi=150)
        plt.close(fig)
        pause = defaultdict(list)
        for r in read_tsv(by_sample):
            if r["group"] == g and r["organism"] == "virus" and r["site"] == "A" and num(r["pause_score"]) is not None:
                pause[r["codon"]].append(num(r["pause_score"]))
        pts = [(r[6], sum(pause[r[1]]) / len(pause[r[1]])) for r in d if r[6] is not None and r[1] in pause]
        if pts:
            fig, ax = plt.subplots(figsize=(4.2, 4))
            ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=10, color="#E45756")
            ax.set_xlabel(f"synonymous shift of RNA-weighted demand vs supply, {g}")
            ax.set_ylabel(f"viral A-site pause score, {g}")
            fig.tight_layout()
            fig.savefig(outdir / "ratio_vs_pause_score.png", dpi=150)
            plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
