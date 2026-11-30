#!/usr/bin/env python3
"""Join the per-sample codon occupancy tables and compare groups within replicate (Module B).

Replicates are not pooled: the samples of a time course showed replicate differences as large
as the group differences. Each group is compared with the reference group of the SAME replicate
(log2 occupancy ratio), and the replicates are then summarised side by side.

Reads <occupancy-dir>/<sample>/{codon_occupancy,run_summary}.tsv and the manifest (sampleName,
groupName). The replicate is the number in a `_rep<N>` name suffix, else the rank of the sample
within its group.

Writes into --outdir:
  occupancy_by_sample.tsv       every sample, organism, site and codon, with the sample's weak_periodicity flag
  occupancy_vs_reference.tsv    log2 occupancy ratio to the reference group, per replicate, and the replicate summary
  replicate_concordance.tsv     per group, organism and site: Spearman of occupancy between two replicates
  a_site_replicate_scatter.png  A-site occupancy of replicate 1 vs 2 per group (host)
  a_site_log2fc_heatmap.png     A-site log2 ratio to the reference group, host codons by amino acid
"""
from __future__ import annotations

import argparse
import csv
import itertools
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

SITES = ("A", "P", "E")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(x: str) -> float | None:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


def fmt(x) -> str:
    if x is None or (isinstance(x, float) and x != x):
        return "NA"
    return f"{x:.6g}" if isinstance(x, float) else str(x)


def write_rows(path: Path, header: list[str], rows: list[list]) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(x) for x in r) + "\n")


def replicates(manifest: list[tuple[str, str]]) -> dict[str, str]:
    """sample -> replicate label: the `_rep<N>` suffix, else the rank within the group."""
    rank: dict[str, int] = defaultdict(int)
    out = {}
    for sample, group in manifest:
        rank[group] += 1
        m = re.search(r"_rep(\d+)$", sample)
        out[sample] = m.group(1) if m else str(rank[group])
    return out


def spearman(x: list[float], y: list[float]) -> float | None:
    if len(x) < 3:
        return None
    from scipy.stats import spearmanr

    r = spearmanr(x, y).correlation
    return None if r != r else float(r)


def load(occ_dir: Path, manifest: list[tuple[str, str]]):
    """rows per sample plus the weak_periodicity flag; samples with no output folder are skipped."""
    reps = replicates(manifest)
    data, weak = {}, {}
    for sample, group in manifest:
        f = occ_dir / sample / "codon_occupancy.tsv"
        if not f.exists():
            print(f"warning: no occupancy table for {sample}", file=sys.stderr)
            continue
        summ = {r["metric"]: r["value"] for r in read_tsv(occ_dir / sample / "run_summary.tsv")}
        weak[sample] = summ.get("weak_periodicity", "NA")
        data[sample] = (group, reps[sample], read_tsv(f))
    return data, weak


def vs_reference(data, reference: str):
    """per replicate log2(group occupancy / reference occupancy) for each organism, site, codon."""
    occ = {}  # (group, rep, org, site, codon) -> occupancy
    meta = {}
    for sample, (group, rep, rows) in data.items():
        for r in rows:
            o = num(r["occupancy"])
            if o is None or o <= 0:
                continue
            occ[(group, rep, r["organism"], r["site"], r["codon"])] = o
            meta[r["codon"]] = r["amino_acid"]
    reps = sorted({k[1] for k in occ})
    groups = sorted({k[0] for k in occ} - {reference})
    keys = sorted({(k[2], k[3], k[4]) for k in occ})
    rows = []
    for g in groups:
        for org, site, cod in keys:
            lfc = {}
            for rep in reps:
                a, b = occ.get((g, rep, org, site, cod)), occ.get((reference, rep, org, site, cod))
                if a and b:
                    lfc[rep] = math.log2(a / b)
            if not lfc:
                continue
            vals = list(lfc.values())
            same = len(vals) > 1 and (all(v > 0 for v in vals) or all(v < 0 for v in vals))
            rows.append([g, org, site, cod, meta[cod]] + [lfc.get(r) for r in reps] + [len(vals), sum(vals) / len(vals), same if len(vals) > 1 else None])
    return rows, reps, groups, meta


def concordance(data):
    by = defaultdict(dict)  # (group, org, site) -> rep -> {codon: occupancy}
    for sample, (group, rep, rows) in data.items():
        for r in rows:
            o = num(r["occupancy"])
            if o is not None:
                by[(group, r["organism"], r["site"])].setdefault(rep, {})[r["codon"]] = o
    out = []
    for (group, org, site), reps in sorted(by.items()):
        for r1, r2 in itertools.combinations(sorted(reps), 2):
            common = sorted(set(reps[r1]) & set(reps[r2]))
            out.append([group, org, site, r1, r2, len(common), spearman([reps[r1][c] for c in common], [reps[r2][c] for c in common])])
    return out


def plots(data, vs_rows, reps, groups, meta, outdir: Path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    host = {}  # (group, rep) -> {codon: A-site occupancy}
    for sample, (group, rep, rows) in data.items():
        host[(group, rep)] = {r["codon"]: num(r["occupancy"]) for r in rows if r["organism"] == "host" and r["site"] == "A" and num(r["occupancy"])}
    allg = sorted({g for g, _ in host})
    if len(reps) >= 2 and allg:
        r1, r2 = reps[0], reps[1]
        fig, axes = plt.subplots(1, len(allg), figsize=(2.6 * len(allg), 2.8), squeeze=False, sharex=True, sharey=True)
        for ax, g in zip(axes[0], allg):
            a, b = host.get((g, r1), {}), host.get((g, r2), {})
            c = sorted(set(a) & set(b))
            ax.scatter([a[k] for k in c], [b[k] for k in c], s=6, color="#4C78A8")
            ax.set_title(g, fontsize=9)
            ax.set_xlabel(f"replicate {r1}")
        axes[0][0].set_ylabel(f"replicate {r2}")
        fig.suptitle("Host A-site occupancy, replicate vs replicate", fontsize=10)
        fig.tight_layout()
        fig.savefig(outdir / "a_site_replicate_scatter.png", dpi=150)
        plt.close(fig)
    sel = [r for r in vs_rows if r[1] == "host" and r[2] == "A"]
    if sel and groups:
        codons = sorted({r[3] for r in sel}, key=lambda c: (meta[c], c))
        mat = np.full((len(codons), len(groups)), np.nan)
        ci = {c: i for i, c in enumerate(codons)}
        gi = {g: i for i, g in enumerate(groups)}
        for r in sel:
            mat[ci[r[3]], gi[r[0]]] = r[5 + len(reps) + 1]
        lim = np.nanmax(np.abs(mat)) or 1
        fig, ax = plt.subplots(figsize=(1.0 + 0.9 * len(groups), 0.16 * len(codons) + 1.5))
        im = ax.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
        ax.set_xticks(range(len(groups)), groups)
        ax.set_yticks(range(len(codons)), [f"{meta[c]} {c}" for c in codons], fontsize=5)
        fig.colorbar(im, ax=ax, label="mean log2 ratio to reference (A site)")
        fig.tight_layout()
        fig.savefig(outdir / "a_site_log2fc_heatmap.png", dpi=150)
        plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--occupancy-dir", required=True, type=Path)
    ap.add_argument("--manifest", required=True, type=Path, help="samples.tsv with sampleName and groupName")
    ap.add_argument("--reference-group", default="mock")
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)
    a.outdir.mkdir(parents=True, exist_ok=True)
    manifest = [(r["sampleName"].strip(), r["groupName"].strip()) for r in read_tsv(a.manifest)]
    data, weak = load(a.occupancy_dir, manifest)

    write_rows(
        a.outdir / "occupancy_by_sample.tsv",
        ["sample", "group", "replicate", "weak_periodicity", "organism", "site", "codon", "amino_acid", "n_occurrences", "raw_count", "occupancy", "pause_score"],
        [
            [s, g, rep, weak[s], r["organism"], r["site"], r["codon"], r["amino_acid"], r["n_occurrences"], r["raw_count"], r["occupancy"], r["pause_score"]]
            for s, (g, rep, rows) in data.items()
            for r in rows
        ],
    )
    vs_rows, reps, groups, meta = vs_reference(data, a.reference_group)
    write_rows(
        a.outdir / "occupancy_vs_reference.tsv",
        ["group", "organism", "site", "codon", "amino_acid"] + [f"log2_ratio_rep{r}" for r in reps] + ["n_replicates", "mean_log2_ratio", "same_direction"],
        vs_rows,
    )
    write_rows(
        a.outdir / "replicate_concordance.tsv",
        ["group", "organism", "site", "replicate_1", "replicate_2", "n_codons", "spearman"],
        concordance(data),
    )
    if vs_rows:
        plots(data, vs_rows, reps, groups, meta, a.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
