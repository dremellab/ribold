#!/usr/bin/env python3
"""Translation efficiency (TE) per gene and group from Ribo-seq and RNA-seq CDS counts.

Inputs are two CDS count matrices with the same layout (gene_id, then one
column per sample): RIBOLD's ribold_cds_counts.tsv (Ribo-seq) and HAROLD's
cds_counts_matrix.tsv (RNA-seq), counted against the same reference. Samples
are paired per group (groupName in each pipeline's samples.tsv).

For each matrix, counts are scaled to CPM per sample, using as library size
the CDS-assigned reads of all genes ("all") or of host genes only ("host").
Per group and gene: mean count, mean CPM, and TE = ribo mean CPM / RNA mean
CPM. TE is NA when either side's mean count is below --min-count. With
--reference-group, TE is also given relative to that group's TE.

Outputs: a long table (one row per gene and paired group), a wide TE matrix
(one column per paired group) and a log of the pairing.

Pure Python on purpose: it runs in any container that has python3.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

LIBSIZE_MODES = ("all", "host")


def read_matrix(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    """Return (samples, {gene_id: counts}) from a gene_id + samples count matrix."""
    with open(path) as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r and not r[0].startswith("#")]
    if not rows:
        raise ValueError(f"{path}: empty count matrix")
    header, body = rows[0], rows[1:]
    if header[0] not in ("gene_id", "Geneid"):
        raise ValueError(f"{path}: first column must be gene_id (found {header[0]!r})")
    samples = header[1:]
    counts: dict[str, list[float]] = {}
    for r in body:
        if len(r) != len(header):
            raise ValueError(f"{path}: row for {r[0]!r} has {len(r)} fields, expected {len(header)}")
        if r[0] in counts:
            raise ValueError(f"{path}: duplicate gene_id {r[0]!r}")
        counts[r[0]] = [float(x) for x in r[1:]]
    return samples, counts


def read_groups(path: Path) -> dict[str, str]:
    """Return {sampleName: groupName} from a RIBOLD or HAROLD samples.tsv."""
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = [c for c in ("sampleName", "groupName") if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"{path}: missing column(s) {', '.join(missing)}")
        return {
            row["sampleName"].strip(): row["groupName"].strip()
            for row in reader
            if (row.get("sampleName") or "").strip()
        }


def read_gene_ids(gtf: Path) -> set[str]:
    """Return the gene_ids in a GTF (any feature type)."""
    ids: set[str] = set()
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            i = line.find('gene_id "')
            if i >= 0:
                j = line.index('"', i + 9)
                ids.add(line[i + 9 : j])
    return ids


def read_gene_names(gtf: Path) -> dict[str, str]:
    """Return {gene_id: gene_name} from the gene rows of a GTF."""
    names: dict[str, str] = {}
    with open(gtf) as fh:
        for line in fh:
            if "\tgene\t" not in line or line.startswith("#"):
                continue
            attrs = line.rstrip("\n").split("\t")[8]
            gid = gname = None
            for kv in attrs.split(";"):
                kv = kv.strip()
                if kv.startswith("gene_id "):
                    gid = kv[8:].strip('"')
                elif kv.startswith("gene_name "):
                    gname = kv[10:].strip('"')
            if gid:
                names.setdefault(gid, gname or gid)
    return names


def cpm(counts: dict[str, list[float]], keep: set[str] | None) -> dict[str, list[float]]:
    """Scale counts to CPM; library size = column sums over ``keep`` (all genes if None)."""
    n = len(next(iter(counts.values())))
    libs = [0.0] * n
    for g, v in counts.items():
        if keep is None or g in keep:
            for i, x in enumerate(v):
                libs[i] += x
    zero = [i for i, s in enumerate(libs) if s <= 0]
    if zero:
        raise ValueError(f"library size is 0 for sample column(s) {zero}")
    return {g: [x * 1e6 / libs[i] for i, x in enumerate(v)] for g, v in counts.items()}


def group_means(values: dict[str, list[float]], idx: list[int]) -> dict[str, float]:
    return {g: sum(v[i] for i in idx) / len(idx) for g, v in values.items()}


def fmt(x: float | None, digits: int = 6) -> str:
    if x is None:
        return "NA"
    return f"{x:.{digits}g}"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ribo-counts", type=Path, required=True)
    ap.add_argument("--ribo-samples", type=Path, required=True)
    ap.add_argument("--rna-counts", type=Path, required=True)
    ap.add_argument("--rna-samples", type=Path, required=True)
    ap.add_argument("--gtf", type=Path, required=True, help="reference GTF, for gene names")
    ap.add_argument(
        "--extra",
        nargs=2,
        action="append",
        default=[],
        metavar=("NAME", "GTF"),
        help="additive/virus genome and its GTF; genes in no --extra GTF are host",
    )
    ap.add_argument("--host", default="host", help="genome label for host genes")
    ap.add_argument("--library-size", choices=LIBSIZE_MODES, default="all")
    ap.add_argument("--min-count", type=float, default=10.0)
    ap.add_argument("--reference-group", default="")
    ap.add_argument("--output", type=Path, required=True, help="long table")
    ap.add_argument("--matrix-output", type=Path, required=True, help="wide TE matrix")
    ap.add_argument("--log-output", type=Path, required=True)
    a = ap.parse_args(argv)

    log: list[str] = []

    ribo_samples, ribo = read_matrix(a.ribo_counts)
    rna_samples, rna = read_matrix(a.rna_counts)
    ribo_groups = read_groups(a.ribo_samples)
    rna_groups = read_groups(a.rna_samples)
    for label, cols, groups, path in (
        ("Ribo-seq", ribo_samples, ribo_groups, a.ribo_samples),
        ("RNA-seq", rna_samples, rna_groups, a.rna_samples),
    ):
        missing = [s for s in cols if s not in groups]
        if missing:
            raise ValueError(f"{label} samples not in {path}: {', '.join(missing)}")

    shared = set(ribo) & set(rna)
    if not shared:
        raise ValueError(
            "the Ribo-seq and RNA-seq matrices share no gene_id; were they counted "
            "against the same reference and annotation?"
        )
    only_ribo, only_rna = len(set(ribo) - shared), len(set(rna) - shared)
    log.append(f"genes: Ribo-seq {len(ribo)}, RNA-seq {len(rna)}, shared {len(shared)}")
    if only_ribo or only_rna:
        log.append(
            f"WARNING: {only_ribo} gene(s) only in Ribo-seq and {only_rna} only in RNA-seq; "
            "the two runs may use different references or annotations. Only shared genes are reported."
        )

    genome = {}
    for name, gtf in a.extra:
        for g in read_gene_ids(Path(gtf)):
            genome[g] = name
    names = read_gene_names(a.gtf)

    keep = None
    if a.library_size == "host":
        keep = {g for g in shared if g not in genome}
    ribo_cpm = cpm(ribo, keep if keep is None else keep & set(ribo))
    rna_cpm = cpm(rna, keep if keep is None else keep & set(rna))

    def idx_by_group(cols: list[str], groups: dict[str, str]) -> dict[str, list[int]]:
        out: dict[str, list[int]] = {}
        for i, s in enumerate(cols):
            out.setdefault(groups[s], []).append(i)
        return out

    rg, ng = idx_by_group(ribo_samples, ribo_groups), idx_by_group(rna_samples, rna_groups)
    paired = [g for g in rg if g in ng]
    log.append("paired groups: " + (", ".join(f"{g} (Ribo-seq n={len(rg[g])}, RNA-seq n={len(ng[g])})" for g in paired) or "none"))
    if [g for g in rg if g not in ng]:
        log.append("Ribo-seq groups without RNA-seq (skipped): " + ", ".join(g for g in rg if g not in ng))
    if [g for g in ng if g not in rg]:
        log.append("RNA-seq groups without Ribo-seq (skipped): " + ", ".join(g for g in ng if g not in rg))
    if not paired:
        raise ValueError("no groupName is shared between the Ribo-seq and RNA-seq sample sheets")
    ref = a.reference_group
    if ref and ref not in paired:
        raise ValueError(f"reference group {ref!r} is not a paired group ({', '.join(paired)})")
    log.append(f"library size: {a.library_size}; min mean count: {a.min_count:g}; reference group: {ref or 'none'}")

    genes = [g for g in ribo if g in shared]  # Ribo-seq matrix order
    te: dict[str, dict[str, float | None]] = {g: {} for g in genes}
    stats = {}
    for grp in paired:
        rc, rcp = group_means(ribo, rg[grp]), group_means(ribo_cpm, rg[grp])
        nc, ncp = group_means(rna, ng[grp]), group_means(rna_cpm, ng[grp])
        stats[grp] = (rc, rcp, nc, ncp)
        n_ok = 0
        for g in genes:
            ok = rc[g] >= a.min_count and nc[g] >= a.min_count and ncp[g] > 0
            te[g][grp] = rcp[g] / ncp[g] if ok else None
            n_ok += ok
        log.append(f"{grp}: TE computed for {n_ok} of {len(genes)} genes")

    a.output.parent.mkdir(parents=True, exist_ok=True)
    with open(a.output, "w") as fh:
        cols = [
            "gene_id", "gene_name", "genome", "group",
            "ribo_mean_count", "rna_mean_count", "ribo_mean_cpm", "rna_mean_cpm",
            "te", "log2_te", "te_rel_ref", "log2_te_rel_ref",
        ]
        fh.write("\t".join(cols) + "\n")
        for g in genes:
            base = [g, names.get(g, g), genome.get(g, a.host)]
            for grp in paired:
                rc, rcp, nc, ncp = stats[grp]
                t = te[g][grp]
                rel = None
                if ref and t is not None and te[g][ref]:
                    rel = t / te[g][ref]
                fh.write("\t".join(base + [
                    grp, fmt(rc[g]), fmt(nc[g]), fmt(rcp[g]), fmt(ncp[g]),
                    fmt(t), fmt(math.log2(t) if t else None),
                    fmt(rel), fmt(math.log2(rel) if rel else None),
                ]) + "\n")

    with open(a.matrix_output, "w") as fh:
        fh.write("\t".join(["gene_id", "gene_name", "genome"] + [f"te_{grp}" for grp in paired]) + "\n")
        for g in genes:
            fh.write("\t".join([g, names.get(g, g), genome.get(g, a.host)] + [fmt(te[g][grp]) for grp in paired]) + "\n")

    with open(a.log_output, "w") as fh:
        fh.write("\n".join(log) + "\n")
    print("\n".join(log), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
