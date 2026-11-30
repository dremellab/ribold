#!/usr/bin/env python3
"""Codon occupancy from Ribo-seq P-sites on the genome BAM (Module B).

Each unique alignment on the CDS strand gives one P-site: the base `offset` aligned bases from
the read's 5' end, with the offset taken per footprint length from riboWaltz's psite_offsets.tsv.
The P-site is mapped to the Module A CDS of each gene it falls in (offset // 3 is the codon,
offset % 3 the reading frame). Codon counts use in-frame (frame 0) P-sites; all three frames
are written to gene_psite_frames.tsv for QC. The A-site codon is the one after the P-site codon.

Writes into --outdir:
  footprint_length_distribution.tsv  reads per length, the offset used, reads kept and in-frame share
  gene_psite_frames.tsv              per gene P-sites in the CDS by frame
  gene_codon_psite_counts.tsv        in-frame P-site counts per codon for genes above the threshold
  codon_occupancy.tsv                pooled relative occupancy per organism, site and codon
  run_summary.tsv                    counts for the run and the weak_periodicity flag
"""
from __future__ import annotations

import argparse
import bisect
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from cds_extract import parse_cds
from codon_metrics import CODON_TABLE, SCORABLE_AA, SENSE, STOP_CODONS, SYNONYMOUS, read_fasta

SITES = {"P": 0, "A": 1, "E": -1}  # codon shift of the site relative to the P-site codon
ALL_CODONS = SENSE + STOP_CODONS


# ------------------------------------------------------------------ P-site position


def read_offsets(path: Path, len_min: int, len_max: int) -> dict[int, int]:
    """Footprint length -> offset from the 5' end (riboWaltz corrected_offset_from_5)."""
    out: dict[int, int] = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            val = r.get("corrected_offset_from_5", "")
            if val in ("", "NA"):
                continue
            n = int(r["length"])
            if len_min <= n <= len_max:
                out[n] = int(float(val))
    return out


def segments(ref_start: int, cigar: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Reference blocks (0-based, end exclusive) that count towards the offset: M, D, = and X.

    N (splice junctions) are jumped over; insertions and clips are not on the reference.
    """
    pos = ref_start
    out: list[tuple[int, int]] = []
    for op, n in cigar:
        if op in (0, 2, 7, 8):
            out.append((pos, pos + n))
            pos += n
        elif op == 3:
            pos += n
    return out


def psite_position(ref_start: int, cigar: list[tuple[int, int]], reverse: bool, offset: int) -> int | None:
    """0-based reference position of the P-site, or None when the offset lies outside the read."""
    segs = segments(ref_start, cigar)
    left = offset
    if reverse:
        for s, e in reversed(segs):
            if left < e - s:
                return e - 1 - left
            left -= e - s
    else:
        for s, e in segs:
            if left < e - s:
                return s + left
            left -= e - s
    return None


# ------------------------------------------------------------------ CDS models


class CdsModel:
    """CDS of one gene as exon blocks in reading order, with the offset of each block."""

    def __init__(self, gene_id: str, chrom: str, strand: str, exons: list[tuple], skip: int):
        self.gene_id = gene_id
        self.chrom = chrom
        self.strand = strand
        ordered = sorted(exons, key=lambda e: e[1], reverse=(strand == "-"))
        self.blocks: list[tuple[int, int, int]] = []  # (start0, end0, offset of the block's first base)
        cum = 0
        for e in ordered:
            self.blocks.append((e[1] - 1, e[2], cum))
            cum += e[2] - e[1] + 1
        self.skip = skip
        self.length = cum - skip

    def offset(self, pos0: int) -> int | None:
        for s, e, cum in self.blocks:
            if s <= pos0 < e:
                off = cum + (pos0 - s if self.strand == "+" else e - 1 - pos0) - self.skip
                return off if 0 <= off < self.length else None
        return None


def _skip(exons: list[tuple]) -> int:
    strand = exons[0][3]
    first = max(exons, key=lambda e: e[1]) if strand == "-" else min(exons, key=lambda e: e[1])
    return int(first[4]) if first[4] in ("0", "1", "2") else 0


def build_models(gtfs: list[Path], seqs: dict[str, str]) -> tuple[dict[str, CdsModel], int]:
    """A model for every Module A CDS, using the first transcript whose length matches the CDS."""
    cds = {}
    for g in gtfs:
        cds.update(parse_cds(g))
    models: dict[str, CdsModel] = {}
    missing = 0
    for gid, seq in seqs.items():
        for tid in sorted(cds.get(gid, {})):
            exons = cds[gid][tid]
            m = CdsModel(gid, exons[0][0], exons[0][3], exons, _skip(exons))
            if m.length == len(seq):
                models[gid] = m
                break
        else:
            missing += 1
    return models, missing


class Index:
    """Exon blocks per chromosome and strand, searchable by position."""

    def __init__(self, models: dict[str, CdsModel]):
        by: dict[tuple[str, str], list[tuple[int, int, str]]] = defaultdict(list)
        for m in models.values():
            for s, e, _ in m.blocks:
                by[(m.chrom, m.strand)].append((s, e, m.gene_id))
        self.starts: dict = {}
        self.items: dict = {}
        self.cummax: dict = {}
        for key, lst in by.items():
            lst.sort()
            self.items[key] = lst
            self.starts[key] = [x[0] for x in lst]
            run, cm = -1, []
            for x in lst:
                run = max(run, x[1])
                cm.append(run)
            self.cummax[key] = cm

    def genes_at(self, chrom: str, strand: str, pos0: int) -> set[str]:
        key = (chrom, strand)
        if key not in self.items:
            return set()
        j = bisect.bisect_right(self.starts[key], pos0) - 1
        hits = set()
        cm, items = self.cummax[key], self.items[key]
        while j >= 0 and cm[j] > pos0:
            s, e, g = items[j]
            if s <= pos0 < e:
                hits.add(g)
            j -= 1
        return hits


# ------------------------------------------------------------------ counting


def count_psites(bam: Path, offsets: dict[int, int]) -> tuple[dict[int, Counter], Counter, Counter]:
    """P-site positions (chrom, strand, pos0) per footprint length from unique alignments, plus length tallies."""
    import pysam

    sites: dict[int, Counter] = defaultdict(Counter)
    seen: Counter = Counter()
    kept: Counter = Counter()
    with pysam.AlignmentFile(str(bam), "rb") as fh:
        for r in fh.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            if r.has_tag("NH") and r.get_tag("NH") != 1:
                continue
            n = r.query_length
            seen[n] += 1
            off = offsets.get(n)
            if off is None:
                continue
            pos = psite_position(r.reference_start, r.cigartuples, r.is_reverse, off)
            if pos is None:
                continue
            kept[n] += 1
            sites[n][(r.reference_name, "-" if r.is_reverse else "+", pos)] += 1
    return sites, seen, kept


def assign(sites: Counter, models: dict[str, CdsModel], index: Index):
    """Per gene: counts by frame, and in-frame counts per codon. Also the number of ambiguous P-sites."""
    frames: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0])
    codons: dict[str, np.ndarray] = {}
    ambiguous = 0
    for (chrom, strand, pos), n in sites.items():
        in_frame = []
        for gid in index.genes_at(chrom, strand, pos):
            m = models[gid]
            off = m.offset(pos)
            if off is None:
                continue
            frames[gid][off % 3] += n
            if off % 3 == 0:
                in_frame.append((gid, off // 3))
        for gid, c in in_frame:
            if gid not in codons:
                codons[gid] = np.zeros(models[gid].length // 3 + (models[gid].length % 3 > 0))
            codons[gid][c] += n
        if len(in_frame) > 1:
            ambiguous += n
    return frames, codons, ambiguous


def occupancy(
    seqs: dict[str, str],
    counts: dict[str, np.ndarray],
    genes: set[str],
    site: str,
    min_reads: int,
    excl_start: int,
    excl_end: int,
) -> dict[str, dict]:
    """Pooled occupancy per codon for ``genes``: mean relative density over all occurrences."""
    shift = SITES[site]
    dens_sum: Counter = Counter()
    n_occ: Counter = Counter()
    raw: Counter = Counter()
    for gid in genes:
        c = counts.get(gid)
        if c is None or c.sum() < min_reads:
            continue
        seq = seqs[gid]
        n = len(seq) // 3
        # count at codon j for the A site is the P-site count at j - 1 (E site: j + 1)
        s = np.zeros(n)
        for j in range(n):
            k = j - shift
            if 0 <= k < len(c):
                s[j] = c[k]
        lo, hi = excl_start, n - excl_end
        if hi - lo < 10:
            continue
        mean = s[lo:hi].mean()
        if mean == 0:
            continue
        for j in range(lo, hi):
            cod = seq[3 * j : 3 * j + 3]
            if cod in CODON_TABLE:
                dens_sum[cod] += s[j] / mean
                n_occ[cod] += 1
                raw[cod] += s[j]
    out: dict[str, dict] = {}
    for cod in ALL_CODONS:
        if n_occ[cod]:
            out[cod] = {"n_occurrences": n_occ[cod], "raw_count": raw[cod], "occupancy": dens_sum[cod] / n_occ[cod]}
    for aa in SCORABLE_AA:  # pause score: log2 of a codon's occupancy over its synonymous mean
        syn = [out[c]["occupancy"] for c in SYNONYMOUS[aa] if c in out]
        mean = sum(syn) / len(syn) if syn else 0
        for c in SYNONYMOUS[aa]:
            if c in out:
                out[c]["pause_score"] = math.log2(out[c]["occupancy"] / mean) if mean > 0 and out[c]["occupancy"] > 0 else None
    return out


# ------------------------------------------------------------------ output


def fmt(x) -> str:
    if x is None or (isinstance(x, float) and x != x):
        return "NA"
    return f"{x:.6g}" if isinstance(x, float) else str(x)


def frac(f: list[int]) -> float | None:
    """In-frame (frame 0) share of a [frame0, frame1, frame2] tally."""
    return f[0] / sum(f) if sum(f) else None


def write_rows(path: Path, header: list[str], rows: list[list]) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(x) for x in r) + "\n")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", required=True, type=Path, help="genome-aligned, coordinate-sorted BAM")
    ap.add_argument("--offsets", required=True, type=Path, help="riboWaltz <sample>.psite_offsets.tsv")
    ap.add_argument("--cds-dir", required=True, type=Path, help="Module A sequence_based dir (cds_sequences.fasta)")
    ap.add_argument("--gtf", required=True, nargs="+", type=Path, help="host and viral GTFs used for Module A")
    ap.add_argument("--virus-prefix", default="KT899744delRR_")
    ap.add_argument("--len-min", type=int, default=25)
    ap.add_argument("--len-max", type=int, default=35)
    ap.add_argument("--min-gene-reads", type=int, default=100)
    ap.add_argument("--excl-start", type=int, default=10, help="codons skipped after the start codon")
    ap.add_argument("--excl-end", type=int, default=5, help="codons skipped before the end")
    ap.add_argument("--min-frame0", type=float, default=0.6, help="in-frame share below which the sample is flagged weak_periodicity")
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)
    a.outdir.mkdir(parents=True, exist_ok=True)

    seqs = read_fasta(a.cds_dir / "cds_sequences.fasta")
    models, missing = build_models(a.gtf, seqs)
    seqs = {g: s for g, s in seqs.items() if g in models}
    index = Index(models)
    offsets = read_offsets(a.offsets, a.len_min, a.len_max)
    sites_by_len, seen, kept = count_psites(a.bam, offsets)
    frames: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0])
    codons: dict[str, np.ndarray] = {}
    ambiguous = 0
    len_frames: dict[int, list[int]] = {}
    for n in sorted(sites_by_len):  # one pass per length keeps the per-length frame tallies
        f_n, c_n, amb_n = assign(sites_by_len[n], models, index)
        ambiguous += amb_n
        len_frames[n] = [sum(f[i] for f in f_n.values()) for i in range(3)]
        for gid, f in f_n.items():
            for i in range(3):
                frames[gid][i] += f[i]
        for gid, c in c_n.items():
            codons[gid] = codons[gid] + c if gid in codons else c

    write_rows(
        a.outdir / "footprint_length_distribution.tsv",
        ["length", "offset_from_5", "n_reads", "n_psites_used", "n_cds_psites", "frame0_fraction"],
        [
            [n, offsets.get(n), seen[n], kept[n], sum(len_frames.get(n, [0])), frac(len_frames.get(n, [0, 0, 0]))]
            for n in sorted(seen)
            if a.len_min <= n <= a.len_max
        ],
    )
    organism = lambda g: "virus" if a.virus_prefix and g.startswith(a.virus_prefix) else "host"  # noqa: E731
    rows = []
    for gid in sorted(frames):
        f = frames[gid]
        tot = sum(f)
        rows.append([gid, organism(gid), tot, f[0], f[1], f[2], f[0] / tot if tot else None])
    write_rows(a.outdir / "gene_psite_frames.tsv", ["gene_id", "organism", "n_cds_psites", "frame0", "frame1", "frame2", "frame0_fraction"], rows)

    keep = sorted(g for g, c in codons.items() if c.sum() >= a.min_gene_reads)
    gc_rows = []
    for gid in keep:
        cnt: Counter = Counter()
        seq = seqs[gid]
        for j, v in enumerate(codons[gid]):
            cod = seq[3 * j : 3 * j + 3]
            if v and cod in CODON_TABLE:
                cnt[cod] += int(v)
        gc_rows.append([gid, organism(gid)] + [cnt.get(c, 0) for c in ALL_CODONS])
    write_rows(a.outdir / "gene_codon_psite_counts.tsv", ["gene_id", "organism"] + ALL_CODONS, gc_rows)

    occ_rows = []
    for org in ("host", "virus"):
        genes = {g for g in seqs if organism(g) == org}
        for site in SITES:
            res = occupancy(seqs, codons, genes, site, a.min_gene_reads, a.excl_start, a.excl_end)
            for cod in ALL_CODONS:
                if cod in res:
                    r = res[cod]
                    occ_rows.append([org, site, cod, CODON_TABLE[cod], r["n_occurrences"], r["raw_count"], r["occupancy"], r.get("pause_score")])
    write_rows(
        a.outdir / "codon_occupancy.tsv",
        ["organism", "site", "codon", "amino_acid", "n_occurrences", "raw_count", "occupancy", "pause_score"],
        occ_rows,
    )

    in_cds = sum(sum(f) for f in frames.values())
    frame0 = sum(f[0] for f in frames.values()) / in_cds if in_cds else None
    summary = [
        ["cds_models", len(models)],
        ["cds_without_matching_transcript", missing],
        ["unique_reads_considered", sum(seen.values())],
        ["psites_used", sum(kept.values())],
        ["psites_in_cds", in_cds],
        ["frame0_fraction_all_genes", frame0],
        ["weak_periodicity", None if frame0 is None else str(frame0 < a.min_frame0).upper()],
        ["ambiguous_frame0_psites", ambiguous],
        ["genes_above_min_reads", len(keep)],
        ["genes_above_min_reads_host", sum(1 for g in keep if organism(g) == "host")],
        ["genes_above_min_reads_virus", sum(1 for g in keep if organism(g) == "virus")],
    ]
    write_rows(a.outdir / "run_summary.tsv", ["metric", "value"], summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
