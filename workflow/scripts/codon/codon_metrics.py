#!/usr/bin/env python3
"""Codon counts, relative frequencies, RSCU, GC and GC3 per CDS."""
from __future__ import annotations

import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: AAS[i]
    for i, (a, b, c) in enumerate((x, y, z) for x in BASES for y in BASES for z in BASES)
}
SENSE = sorted(c for c, aa in CODON_TABLE.items() if aa != "*")
# Amino acids with a single codon (Met, Trp) are excluded from RSCU and CAI.
SYNONYMOUS: dict[str, list[str]] = defaultdict(list)
for _c in SENSE:
    SYNONYMOUS[CODON_TABLE[_c]].append(_c)
SCORABLE_AA = {aa for aa, cs in SYNONYMOUS.items() if len(cs) > 1}


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None and line:
                seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def count_codons(seq: str) -> Counter:
    """Count sense codons in frame; stop codons and non-ACGT codons are skipped."""
    seq = seq.upper()
    counts: Counter = Counter()
    for i in range(0, len(seq) - len(seq) % 3, 3):
        cod = seq[i : i + 3]
        if cod in CODON_TABLE and CODON_TABLE[cod] != "*":
            counts[cod] += 1
    return counts


def frequencies(counts: Counter) -> dict[str, float]:
    total = sum(counts.values())
    return {c: counts.get(c, 0) / total for c in SENSE} if total else {}


def rscu(counts: Counter) -> dict[str, float]:
    """RSCU = count / mean count of synonymous codons; Met, Trp, stops excluded.

    Amino acids that are absent from the sequence are omitted.
    """
    out: dict[str, float] = {}
    for aa in SCORABLE_AA:
        cods = SYNONYMOUS[aa]
        tot = sum(counts.get(c, 0) for c in cods)
        if tot:
            for c in cods:
                out[c] = counts.get(c, 0) * len(cods) / tot
    return out


def gc_gc3(seq: str) -> tuple[float, float]:
    """GC fraction and GC3 over the coding sequence, excluding a terminal stop codon."""
    seq = seq.upper()
    seq = seq[: len(seq) - len(seq) % 3]
    if seq[-3:] in ("TAA", "TAG", "TGA"):
        seq = seq[:-3]
    if not seq:
        return float("nan"), float("nan")
    gc = sum(b in "GC" for b in seq) / len(seq)
    third = seq[2::3]
    gc3 = sum(b in "GC" for b in third) / len(third)
    return gc, gc3


def fmt(x: float) -> str:
    return "NA" if x != x else f"{x:.6g}"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True, type=Path, help="cds_sequences.fasta")
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)
    a.outdir.mkdir(parents=True, exist_ok=True)
    seqs = read_fasta(a.fasta)
    with open(a.outdir / "gene_codon_counts.tsv", "w") as fc, open(
        a.outdir / "gene_codon_frequencies.tsv", "w"
    ) as ff, open(a.outdir / "gene_rscu.tsv", "w") as fr, open(
        a.outdir / "gene_gc_content.tsv", "w"
    ) as fg:
        for fh in (fc, ff, fr):
            fh.write("gene_id\t" + "\t".join(SENSE) + "\n")
        fg.write("gene_id\tlength\tgc\tgc3\n")
        for gid in sorted(seqs):
            cnt = count_codons(seqs[gid])
            fq, rs = frequencies(cnt), rscu(cnt)
            fc.write(gid + "\t" + "\t".join(str(cnt.get(c, 0)) for c in SENSE) + "\n")
            ff.write(gid + "\t" + "\t".join(fmt(fq.get(c, float("nan"))) for c in SENSE) + "\n")
            fr.write(gid + "\t" + "\t".join(fmt(rs.get(c, float("nan"))) for c in SENSE) + "\n")
            gc, gc3 = gc_gc3(seqs[gid])
            fg.write(f"{gid}\t{len(seqs[gid])}\t{fmt(gc)}\t{fmt(gc3)}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
