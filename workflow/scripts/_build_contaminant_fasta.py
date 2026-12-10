#!/usr/bin/env python3
"""Build the RIBOLD contaminant FASTA (rRNA, tRNA, snoRNA, snRNA, rDNA unit).

Regions come from one or more contaminant GTFs (exon rows; transcripts with
no exon rows fall back to their transcript row) plus host-GTF genes whose
gene_type is in --biotypes. Sequences are extracted strand-aware from the host
FASTA using its .fai index (built here if missing), duplicates are dropped and
the whole --rdna-contig from --rdna-fasta is appended last.

Pure Python on purpose: it runs in any container that has python3.
"""

from __future__ import annotations

import argparse
import gzip
import os
import re
import sys
from typing import NamedTuple

ATTR_RE = re.compile(r'(\S+) "([^"]*)"')
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


class Region(NamedTuple):
    chrom: str
    start: int  # 0-based, inclusive
    end: int  # 0-based, exclusive
    strand: str
    name: str


def _open(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def gtf_regions(gtf_path: str, biotypes: set[str] | None = None) -> list[Region]:
    """Return one region per exon; transcripts without exons use their transcript row."""
    exons: list[tuple[str, Region]] = []
    transcripts: list[tuple[str, Region]] = []
    with _open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] not in ("exon", "transcript"):
                continue
            attrs = dict(ATTR_RE.findall(f[8]))
            if biotypes is not None and attrs.get("gene_type") not in biotypes:
                continue
            chrom, start, end, strand = f[0], int(f[3]) - 1, int(f[4]), f[6]
            label = attrs.get("gene_name") or attrs.get("gene_id", "NA")
            region = Region(
                chrom,
                start,
                end,
                strand,
                f"{label}|{chrom}:{start + 1}-{end}({strand})",
            )
            tx_id = attrs.get("transcript_id", attrs.get("gene_id", ""))
            (exons if f[2] == "exon" else transcripts).append((tx_id, region))
    with_exons = {tx for tx, _ in exons}
    regions = [r for _, r in exons]
    regions += [r for tx, r in transcripts if tx not in with_exons]
    return regions


def dedupe(regions: list[Region]) -> list[Region]:
    seen: set[tuple[str, int, int, str]] = set()
    out = []
    for r in regions:
        key = (r.chrom, r.start, r.end, r.strand)
        if key not in seen:
            seen.add(key)
            out.append(r)
    return out


def check_contigs(regions: list[Region], contigs: set[str]) -> None:
    missing = sorted({r.chrom for r in regions} - contigs)
    if missing:
        raise ValueError(f"Contigs missing from host FASTA: {', '.join(missing)}")


def index_fasta(fasta: str) -> str:
    """Write a samtools-compatible .fai next to ``fasta`` and return its path."""
    fai_path = fasta + ".fai"
    rows = []
    name, length, offset, linebases, linewidth = None, 0, 0, 0, 0
    pos = 0
    with open(fasta, "rb") as fh:
        for raw in fh:
            if raw.startswith(b">"):
                if name is not None:
                    rows.append((name, length, offset, linebases, linewidth))
                name = raw[1:].split()[0].decode()
                length, linebases, linewidth = 0, 0, 0
                offset = pos + len(raw)
            else:
                seq = raw.rstrip(b"\r\n")
                if linebases == 0:
                    linebases, linewidth = len(seq), len(raw)
                length += len(seq)
            pos += len(raw)
    if name is not None:
        rows.append((name, length, offset, linebases, linewidth))
    with open(fai_path, "w") as out:
        for row in rows:
            out.write("\t".join(map(str, row)) + "\n")
    return fai_path


def read_fai(fasta: str) -> dict[str, tuple[int, int, int, int]]:
    fai_path = fasta + ".fai"
    if not os.path.exists(fai_path):
        index_fasta(fasta)
    fai = {}
    with open(fai_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            fai[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    return fai


def fetch(fasta: str, fai: dict, chrom: str, start: int, end: int, strand: str) -> str:
    length, offset, linebases, linewidth = fai[chrom]
    end = min(end, length)

    def byte(p: int) -> int:
        return offset + (p // linebases) * linewidth + p % linebases

    with open(fasta, "rb") as fh:
        fh.seek(byte(start))
        chunk = fh.read(byte(end) - byte(start))
    seq = chunk.replace(b"\n", b"").replace(b"\r", b"").decode().upper()
    return seq.translate(COMPLEMENT)[::-1] if strand == "-" else seq


def _write_record(out, name: str, seq: str, width: int = 60) -> None:
    out.write(f">{name}\n")
    for i in range(0, len(seq), width):
        out.write(seq[i : i + width] + "\n")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--host-fasta", required=True)
    p.add_argument(
        "--gtf", action="append", default=[], help="contaminant GTF (repeatable)"
    )
    p.add_argument("--host-gtf", default=None)
    p.add_argument(
        "--biotypes",
        default="",
        help="comma-separated gene_type values from --host-gtf",
    )
    p.add_argument("--rdna-fasta", required=True)
    p.add_argument("--rdna-contig", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    regions: list[Region] = []
    for gtf in args.gtf:
        regions += gtf_regions(gtf)
    biotypes = {b.strip() for b in args.biotypes.split(",") if b.strip()}
    if args.host_gtf and biotypes:
        regions += gtf_regions(args.host_gtf, biotypes=biotypes)
    regions = dedupe(regions)

    fai = read_fai(args.host_fasta)
    check_contigs(regions, set(fai))
    rdna_fai = read_fai(args.rdna_fasta)
    if args.rdna_contig not in rdna_fai:
        raise ValueError(
            f"rDNA contig {args.rdna_contig} not found in {args.rdna_fasta}"
        )

    with open(args.out, "w") as out:
        for r in regions:
            _write_record(
                out,
                r.name,
                fetch(args.host_fasta, fai, r.chrom, r.start, r.end, r.strand),
            )
        rlen = rdna_fai[args.rdna_contig][0]
        _write_record(
            out,
            args.rdna_contig,
            fetch(args.rdna_fasta, rdna_fai, args.rdna_contig, 0, rlen, "+"),
        )
    print(
        f"wrote {len(regions)} regions + {args.rdna_contig} to {args.out}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
