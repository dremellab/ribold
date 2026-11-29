#!/usr/bin/env python3
"""Extract the longest CDS per gene from a GTF and FASTA.

Writes cds_sequences.fasta (valid CDSs only) and cds_validation.tsv (CDSs
that fail the reading-frame checks, which are excluded).
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
STOPS = {"TAA", "TAG", "TGA"}
ATTR = re.compile(r'(\w+)\s+"([^"]*)"')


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


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def parse_cds(gtf: Path) -> dict[str, dict[str, list[tuple]]]:
    """Return {gene_id: {transcript_id: [(chrom, start, end, strand, phase), ...]}}.

phase is GTF column 8 as a string ("0", "1", "2" or ".").
"""
    genes: dict[str, dict[str, list[tuple]]] = {}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            attrs = dict(ATTR.findall(f[8]))
            gid = attrs.get("gene_id")
            if gid is None:
                continue
            # keep protein-coding transcripts only (Ensembl: transcript_type,
            # master viral GTF: transcript_biotype)
            biotype = attrs.get("transcript_type", attrs.get("transcript_biotype"))
            if biotype is not None and biotype != "protein_coding":
                continue
            if attrs.get("gene_biotype") in ("noncoding", "miRNA"):
                continue
            tid = attrs.get("transcript_id", gid)
            genes.setdefault(gid, {}).setdefault(tid, []).append(
                (f[0], int(f[3]), int(f[4]), f[6], f[7])
            )
    return genes


def assemble(exons: list[tuple], genome: dict[str, str]) -> str:
    """Concatenate CDS segments in transcript reading order.

    Segments are (chrom, start, end, strand[, phase]). The first segment in
    reading order (lowest start on +, highest start on -) has its GTF phase
    (bases to skip at its start) removed; later phases are implied by the
    preceding lengths. A phase of ".", missing, or unparsable is treated as 0.
    """
    strand = exons[0][3]
    ordered = sorted(exons, key=lambda e: e[1])
    missing = {e[0] for e in ordered if e[0] not in genome}
    if missing:
        raise ValueError(f"contig(s) in the GTF but not in the FASTA: {sorted(missing)}")
    seq = "".join(genome[e[0]][e[1] - 1 : e[2]] for e in ordered)
    if strand == "-":
        seq = revcomp(seq)
        first = ordered[-1]
    else:
        first = ordered[0]
    phase = first[4] if len(first) > 4 else "0"
    skip = int(phase) if phase in ("0", "1", "2") else 0
    return seq[skip:]


def validate_cds(seq: str) -> list[str]:
    """Return a list of problems; an empty list means the CDS is valid.

    A single terminal stop codon is allowed; internal stops are not.
    """
    problems = []
    if len(seq) % 3:
        problems.append("length_not_multiple_of_3")
    codons = [seq[i : i + 3] for i in range(0, len(seq) - len(seq) % 3, 3)]
    inner = codons if len(seq) % 3 else codons[:-1]
    if any(c in STOPS for c in inner):
        problems.append("internal_stop")
    if not codons:
        problems.append("empty")
    return problems


def extract_cds(fasta: Path, gtf: Path) -> dict[str, dict]:
    """Longest CDS per gene (all genes, valid or not), keyed by gene ID."""
    genome = read_fasta(fasta)
    return extract_from_genome(genome, gtf)


def extract_from_genome(genome: dict[str, str], gtf: Path) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for gid, txs in parse_cds(gtf).items():
        best = None
        for tid in sorted(txs):
            seq = assemble(txs[tid], genome)
            # longest CDS; a valid CDS is preferred over a longer invalid one
            key = (not validate_cds(seq), len(seq))
            if best is None or key > best["key"]:
                best = {"transcript_id": tid, "seq": seq, "key": key}
        out[gid] = best
    return out


def write_outputs(cds: dict[str, dict], outdir: Path) -> int:
    """Write cds_sequences.fasta and cds_validation.tsv; return valid count."""
    outdir.mkdir(parents=True, exist_ok=True)
    n_ok = 0
    with open(outdir / "cds_sequences.fasta", "w") as fa, open(
        outdir / "cds_validation.tsv", "w"
    ) as val:
        val.write("gene_id\ttranscript_id\tlength\tproblems\n")
        for gid in sorted(cds):
            rec = cds[gid]
            problems = validate_cds(rec["seq"])
            if problems:
                val.write(
                    f"{gid}\t{rec['transcript_id']}\t{len(rec['seq'])}\t{','.join(problems)}\n"
                )
            else:
                fa.write(f">{gid}\n{rec['seq']}\n")
                n_ok += 1
    print(f"valid CDSs: {n_ok}; failed: {len(cds) - n_ok}", file=sys.stderr)
    return n_ok


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gtf", required=True, type=Path)
    ap.add_argument("--fasta", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    a = ap.parse_args(argv)
    write_outputs(extract_cds(a.fasta, a.gtf), a.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
