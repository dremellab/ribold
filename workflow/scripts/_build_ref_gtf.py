#!/usr/bin/env python3
"""Build the RIBOLD composite GTF (host + additives + viruses).

The host GTF is copied as-is. Additive and viral GTFs in the shared
fasta_gtf folder usually have exon rows but no CDS rows; RIBOLD counts and
QCs on CDS, so for any extra GTF without CDS rows every exon row is followed
by a CDS copy of itself (exon is taken as the ORF). Extra GTFs that already
carry CDS rows are copied unchanged.

Fails if a gene_id or a sequence (column 1) appears in more than one input
GTF, since featureCounts and STAR would silently merge them.

Pure Python on purpose: it runs in any container that has python3.
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys

GENE_ID_RE = re.compile(r'gene_id "([^"]*)"')


def _open(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def _rows(path: str):
    """Yield (line, fields) for non-comment GTF rows."""
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            yield line.rstrip("\n"), fields


def has_cds(path: str) -> bool:
    return any(fields[2] == "CDS" for _, fields in _rows(path))


def check_unique(gtfs: list[str]) -> list[str]:
    """Return error messages for gene_ids or seqnames shared between GTFs."""
    gene_owner: dict[str, str] = {}
    seq_owner: dict[str, str] = {}
    errors: list[str] = []
    for gtf in gtfs:
        for _, fields in _rows(gtf):
            seq = fields[0]
            if seq_owner.setdefault(seq, gtf) != gtf:
                errors.append(
                    f"sequence '{seq}' found in both '{seq_owner[seq]}' and '{gtf}'"
                )
                seq_owner[seq] = gtf  # report each clash once per file pair
            m = GENE_ID_RE.search(fields[8])
            if m:
                gid = m.group(1)
                if gene_owner.setdefault(gid, gtf) != gtf:
                    errors.append(
                        f"gene_id '{gid}' found in both '{gene_owner[gid]}' and '{gtf}'"
                    )
                    gene_owner[gid] = gtf
    return errors


def write_gtf(path: str, out, add_cds: bool) -> int:
    """Copy GTF rows to out; with add_cds, emit a CDS copy after each exon. Returns CDS rows added."""
    added = 0
    for line, fields in _rows(path):
        out.write(line + "\n")
        if add_cds and fields[2] == "exon":
            cds = fields.copy()
            cds[2] = "CDS"
            cds[7] = "0" if cds[7] == "." else cds[7]
            out.write("\t".join(cds) + "\n")
            added += 1
    return added


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument(
        "--host-gtf", default="", help="host GTF, copied unchanged (optional)"
    )
    p.add_argument(
        "--extra-gtf",
        action="append",
        default=[],
        help="additive/viral GTF; exon rows also emitted as CDS when the file has no CDS (repeatable)",
    )
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    gtfs = ([args.host_gtf] if args.host_gtf else []) + args.extra_gtf
    if not gtfs:
        print("ERROR: no GTFs given", file=sys.stderr)
        return 1
    errors = check_unique(gtfs)
    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1

    with open(args.out, "w") as out:
        if args.host_gtf:
            write_gtf(args.host_gtf, out, add_cds=False)
        for gtf in args.extra_gtf:
            add_cds = not has_cds(gtf)
            n = write_gtf(gtf, out, add_cds=add_cds)
            msg = (
                f"added {n} CDS rows from exons"
                if add_cds
                else "has CDS rows; copied as-is"
            )
            print(f"{gtf}: {msg}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
