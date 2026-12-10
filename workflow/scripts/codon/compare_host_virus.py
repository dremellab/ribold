#!/usr/bin/env python3
"""Aggregate host vs virus codon usage into one per-codon table."""
from __future__ import annotations

import argparse
import math
import sys
from collections import Counter
from pathlib import Path

from codon_metrics import CODON_TABLE, SENSE, fmt, frequencies, read_fasta, rscu, count_codons

COLS = [
    "codon", "amino_acid", "host_frequency", "virus_frequency",
    "host_rscu", "virus_rscu", "log2_freq_ratio",
]  # fmt: skip


def pooled(seqs: dict[str, str]) -> Counter:
    total: Counter = Counter()
    for s in seqs.values():
        total.update(count_codons(s))
    return total


def compare(host: dict[str, str], virus: dict[str, str]) -> list[dict]:
    """Per-codon comparison from codon counts pooled over all CDSs in each set."""
    hc, vc = pooled(host), pooled(virus)
    hf, vf = frequencies(hc), frequencies(vc)
    hr, vr = rscu(hc), rscu(vc)
    nan = float("nan")
    rows = []
    for c in SENSE:
        h, v = hf.get(c, nan), vf.get(c, nan)
        ratio = math.log2(v / h) if h and v and h == h and v == v else nan
        rows.append(
            {
                "codon": c,
                "amino_acid": CODON_TABLE[c],
                "host_frequency": h,
                "virus_frequency": v,
                "host_rscu": hr.get(c, nan),
                "virus_rscu": vr.get(c, nan),
                "log2_freq_ratio": ratio,
            }
        )
    return rows


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--host", required=True, type=Path, help="host CDS FASTA")
    ap.add_argument("--virus", required=True, type=Path, help="viral CDS FASTA")
    ap.add_argument("--out", required=True, type=Path, help="host_vs_virus_codon_usage.tsv")
    a = ap.parse_args(argv)
    write_table(compare(read_fasta(a.host), read_fasta(a.virus)), a.out)
    return 0


def write_table(rows: list[dict], out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write(
                "\t".join(
                    fmt(r[c]) if isinstance(r[c], float) else str(r[c]) for c in COLS
                )
                + "\n"
            )


if __name__ == "__main__":
    sys.exit(main())
