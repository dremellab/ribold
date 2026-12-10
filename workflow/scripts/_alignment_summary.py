#!/usr/bin/env python3
"""Per-sample read tracking across RIBOLD steps (one row per sample), as in HAROLD's
alignment_summary.tsv but extended to every step.

Reads, per sample, from --results-dir:
  {sample}/trim/{sample}.fastp.json             raw reads (fastp pass 1)
  {sample}/contaminants/{sample}.bowtie2.log    trimmed, contaminant and clean reads
  {sample}/star/{sample}.Log.final.out          STAR outcome
  {sample}/star/{sample}.idxstats.tsv           reads per contig (samtools idxstats)
  ribowaltz/{sample}/{sample}.psite_offsets.tsv and .frame_summary.tsv
plus the featureCounts summary and the CDS count matrix.

Contigs and genes are split into host, the rDNA contig and each additive/virus
(--extra NAME FASTA GTF). Pure Python on purpose: it runs in any container that has python3.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

STAR_KEYS = {
    "Number of input reads": "star_input",
    "Uniquely mapped reads number": "uniquely_mapped",
    "Number of reads mapped to multiple loci": "multi_mapped",
    "Number of reads mapped to too many loci": "too_many_loci",
    "Number of reads unmapped: too many mismatches": "unmapped_mismatches",
    "Number of reads unmapped: too short": "unmapped_too_short",
    "Number of reads unmapped: other": "unmapped_other",
}


def parse_fastp(path: Path) -> dict[str, int | str]:
    """Raw reads and pass-1 filter reasons. For PE, fastp counts both mates."""
    j = json.loads(path.read_text())
    before = j["summary"]["before_filtering"]
    paired = "read2_mean_length" in before
    raw = int(before["total_reads"])
    f = j.get("filtering_result", {})
    return {
        "library_type": "PE" if paired else "SE",
        "raw_reads": raw // 2 if paired else raw,
        "adapter_trimmed": j.get("adapter_cutting", {}).get("adapter_trimmed_reads", "NA"),
        "removed_low_quality": int(f.get("low_quality_reads", 0)) + int(f.get("too_many_N_reads", 0)),
        "removed_too_short": int(f.get("too_short_reads", 0)),
    }


def parse_bowtie2_log(path: Path) -> dict[str, int]:
    text = path.read_text()
    total = re.search(r"(\d+) reads; of these", text)
    unaligned = re.search(r"(\d+) \([\d.]+%\) aligned 0 times", text)
    if not total or not unaligned:
        raise ValueError(f"cannot parse bowtie2 summary in {path}")
    t, u = int(total.group(1)), int(unaligned.group(1))
    return {"trimmed_reads": t, "contaminant_reads": t - u, "clean_reads": u}


def parse_star_log(path: Path) -> dict[str, int]:
    out: dict[str, int] = {}
    for line in path.read_text().splitlines():
        if "|" not in line:
            continue
        key, value = (x.strip() for x in line.split("|", 1))
        if key in STAR_KEYS:
            out[STAR_KEYS[key]] = int(value)
    missing = [v for v in STAR_KEYS.values() if v not in out]
    if missing:
        raise ValueError(f"{path}: missing STAR fields {missing}")
    return out


def parse_idxstats(path: Path) -> dict[str, int]:
    out: dict[str, int] = {}
    for line in path.read_text().splitlines():
        parts = line.split("\t")
        if len(parts) >= 3 and parts[0] != "*":
            out[parts[0]] = int(parts[2])
    return out


def fasta_contigs(path: Path) -> set[str]:
    with path.open() as handle:
        return {line[1:].split()[0] for line in handle if line.startswith(">")}


def gtf_gene_ids(path: Path) -> set[str]:
    ids: set[str] = set()
    with path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            m = re.search(r'gene_id "([^"]+)"', line)
            if m:
                ids.add(m.group(1))
    return ids


def parse_featurecounts_summary(path: Path) -> dict[str, dict[str, int]]:
    with path.open() as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    samples = rows[0][1:]
    return {s: {r[0]: int(r[i + 1]) for r in rows[1:]} for i, s in enumerate(samples)}


def cds_by_genome(path: Path, gene_genome: dict[str, str]) -> dict[str, dict[str, int]]:
    """Sum the CDS count matrix per sample and genome ("host" for unlisted genes)."""
    with path.open() as handle:
        reader = csv.reader(handle, delimiter="\t")
        samples = next(reader)[1:]
        out: dict[str, dict[str, int]] = {s: {} for s in samples}
        for row in reader:
            genome = gene_genome.get(row[0], "host")
            for s, v in zip(samples, row[1:]):
                out[s][genome] = out[s].get(genome, 0) + int(v)
    return out


def parse_ribowaltz(offsets: Path, frames: Path) -> dict[str, str]:
    out = {
        "top_read_length": "NA",
        "top_length_pct": "NA",
        "psite_offset": "NA",
        "cds_psites": "NA",
        "top_frame_pct": "NA",
        "ribowaltz_status": "NA",
    }
    with offsets.open() as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t") if r.get("total_percentage") not in (None, "", "NA")]
    if rows:
        top = max(rows, key=lambda r: float(r["total_percentage"]))
        out["top_read_length"] = top["length"]
        out["top_length_pct"] = top["total_percentage"]
        out["psite_offset"] = top.get("corrected_offset_from_5") or "NA"
    with frames.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if rows:
        out["ribowaltz_status"] = rows[0].get("status", "NA")
        valid = [r for r in rows if r.get("pct") not in (None, "", "NA")]
        if valid:
            out["cds_psites"] = str(sum(int(float(r["n_psites"])) for r in valid))
            out["top_frame_pct"] = max(valid, key=lambda r: float(r["pct"]))["pct"]
    return out


# columns shown in the MultiQC table (the full TSV keeps everything)
MQC_COLUMNS = [
    "raw_reads",
    "trimmed_reads",
    "pct_contaminant",
    "clean_reads",
    "uniquely_mapped",
    "too_many_loci",
    "unmapped_too_short",
    "host_mapped",
    "cds_assigned",
    "pct_cds_of_raw",
    "top_read_length",
    "psite_offset",
    "top_frame_pct",
]

MQC_HEADER = """\
# id: "ribold_alignment_summary"
# section_name: "RIBOLD read tracking"
# description: "Reads left after each step (full table: results/alignmentqc/alignment_summary.tsv)"
# plot_type: "table"
# pconfig:
#     id: "ribold_alignment_summary_table"
#     namespace: "RIBOLD"
"""


def write_mqc(rows: list[dict[str, object]], rdna_contig: str, extras: list[str], path: Path) -> None:
    """MultiQC custom-content table (file name must end in _mqc.tsv)."""
    cols = list(MQC_COLUMNS)
    cols.insert(cols.index("host_mapped") + 1, f"{rdna_contig}_mapped")
    for e in extras:
        cols.insert(cols.index("pct_cds_of_raw"), f"{e}_mapped")
        cols.append(f"pct_{e}_cds")
    # per-column formats (MultiQC tables have no table-wide format): percentages
    # with two decimals, everything else as whole numbers
    headers = "# headers:\n"
    for c in cols:
        if c.startswith("pct_") or c == "top_frame_pct":
            headers += f'#     {c}:\n#         format: "{{:,.2f}}"\n#         suffix: "%"\n'
        else:
            headers += f'#     {c}:\n#         format: "{{:,.0f}}"\n'
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        handle.write(MQC_HEADER + headers)
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Sample"] + cols)
        for r in rows:
            writer.writerow([r["sample"]] + [r[c] for c in cols])


def pct(num: int | str, den: int | str) -> str:
    try:
        n, d = int(num), int(den)
    except (TypeError, ValueError):
        return "NA"
    return f"{100 * n / d:.2f}" if d else "NA"


def summarize_sample(
    sample: str,
    results: Path,
    rdna_contig: str,
    contig_genome: dict[str, str],
    extras: list[str],
    fc: dict[str, int],
    cds: dict[str, int],
) -> dict[str, object]:
    row: dict[str, object] = {"sample": sample}
    row.update(parse_fastp(results / sample / "trim" / f"{sample}.fastp.json"))
    row.update(parse_bowtie2_log(results / sample / "contaminants" / f"{sample}.bowtie2.log"))
    row.update(parse_star_log(results / sample / "star" / f"{sample}.Log.final.out"))

    mapped = {"host": 0, rdna_contig: 0, **{e: 0 for e in extras}}
    for contig, n in parse_idxstats(results / sample / "star" / f"{sample}.idxstats.tsv").items():
        if contig == rdna_contig:
            mapped[rdna_contig] += n
        else:
            mapped[contig_genome.get(contig, "host")] += n
    row["host_mapped"] = mapped["host"]
    row[f"{rdna_contig}_mapped"] = mapped[rdna_contig]
    for e in extras:
        row[f"{e}_mapped"] = mapped[e]

    row["cds_assigned"] = fc.get("Assigned", 0)
    row["no_feature"] = fc.get("Unassigned_NoFeatures", 0)
    row["ambiguous"] = fc.get("Unassigned_Ambiguity", 0)
    row["host_cds"] = cds.get("host", 0)
    for e in extras:
        row[f"{e}_cds"] = cds.get(e, 0)

    row.update(
        parse_ribowaltz(
            results / "ribowaltz" / sample / f"{sample}.psite_offsets.tsv",
            results / "ribowaltz" / sample / f"{sample}.frame_summary.tsv",
        )
    )

    row["pct_trimmed_of_raw"] = pct(row["trimmed_reads"], row["raw_reads"])
    row["pct_contaminant"] = pct(row["contaminant_reads"], row["trimmed_reads"])
    row["pct_unique_of_clean"] = pct(row["uniquely_mapped"], row["clean_reads"])
    row["pct_cds_of_unique"] = pct(row["cds_assigned"], row["uniquely_mapped"])
    row["pct_cds_of_raw"] = pct(row["cds_assigned"], row["raw_reads"])
    for e in extras:
        row[f"pct_{e}_cds"] = pct(row[f"{e}_cds"], row["cds_assigned"])
    return row


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-dir", required=True)
    p.add_argument("--samples", nargs="+", required=True)
    p.add_argument("--rdna-contig", required=True)
    p.add_argument(
        "--extra",
        nargs=3,
        action="append",
        default=[],
        metavar=("NAME", "FASTA", "GTF"),
        help="additive or virus genome; repeat per genome",
    )
    p.add_argument("--fc-summary", required=True)
    p.add_argument("--counts", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--mqc-output", help="also write a MultiQC custom-content table here")
    args = p.parse_args(argv)

    results = Path(args.results_dir)
    extras = [name for name, _, _ in args.extra]
    contig_genome: dict[str, str] = {}
    gene_genome: dict[str, str] = {}
    for name, fasta, gtf in args.extra:
        contig_genome.update({c: name for c in fasta_contigs(Path(fasta))})
        gene_genome.update({g: name for g in gtf_gene_ids(Path(gtf))})

    fc = parse_featurecounts_summary(Path(args.fc_summary))
    cds = cds_by_genome(Path(args.counts), gene_genome)

    rows = [
        summarize_sample(s, results, args.rdna_contig, contig_genome, extras, fc.get(s, {}), cds.get(s, {}))
        for s in args.samples
    ]

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    if args.mqc_output:
        write_mqc(rows, args.rdna_contig, extras, Path(args.mqc_output))
    print(f"wrote {len(rows)} samples to {out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
