import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "codon"))

import run_sequence_based as rsb  # noqa: E402

CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]


def _cds(rng, n):
    return "ATG" + "".join(rng.choice(CODONS) for _ in range(n)) + "TAA"


def _write(tmp_path, virus_prefix_in_ids):
    """Host genome with 12 genes, virus genome with 6, and a counts matrix for the host genes."""
    rng = random.Random(1)
    host_fa, host_gtf, vir_fa, vir_gtf, counts = [], [], [], [], ["gene_id\tmock_rep1\tmock_rep2"]
    for i in range(12):
        seq = _cds(rng, 60)
        host_fa.append(f">h{i}\n{seq}\n")
        host_gtf.append(f'h{i}\tx\tCDS\t1\t{len(seq)}\t.\t+\t0\tgene_id "H{i}"; transcript_id "TH{i}";\n')
        counts.append(f"H{i}\t{100 + 10 * i}\t{90 + 10 * i}")
    pre = "V_" if virus_prefix_in_ids else ""
    for i in range(6):
        seq = _cds(rng, 40)
        vir_fa.append(f">v{i}\n{seq}\n")
        vir_gtf.append(f'v{i}\tx\tCDS\t1\t{len(seq)}\t.\t+\t0\tgene_id "{pre}G{i}"; transcript_id "{pre}T{i}";\n')
    files = {"host.fa": host_fa, "host.gtf": host_gtf, "vir.fa": vir_fa, "vir.gtf": vir_gtf}
    for name, lines in files.items():
        (tmp_path / name).write_text("".join(lines))
    (tmp_path / "counts.tsv").write_text("\n".join(counts) + "\n")


def _run(tmp_path, prefix):
    out = tmp_path / "out"
    args = [
        "--host-gtf", str(tmp_path / "host.gtf"), "--host-fasta", str(tmp_path / "host.fa"),
        "--virus-gtf", str(tmp_path / "vir.gtf"), "--virus-fasta", str(tmp_path / "vir.fa"),
        "--counts", str(tmp_path / "counts.tsv"), "--n-ref", "4", "--n-ref-large", "8",
        "--virus-prefix", prefix, "--outdir", str(out),
    ]  # fmt: skip
    assert rsb.main(args) == 0
    return out


def test_driver_writes_every_table_and_plot(tmp_path):
    _write(tmp_path, virus_prefix_in_ids=True)
    out = _run(tmp_path, "V_")
    for name in (
        "cds_sequences.fasta", "cds_validation.tsv", "gene_codon_counts.tsv", "gene_codon_frequencies.tsv",
        "gene_rscu.tsv", "gene_cai.tsv", "gene_gc_content.tsv", "gene_amino_acid_composition.tsv",
        "codon_reference_weights.tsv", "cai_reference_sensitivity.tsv", "host_vs_virus_codon_usage.tsv",
        "host_vs_virus_gene_metrics.tsv", "host_vs_virus_composition.tsv",
    ):  # fmt: skip
        assert (out / name).stat().st_size > 0, name
    assert len(list((out / "plots").glob("*.png"))) == 6
    sources = [line.split("\t")[1] for line in (out / "gene_cai.tsv").read_text().splitlines()[1:]]
    assert sources.count("host") == 12 and sources.count("virus") == 6


def test_empty_prefix_keeps_every_viral_cds(tmp_path):
    _write(tmp_path, virus_prefix_in_ids=False)
    out = _run(tmp_path, "")
    sources = [line.split("\t")[1] for line in (out / "gene_cai.tsv").read_text().splitlines()[1:]]
    assert sources.count("host") == 12 and sources.count("virus") == 6
