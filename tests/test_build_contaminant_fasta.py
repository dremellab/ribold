import gzip
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import _build_contaminant_fasta as bcf  # noqa: E402

CHR1 = "AAAACCCCGGGGTTTT" * 4  # 64 nt
CHRR = "ACGT" * 10  # 40 nt


def _write_fasta(path, records, width=60):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")
    return str(path)


def _gtf_line(
    chrom,
    feature,
    start,
    end,
    strand,
    gene_id,
    tx_id,
    gene_type="snoRNA",
    gene_name=None,
):
    attrs = f'gene_id "{gene_id}"; transcript_id "{tx_id}"; gene_type "{gene_type}";'
    if gene_name:
        attrs += f' gene_name "{gene_name}";'
    return (
        "\t".join(
            [chrom, "test", feature, str(start), str(end), ".", strand, ".", attrs]
        )
        + "\n"
    )


@pytest.fixture
def genome(tmp_path):
    return _write_fasta(tmp_path / "genome.fa", [("chr1", CHR1), ("chrR", CHRR)])


def _gtf(tmp_path, lines, name="a.gtf"):
    p = tmp_path / name
    p.write_text("".join(lines))
    return str(p)


def test_plus_strand_exon_extracted(tmp_path, genome):
    gtf = _gtf(tmp_path, [_gtf_line("chr1", "exon", 5, 8, "+", "g1", "t1")])
    regions = bcf.gtf_regions(gtf)
    assert len(regions) == 1
    r = regions[0]
    assert (r.chrom, r.start, r.end, r.strand) == ("chr1", 4, 8, "+")
    fai = bcf.read_fai(genome)
    assert bcf.fetch(genome, fai, r.chrom, r.start, r.end, r.strand) == "CCCC"


def test_minus_strand_reverse_complemented(tmp_path, genome):
    fai = bcf.read_fai(genome)
    assert bcf.fetch(genome, fai, "chr1", 0, 4, "-") == "TTTT"
    assert bcf.fetch(genome, fai, "chr1", 2, 6, "-") == "GGTT"


def test_fetch_across_line_breaks(tmp_path):
    seq = "".join("ACGT"[i % 4] for i in range(130))
    fa = _write_fasta(tmp_path / "wrap.fa", [("c", seq)], width=60)
    fai = bcf.read_fai(fa)
    assert bcf.fetch(fa, fai, "c", 55, 125, "+") == seq[55:125]


def test_transcript_without_exons_falls_back(tmp_path):
    gtf = _gtf(
        tmp_path,
        [
            _gtf_line("chr1", "gene", 10, 20, "+", "g1", "t1"),
            _gtf_line("chr1", "transcript", 10, 20, "+", "g1", "t1"),
        ],
    )
    regions = bcf.gtf_regions(gtf)
    assert [(r.start, r.end) for r in regions] == [(9, 20)]


def test_exons_preferred_over_transcript_row(tmp_path):
    gtf = _gtf(
        tmp_path,
        [
            _gtf_line("chr1", "transcript", 10, 40, "+", "g1", "t1"),
            _gtf_line("chr1", "exon", 10, 15, "+", "g1", "t1"),
            _gtf_line("chr1", "exon", 30, 40, "+", "g1", "t1"),
        ],
    )
    assert [(r.start, r.end) for r in bcf.gtf_regions(gtf)] == [(9, 15), (29, 40)]


def test_biotype_filter(tmp_path):
    gtf = _gtf(
        tmp_path,
        [
            _gtf_line("chr1", "exon", 1, 10, "+", "g1", "t1", gene_type="snoRNA"),
            _gtf_line(
                "chr1", "exon", 20, 30, "+", "g2", "t2", gene_type="protein_coding"
            ),
        ],
    )
    regions = bcf.gtf_regions(gtf, biotypes={"snoRNA"})
    assert [r.name.split("|")[0] for r in regions] == ["g1"]


def test_name_prefers_gene_name(tmp_path):
    gtf = _gtf(
        tmp_path,
        [_gtf_line("chr1", "exon", 5, 8, "-", "g1", "t1", gene_name="SNORD3A")],
    )
    assert bcf.gtf_regions(gtf)[0].name == "SNORD3A|chr1:5-8(-)"


def test_dedupe_keeps_first():
    a = bcf.Region("chr1", 0, 10, "+", "first")
    b = bcf.Region("chr1", 0, 10, "+", "second")
    c = bcf.Region("chr1", 0, 10, "-", "other_strand")
    assert bcf.dedupe([a, b, c]) == [a, c]


def test_missing_contigs_listed():
    regions = [bcf.Region(c, 0, 5, "+", "x") for c in ["chrX", "chrY", "chrX", "chr1"]]
    with pytest.raises(ValueError) as e:
        bcf.check_contigs(regions, {"chr1"})
    assert str(e.value) == "Contigs missing from host FASTA: chrX, chrY"


def test_index_fasta_matches_samtools_layout(tmp_path, genome):
    fai = bcf.read_fai(genome)
    assert Path(genome + ".fai").exists()
    # name -> (length, offset, linebases, linewidth), as samtools faidx writes
    assert fai["chr1"] == (64, 6, 60, 61)
    # a sequence shorter than one line records its own line length
    assert fai["chrR"] == (40, 6 + 61 + 5 + 6, 40, 41)


def test_main_writes_regions_then_rdna(tmp_path, genome):
    gtf1 = _gtf(
        tmp_path,
        [_gtf_line("chr1", "exon", 5, 8, "+", "g1", "t1", gene_type="rRNA")],
        "r.gtf",
    )
    gtf2 = _gtf(
        tmp_path,
        [_gtf_line("chr1", "exon", 5, 8, "+", "dup", "t9", gene_type="tRNA")],
        "t.gtf",
    )
    host = _gtf(
        tmp_path,
        [
            _gtf_line("chr1", "exon", 1, 4, "-", "sno", "t2", gene_type="snoRNA"),
            _gtf_line(
                "chr1", "exon", 20, 30, "+", "pc", "t3", gene_type="protein_coding"
            ),
        ],
        "host.gtf",
    )
    out = tmp_path / "contam.fa"
    rc = bcf.main(
        [
            "--host-fasta", genome,
            "--gtf", gtf1,
            "--gtf", gtf2,
            "--host-gtf", host,
            "--biotypes", "snoRNA,snRNA",
            "--rdna-fasta", genome,
            "--rdna-contig", "chrR",
            "--out", str(out),
        ]
    )  # fmt: skip
    assert rc == 0
    text = out.read_text()
    headers = [line[1:] for line in text.splitlines() if line.startswith(">")]
    assert headers == ["g1|chr1:5-8(+)", "sno|chr1:1-4(-)", "chrR"]
    seqs = text.split(">")[1:]
    assert seqs[0].split("\n", 1)[1].replace("\n", "") == "CCCC"
    assert seqs[1].split("\n", 1)[1].replace("\n", "") == "TTTT"
    assert seqs[2].split("\n", 1)[1].replace("\n", "") == CHRR


def test_main_fails_on_missing_contig(tmp_path, genome):
    gtf = _gtf(tmp_path, [_gtf_line("chrZ", "exon", 1, 4, "+", "g1", "t1")])
    with pytest.raises(ValueError, match="chrZ"):
        bcf.main(
            ["--host-fasta", genome, "--gtf", gtf, "--rdna-fasta", genome,
             "--rdna-contig", "chrR", "--out", str(tmp_path / "o.fa")]
        )  # fmt: skip


def test_gzipped_gtf_read(tmp_path):
    line = _gtf_line("chr1", "exon", 5, 8, "+", "g1", "t1")
    plain = _gtf(tmp_path, [line])
    gz = tmp_path / "a.gtf.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(line)
    assert bcf.gtf_regions(str(gz)) == bcf.gtf_regions(plain)
