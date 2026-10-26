import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import _build_ref_gtf as brg  # noqa: E402


def _row(chrom, feature, start, end, gene_id, tx_id="t1", strand="+", frame="."):
    attrs = f'gene_id "{gene_id}"; transcript_id "{tx_id}";'
    return (
        "\t".join(
            [chrom, "src", feature, str(start), str(end), ".", strand, frame, attrs]
        )
        + "\n"
    )


def _write(path, rows, header=""):
    path.write_text(header + "".join(rows))
    return str(path)


def _features(path):
    return [ln.split("\t")[2] for ln in Path(path).read_text().splitlines()]


def test_host_copied_and_virus_gets_cds(tmp_path):
    host = _write(
        tmp_path / "host.gtf",
        [
            _row("chr1", "exon", 1, 100, "H1"),
            _row("chr1", "CDS", 10, 90, "H1", frame="0"),
        ],
        header="#comment\n",
    )
    virus = _write(
        tmp_path / "v.gtf",
        [
            _row("NC_1", "gene", 1, 50, "V1"),
            _row("NC_1", "exon", 1, 20, "V1"),
            _row("NC_1", "exon", 30, 50, "V1"),
        ],
    )
    out = tmp_path / "ref.gtf"
    assert brg.main(["--host-gtf", host, "--extra-gtf", virus, "--out", str(out)]) == 0
    assert _features(out) == ["exon", "CDS", "gene", "exon", "CDS", "exon", "CDS"]
    cds = [
        ln.split("\t")
        for ln in out.read_text().splitlines()
        if ln.startswith("NC_1\tsrc\tCDS")
    ]
    assert [(c[3], c[4], c[7]) for c in cds] == [("1", "20", "0"), ("30", "50", "0")]


def test_extra_with_cds_copied_unchanged(tmp_path):
    rows = [
        _row("BAC", "exon", 1, 30, "B1"),
        _row("BAC", "CDS", 4, 27, "B1", frame="0"),
    ]
    bac = _write(tmp_path / "bac.gtf", rows)
    out = tmp_path / "ref.gtf"
    assert brg.main(["--extra-gtf", bac, "--out", str(out)]) == 0
    assert out.read_text() == "".join(rows)


def test_duplicate_gene_id_fails(tmp_path, capsys):
    a = _write(tmp_path / "a.gtf", [_row("chr1", "exon", 1, 10, "G")])
    b = _write(tmp_path / "b.gtf", [_row("NC_1", "exon", 1, 10, "G")])
    assert (
        brg.main(["--host-gtf", a, "--extra-gtf", b, "--out", str(tmp_path / "o.gtf")])
        == 1
    )
    assert "gene_id 'G'" in capsys.readouterr().err


def test_duplicate_sequence_fails(tmp_path, capsys):
    a = _write(tmp_path / "a.gtf", [_row("chr1", "exon", 1, 10, "G1")])
    b = _write(tmp_path / "b.gtf", [_row("chr1", "exon", 1, 10, "G2")])
    assert (
        brg.main(["--host-gtf", a, "--extra-gtf", b, "--out", str(tmp_path / "o.gtf")])
        == 1
    )
    assert "sequence 'chr1'" in capsys.readouterr().err
