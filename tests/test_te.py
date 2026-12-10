import csv
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import _te  # noqa: E402

GTF = (
    'chr1\tx\tgene\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "ACTB";\n'
    'chr1\tx\tgene\t200\t300\t.\t+\t.\tgene_id "G2"; gene_name "GAPDH";\n'
    'chr1\tx\tgene\t400\t500\t.\t+\t.\tgene_id "G3";\n'
)
VIRUS_GTF = 'V\tx\tgene\t1\t100\t.\t+\t.\tgene_id "V1"; gene_name "V1";\n'


def _write(path, text):
    path.write_text(text)
    return path


def _setup(tmp_path, rna_rows=None, rna_groups=("mock", "hpi8")):
    ribo = _write(
        tmp_path / "ribo.tsv",
        "gene_id\tm1\tm2\th1\th2\tx1\n"
        "G1\t100\t300\t50\t50\t10\n"
        "G2\t100\t100\t50\t50\t10\n"
        "G3\t0\t0\t0\t0\t0\n"
        "V1\t0\t0\t400\t400\t80\n",
    )
    ribo_s = _write(
        tmp_path / "ribo_samples.tsv",
        "sampleName\tgroupName\tpath_to_R1\n"
        "m1\tmock\ta\nm2\tmock\ta\nh1\thpi8\ta\nh2\thpi8\ta\nx1\thpi4\ta\n",
    )
    rna = _write(
        tmp_path / "rna.tsv",
        rna_rows
        or (
            "gene_id\tr1\tr2\tr3\n"
            "G1\t500\t500\t250\n"
            "G2\t500\t500\t250\n"
            "G3\t0\t0\t0\n"
            "V1\t0\t0\t500\n"
        ),
    )
    rna_s = _write(
        tmp_path / "rna_samples.tsv",
        "sampleName\tgroupName\tpath_to_R1_fastq\n"
        f"r1\t{rna_groups[0]}\ta\nr2\t{rna_groups[0]}\ta\nr3\t{rna_groups[1]}\ta\n",
    )
    gtf = _write(tmp_path / "ref.gtf", GTF + VIRUS_GTF)
    vgtf = _write(tmp_path / "virus.gtf", VIRUS_GTF)
    return ribo, ribo_s, rna, rna_s, gtf, vgtf


def _run(tmp_path, *extra, rna_rows=None, rna_groups=("mock", "hpi8")):
    ribo, ribo_s, rna, rna_s, gtf, vgtf = _setup(tmp_path, rna_rows, rna_groups)
    out = tmp_path / "te" / "te_by_group.tsv"
    args = [
        "--ribo-counts", str(ribo), "--ribo-samples", str(ribo_s),
        "--rna-counts", str(rna), "--rna-samples", str(rna_s),
        "--gtf", str(gtf), "--extra", "HSV", str(vgtf), "--host", "hg38",
        "--output", str(out), "--matrix-output", str(tmp_path / "te" / "m.tsv"),
        "--log-output", str(tmp_path / "te" / "log.txt"), *extra,
    ]
    assert _te.main(args) == 0
    with open(out) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {(r["gene_id"], r["group"]): r for r in rows}, tmp_path / "te"


def test_te_values_and_pairing(tmp_path):
    rows, outdir = _run(tmp_path, "--min-count", "10")
    # hpi4 has no RNA-seq: not paired
    assert {g for _, g in rows} == {"mock", "hpi8"}
    # mock Ribo-seq CPM: m1 lib 200 -> G1 0.5e6; m2 lib 400 -> G1 0.75e6; mean 0.625e6
    # mock RNA-seq CPM: G1 0.5e6 in both; TE = 1.25
    assert float(rows[("G1", "mock")]["te"]) == pytest.approx(1.25)
    assert float(rows[("G2", "mock")]["te"]) == pytest.approx(0.75)
    # all-zero gene: NA, not a division error
    assert rows[("G3", "mock")]["te"] == "NA"
    # viral gene, below min count in RNA-seq mock -> NA; present at hpi8
    assert rows[("V1", "mock")]["te"] == "NA"
    assert rows[("V1", "hpi8")]["genome"] == "HSV"
    assert rows[("G1", "hpi8")]["genome"] == "hg38"
    assert rows[("G1", "mock")]["gene_name"] == "ACTB"
    assert rows[("G3", "mock")]["gene_name"] == "G3"
    log = (outdir / "log.txt").read_text()
    assert "Ribo-seq groups without RNA-seq (skipped): hpi4" in log
    header = (outdir / "m.tsv").read_text().splitlines()[0].split("\t")
    assert header == ["gene_id", "gene_name", "genome", "te_mock", "te_hpi8"]


def test_reference_group_and_host_library(tmp_path):
    rows, _ = _run(tmp_path, "--reference-group", "hpi8", "--library-size", "host")
    # host-only library: hpi8 Ribo-seq host lib 100 per sample -> G1 0.5e6; RNA host lib 500 -> G1 0.5e6
    assert float(rows[("G1", "hpi8")]["te"]) == pytest.approx(1.0)
    assert float(rows[("G1", "hpi8")]["te_rel_ref"]) == pytest.approx(1.0)
    assert float(rows[("G1", "mock")]["te_rel_ref"]) == pytest.approx(1.25)
    assert float(rows[("G1", "mock")]["log2_te_rel_ref"]) == pytest.approx(0.321928, rel=1e-4)


def test_no_shared_genes_fails(tmp_path):
    with pytest.raises(ValueError, match="share no gene_id"):
        _run(tmp_path, rna_rows="gene_id\tr1\tr2\tr3\nX1\t1\t1\t1\n")


def test_no_shared_groups_fails(tmp_path):
    with pytest.raises(ValueError, match="no groupName is shared"):
        _run(tmp_path, rna_groups=("a", "b"))


def test_unknown_reference_group_fails(tmp_path):
    with pytest.raises(ValueError, match="not a paired group"):
        _run(tmp_path, "--reference-group", "hpi4")
