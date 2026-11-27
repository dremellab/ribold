import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "codon"))

import cds_extract as ce  # noqa: E402

FA = ">c1\n" + "ATGAAACCCGGGTTTAAATAGATGAAACCCGGGTTTTAAGGGCCCATGAAATGA\n"


def _gtf(*rows):
    return "".join(
        f'{c}\tx\tCDS\t{s}\t{e}\t.\t{st}\t0\tgene_id "{g}"; transcript_id "{t}";\n'
        for c, s, e, st, g, t in rows
    )


def test_longest_cds_picks_longer_transcript(tmp_path):
    g = tmp_path / "a.gtf"
    g.write_text(_gtf(("c1", 1, 9, "+", "G", "T1"), ("c1", 1, 18, "+", "G", "T2")))
    f = tmp_path / "a.fa"
    f.write_text(">c1\nATGAAACCCGGGTTTAAATAG\n")
    out = ce.extract_cds(f, g)
    assert out["G"]["transcript_id"] == "T2"
    assert len(out["G"]["seq"]) == 18


def test_minus_strand_revcomp(tmp_path):
    g = tmp_path / "a.gtf"
    g.write_text(_gtf(("c1", 1, 9, "-", "G", "T1")))
    f = tmp_path / "a.fa"
    f.write_text(">c1\nTTTCATCAT\n")
    assert ce.extract_cds(f, g)["G"]["seq"] == "ATGATGAAA"


def test_validate_flags_internal_stop_and_length():
    assert ce.validate_cds("ATGAAATAGAAATAA") == ["internal_stop"]
    assert "length_not_multiple_of_3" in ce.validate_cds("ATGAAAAA")
    assert ce.validate_cds("ATGAAATAA") == []
    assert ce.validate_cds("ATGAAA") == []  # no terminal stop is allowed


def test_invalid_cds_excluded_and_reported(tmp_path):
    g = tmp_path / "a.gtf"
    g.write_text(_gtf(("c1", 1, 15, "+", "BAD", "T1"), ("c1", 1, 9, "+", "OK", "T2")))
    f = tmp_path / "a.fa"
    f.write_text(">c1\nATGAAATAGAAATAAC\n")
    # BAD = ATGAAATAGAAATAA (internal stop); OK = ATGAAATAG
    out = tmp_path / "o"
    ce.main(["--gtf", str(g), "--fasta", str(f), "--outdir", str(out)])
    assert ">OK" in (out / "cds_sequences.fasta").read_text()
    assert ">BAD" not in (out / "cds_sequences.fasta").read_text()
    assert "BAD\t" in (out / "cds_validation.tsv").read_text()


def test_embedded_orf_included(tmp_path):
    g = tmp_path / "a.gtf"
    g.write_text(_gtf(("c1", 1, 18, "+", "UL26", "T1"), ("c1", 7, 15, "+", "UL26.5", "T2")))
    f = tmp_path / "a.fa"
    f.write_text(">c1\nATGAAAATGCCCGGGTAA\n")
    out = ce.extract_cds(f, g)
    assert set(out) == {"UL26", "UL26.5"}


REAL_FA = Path("/project/dremel_lab/workflows/reference_data/fasta_gtf/hg38.fa")
VIRAL_GTF = Path(
    "/project/dremel_lab/GitRepos/hsv1-annotation/output/KT899744delRR/KT899744delRR.master.gtf"
)


@pytest.mark.skipif(not VIRAL_GTF.exists(), reason="master viral GTF absent")
def test_real_viral_orfs_valid():
    pytest.skip("real-data check not implemented yet")


@pytest.mark.skipif(not REAL_FA.exists(), reason="host FASTA absent")
def test_real_host_cds_plausible():
    pytest.skip("real-data check not implemented yet")
