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


def test_valid_cds_preferred_over_longer_invalid(tmp_path):
    g = tmp_path / "a.gtf"
    g.write_text(_gtf(("c1", 1, 10, "+", "G", "T1"), ("c1", 1, 9, "+", "G", "T2")))
    f = tmp_path / "a.fa"
    f.write_text(">c1\nATGAAACCCG\n")
    assert ce.extract_cds(f, g)["G"]["transcript_id"] == "T2"


def test_non_protein_coding_transcripts_skipped(tmp_path):
    g = tmp_path / "a.gtf"
    g.write_text(
        'c1\tx\tCDS\t1\t9\t.\t+\t0\tgene_id "G"; transcript_id "T"; transcript_type "lncRNA";\n'
    )
    f = tmp_path / "a.fa"
    f.write_text(">c1\nATGAAACCC\n")
    assert ce.extract_cds(f, g) == {}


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


def test_validate_checks_last_full_codon_when_length_off():
    assert ce.validate_cds("ATGAAATAGA") == ["length_not_multiple_of_3", "internal_stop"]


def test_assemble_names_missing_contig():
    with pytest.raises(ValueError, match="chrX"):
        ce.assemble([("chrX", 1, 6, "+", 0)], {"chr1": "ATGAAA"})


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


HOST_GTF = Path("/project/dremel_lab/workflows/reference_data/fasta_gtf/hg38.gtf")
VIRAL_GTF = Path(
    "/project/dremel_lab/GitRepos/hsv1-annotation/output/KT899744delRR/KT899744delRR.master.gtf"
)
VIRAL_FA = Path(
    "/project/dremel_lab/GitRepos/hsv1-annotation/sources/KT899744delRR/KT899744delRR.fa"
)


@pytest.mark.skipif(
    not (VIRAL_GTF.exists() and VIRAL_FA.exists()), reason="viral reference files absent"
)
def test_real_viral_orfs(capsys):
    cds = ce.extract_cds(VIRAL_FA, VIRAL_GTF)
    cds = {g: r for g, r in cds.items() if g.startswith("KT899744delRR_")}
    bad = {g: ce.validate_cds(r["seq"]) for g, r in cds.items() if ce.validate_cds(r["seq"])}
    valid = len(cds) - len(bad)
    with capsys.disabled():
        print(f"\nHSV-1 ORFs: {len(cds)}, valid CDS: {valid}, failing: {sorted(bad)}")
    assert len(cds) > 250
    # every exported viral CDS is free of internal stops; failures are annotation
    # issues and are reported in cds_validation.tsv
    assert all("internal_stop" not in ce.validate_cds(r["seq"]) for g, r in cds.items() if g not in bad)
    assert valid > 0.9 * len(cds)


GENOME = {"c1": "ACGTACGTACGTACGTACGT"}


def test_assemble_plus_strand_first_segment_phase_trims_start():
    exons = [("c1", 11, 16, "+", "0"), ("c1", 1, 6, "+", "1")]
    assert ce.assemble(exons, GENOME) == "CGTAC" + "GTACGT"


def test_assemble_minus_strand_first_segment_is_highest_coordinate():
    # reading order: (11,16) first, so its phase of 1 trims the first base
    exons = [("c1", 1, 6, "-", "0"), ("c1", 11, 16, "-", "1")]
    assert ce.assemble(exons, GENOME) == "CGTACGTACGT"


@pytest.mark.parametrize("phase", [".", "0", None])
def test_assemble_unknown_or_zero_phase_unchanged(phase):
    plus = [("c1", 1, 6, "+", phase), ("c1", 11, 16, "+", phase)]
    assert ce.assemble(plus, GENOME) == "ACGTAC" + "GTACGT"
    minus = [("c1", 1, 6, "-", phase), ("c1", 11, 16, "-", phase)]
    assert ce.assemble(minus, GENOME) == "ACGTACGTACGT"
