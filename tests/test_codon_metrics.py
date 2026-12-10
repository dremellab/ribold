import math

import pytest
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "codon"))

import codon_metrics as cm  # noqa: E402


def test_counts_exclude_stops():
    c = cm.count_codons("ATGAAATAA")
    assert c["ATG"] == 1 and c["AAA"] == 1
    assert "TAA" not in c or c.get("TAA", 0) == 0
    assert sum(c.values()) == 2


def test_rscu_one_when_equal():
    seq = "CTTCTCCTACTGTTATTG"  # six Leu codons once each
    r = cm.rscu(cm.count_codons(seq))
    for cod in ["CTT", "CTC", "CTA", "CTG", "TTA", "TTG"]:
        assert math.isclose(r[cod], 1.0)


def test_rscu_excludes_met_trp_and_stops():
    r = cm.rscu(cm.count_codons("ATGTGGTAAGCT"))
    assert "ATG" not in r and "TGG" not in r
    for s in ("TAA", "TAG", "TGA"):
        assert s not in r


def test_frequencies_sum_to_one():
    f = cm.frequencies(cm.count_codons("AAAAAAGCT"))
    assert math.isclose(sum(f.values()), 1.0)
    assert math.isclose(f["AAA"], 2 / 3)


def test_gc_gc3():
    gc, gc3 = cm.gc_gc3("GCCATT")
    assert math.isclose(gc, 3 / 6)
    assert math.isclose(gc3, 1 / 2)


def test_gc_gc3_excludes_terminal_stop():
    gc, gc3 = cm.gc_gc3("ATGGCCTGA")
    assert gc == pytest.approx(4 / 6)
    assert gc3 == pytest.approx(1.0)  # 2/3 if the stop were counted


def test_stop_codons_counted_separately():
    assert cm.count_stop_codons("ATGAAATAA") == {"TAA": 1}
    assert cm.count_stop_codons("ATGAAA") == {}


def test_aa_composition_sums_to_one():
    comp = cm.aa_composition(cm.count_codons("GCCGCTAAAAAA"))
    assert comp["A"] == pytest.approx(0.5) and comp["K"] == pytest.approx(0.5)
    assert sum(comp.values()) == pytest.approx(1.0)
    assert len(comp) == 20
    assert cm.aa_composition(cm.count_codons("")) == {}


def test_main_writes_64_codon_counts_codon_length_and_aa_composition(tmp_path):
    fa = tmp_path / "cds.fa"
    fa.write_text(">g1\nATGGCCAAATAA\n")
    assert cm.main(["--fasta", str(fa), "--outdir", str(tmp_path)]) == 0
    head, row = (tmp_path / "gene_codon_counts.tsv").read_text().splitlines()
    cols = head.split("\t")
    assert len(cols) == 1 + 64 and cols[-3:] == ["TAA", "TAG", "TGA"]
    assert dict(zip(cols, row.split("\t")))["TAA"] == "1"
    gc = (tmp_path / "gene_gc_content.tsv").read_text().splitlines()
    assert gc[0].split("\t")[-1] == "length_codons" and gc[1].split("\t")[-1] == "3"
    aa = (tmp_path / "gene_amino_acid_composition.tsv").read_text().splitlines()
    assert len(aa[0].split("\t")) == 21 and len(aa) == 2
