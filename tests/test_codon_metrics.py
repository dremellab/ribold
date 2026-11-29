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
