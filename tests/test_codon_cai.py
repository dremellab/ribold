import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "codon"))

import cai  # noqa: E402

REF = {"r1": "GCTGCTGCTGCCAAAAAAAAGTAA", "r2": "GCTGCTAAAAAA"}


def test_weights_max_is_one():
    w = cai.build_weights(REF)
    assert w["GCT"] == 1.0
    assert math.isclose(w["GCC"], 1 / 5)
    assert w["AAA"] == 1.0


def test_cai_one_for_top_codons_only():
    w = cai.build_weights(REF)
    assert math.isclose(cai.cai("GCTAAAGCT", w), 1.0)


def test_cai_below_one_with_rare_codon():
    w = cai.build_weights(REF)
    assert cai.cai("GCCAAA", w) < 1.0


def test_cai_ignores_stop_met_trp():
    w = cai.build_weights(REF)
    assert "ATG" not in w and "TGG" not in w
    assert math.isclose(cai.cai("ATGTGGGCTTAA", w), 1.0)


def test_cai_nan_when_no_scorable_codons():
    w = cai.build_weights(REF)
    assert math.isnan(cai.cai("ATGTAA", w))


def test_select_reference_top_n():
    cpm = {"A": 5.0, "B": 9.0, "C": 1.0}
    assert cai.select_reference(cpm, 2, exclude=set()) == ["B", "A"]
    assert cai.select_reference(cpm, 2, exclude={"B"}) == ["A", "C"]


COUNTS = Path("/project/dremel_lab/workflows/reference_data/fasta_gtf/hg38.gtf")


@pytest.mark.skipif(not COUNTS.exists(), reason="host reference/GSE59717 counts absent")
def test_real_reference_has_500_genes_none_viral():
    pytest.skip("real-data check not implemented yet")
