import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "codon"))

import compare_distributions as cd  # noqa: E402


def test_composition_only_amino_acid_difference():
    # one codon per amino acid in each set, so synonymous choice cannot differ
    host = {"h": "GCCAAA"}
    virus = {"v": "GCCAAAAAA"}
    rows = {r["term"]: r["value"] for r in cd.composition_effects(host, virus) if r["analysis"] == "log2_ratio_decomposition"}
    assert rows["amino_acid_composition_share"] == pytest.approx(1.0)
    assert rows["synonymous_choice_share"] == pytest.approx(0.0, abs=1e-12)


def test_composition_only_synonymous_difference():
    host = {"h": "GCCGCCGCCGCTAAAAAA"}
    virus = {"v": "GCTGCTGCTGCCAAAAAA"}  # same amino acids, different synonymous choice
    res = cd.composition_effects(host, virus)
    d = {(r["analysis"], r["term"]): r["value"] for r in res}
    assert d[("log2_ratio_decomposition", "synonymous_choice_share")] == pytest.approx(1.0)
    assert d[("log2_ratio_decomposition", "amino_acid_composition_share")] == pytest.approx(0.0, abs=1e-12)
    # GCC vs GCT: the difference is entirely explained by the third base
    assert d[("synonymous_log2_ratio_by_third_base", "r2_third_base")] == pytest.approx(1.0)
    assert d[("synonymous_log2_ratio_by_third_base", "mean_log2_ratio_C_ending")] < 0 < d[("synonymous_log2_ratio_by_third_base", "mean_log2_ratio_T_ending")]


def test_decomposition_shares_sum_to_one():
    host = {"h": "ATGGCCGCTAAAGAAGAGTTTTAA"}
    virus = {"v": "ATGGCTGCCAAGGAAGAGTTCTTCTAA"}
    d = {r["term"]: r["value"] for r in cd.composition_effects(host, virus) if r["analysis"] == "log2_ratio_decomposition"}
    assert d["amino_acid_composition_share"] + d["synonymous_choice_share"] + d["covariance_share"] == pytest.approx(1.0)


def test_metric_comparison_orders_and_adjusts():
    host = {f"h{i}": {"cai": 0.8 + i / 1000, "gc": 0.5, "gc3": 0.6, "length_codons": 300.0} for i in range(20)}
    virus = {f"v{i}": {"cai": 0.5 + i / 1000, "gc": 0.7, "gc3": 0.8, "length_codons": 250.0} for i in range(10)}
    rows = {r["metric"]: r for r in cd.metric_comparison(host, virus)}
    assert rows["cai"]["rank_biserial"] == pytest.approx(1.0)  # every host value above every viral one
    assert rows["gc3"]["rank_biserial"] == pytest.approx(-1.0)
    assert rows["cai"]["p_adj_bh"] >= rows["cai"]["p"]
    assert rows["cai"]["n_host"] == 20 and rows["cai"]["n_virus"] == 10


def test_metric_comparison_handles_missing_virus():
    host = {"h": {"cai": 0.8, "gc": 0.5, "gc3": 0.6, "length_codons": 300.0}}
    rows = cd.metric_comparison(host, {})
    assert all(r["p"] is None for r in rows)
