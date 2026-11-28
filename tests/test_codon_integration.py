import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "codon"))

import integration as ig  # noqa: E402

V = "KT899744delRR_"


def _metrics(ids):
    return {g: {"cai": 0.5, "gc3": 0.5, "gc": 0.5, "cds_length": 300} for g in ids}


def _te(ids, val=1.0):
    return {
        g: {"gene_name": g, "genome": "x", "te": {t: val for t in ig.GROUPS}} for g in ids
    }


def test_join_matched_unmatched_na():
    metrics = _metrics(["H1", "H2", V + "UL1"])
    te = _te(["H1", "H3", V + "UL1"])
    te["H1"]["te"]["hpi8"] = None
    rows, s = ig.build_integrated(metrics, te, {}, excluded=[])
    # H2 has a metric but no TE row: kept with NA; H3 has TE but no metric: dropped
    assert {r["gene_id"] for r in rows} == {"H1", "H2", V + "UL1"}
    assert len(rows) == 3 * len(ig.GROUPS)
    h1 = [r for r in rows if r["gene_id"] == "H1" and r["group"] == "hpi8"][0]
    assert h1["log2_te"] is None
    assert all(r["log2_te"] is None for r in rows if r["gene_id"] == "H2")
    assert s["metric_genes_not_in_te"] == ["H2"]
    assert s["te_genes_without_metric"] == ["H3"]
    assert s["genes_with_metric_and_te_row"] == 2
    assert {r["organism"] for r in rows} == {"host", "HSV-1"}


def test_join_excludes_nine_orfs():
    assert len(ig.EXCLUDED_ORFS) == 9
    ex = [V + n for n in ig.EXCLUDED_ORFS]
    ids = ["H1", V + "UL1"] + ex
    rows, s = ig.build_integrated(_metrics(ids), _te(ids), {}, excluded=ex)
    assert {r["gene_id"] for r in rows} == {"H1", V + "UL1"}
    assert sorted(s["excluded"]) == sorted(ex)
    assert V + "US9_uoORF" not in ig.excluded_ids()  # exact IDs only
    assert V + "US9" in ig.excluded_ids()


def test_spearman_known_value():
    rho, p = ig.spearman([1, 2, 3, 4, 5], [5, 6, 7, 8, 7])
    assert rho == pytest.approx(0.8207826816681233)
    rho, _ = ig.spearman([1, 2, 3, 4], [4, 3, 2, 1])
    assert rho == pytest.approx(-1.0)
    rho, _ = ig.spearman([1, 2, 3, 4], [1, 1, 1, 1])
    assert rho is None


def test_bootstrap_ci_reproducible():
    x = list(range(30))
    y = [v + (7 * v) % 5 for v in x]
    a = ig.bootstrap_ci(x, y, n_boot=200, seed=1)
    b = ig.bootstrap_ci(x, y, n_boot=200, seed=1)
    assert a == b and a[0] < a[1] <= 1.0


def test_bh_worked_example():
    # classic example: p = .01 .04 .03 .005 -> sorted .005 .01 .03 .04
    adj = ig.bh_adjust([0.01, 0.04, 0.03, 0.005])
    assert adj == pytest.approx([0.02, 0.04, 0.04, 0.02])
    adj = ig.bh_adjust([0.01, None, 0.5])
    assert adj[0] == pytest.approx(0.02) and adj[1] is None and adj[2] == pytest.approx(0.5)


def test_quartile_strata_thresholds():
    vals = {f"g{i}": float(i) for i in range(1, 9)}  # 1..8
    high, low, q1, q3 = ig.quartile_strata(vals)
    assert (q1, q3) == pytest.approx((2.75, 6.25))
    assert sorted(high) == ["g7", "g8"] and sorted(low) == ["g1", "g2"]


def test_host_virus_like_requires_both_above_p75():
    host = {f"h{i}": {"cai": i / 10, "gc3": i / 10} for i in range(1, 11)}
    host["hx"] = {"cai": 0.99, "gc3": 0.1}  # high CAI only
    like = ig.virus_like_host_genes(host)
    assert "hx" not in like
    assert set(like) == {"h9", "h10"}


def test_ols_recovers_coefficients_and_vif():
    x1 = [0, 1, 2, 3, 4, 5, 6, 7]
    x2 = [1, 0, 1, 0, 2, 1, 0, 3]
    y = [1 + 2 * a - 3 * b for a, b in zip(x1, x2)]
    fit = ig.ols(y, {"x1": x1, "x2": x2})
    assert fit["coef"]["x1"] == pytest.approx(2.0)
    assert fit["coef"]["x2"] == pytest.approx(-3.0)
    assert fit["coef"]["intercept"] == pytest.approx(1.0)
    v = ig.vifs({"x1": x1, "x2": x1})
    assert v["x1"] > 1e6 or v["x1"] == float("inf")
    v = ig.vifs({"x1": x1, "x2": x2})
    assert 1 <= v["x1"] < 3
