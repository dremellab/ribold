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


def test_regression_correlations_summary_and_cli(tmp_path):
    import random

    import run_integration

    rnd = random.Random(3)
    ids = [f"H{i}" for i in range(40)] + [V + f"G{i}" for i in range(15)] + [V + "US9"]
    metrics, te_rows = {}, []
    for g in ids:
        cai = rnd.random()
        metrics[g] = {"cai": cai, "gc3": 0.5 * cai + 0.5 * rnd.random(), "gc": rnd.random(), "cds_length": 300 + rnd.randint(0, 900)}
    d = tmp_path / "seq"
    d.mkdir()
    (d / "gene_gc_content.tsv").write_text(
        "gene_id\tlength\tgc\tgc3\n" + "".join(f"{g}\t{m['cds_length']}\t{m['gc']}\t{m['gc3']}\n" for g, m in metrics.items())
    )
    (d / "gene_cai.tsv").write_text(
        "gene_id\tsource\tin_reference\tcai\n" + "".join(f"{g}\tx\t0\t{m['cai']}\n" for g, m in metrics.items())
    )
    cols = [f"te_{g}" for g in ig.GROUPS]
    lines = ["gene_id\tgene_name\tgenome\t" + "\t".join(cols)]
    cpm = ["gene_id\tgene_name\tgenome\tgroup\tribo_mean_cpm\trna_mean_cpm"]
    for g in ids + ["NOMETRIC"]:
        m = metrics.get(g, {"cai": 0.5})
        vals = ["NA" if (g.startswith(V) and k == 0) else f"{m['cai'] * 2 + rnd.random():.4f}" for k in range(5)]
        lines.append(f"{g}\t{g}\tx\t" + "\t".join(vals))
        for grp in ig.GROUPS:
            cpm.append(f"{g}\t{g}\tx\t{grp}\t{rnd.random() * 10 + 1}\t{rnd.random() * 10 + 1}")
    (tmp_path / "te_matrix.tsv").write_text("\n".join(lines) + "\n")
    (tmp_path / "te_by_group.tsv").write_text("\n".join(cpm) + "\n")
    out = tmp_path / "out"
    assert run_integration.main(["--te-matrix", str(tmp_path / "te_matrix.tsv"), "--codon-dir", str(d), "--outdir", str(out), "--n-boot", "50", "--no-plots"]) == 0
    summ = ig.read_table(out / "integration_summary.tsv")
    assert not [r for r in summ if r["value"] == "FAIL"]
    assert any(r["item"] == "n_excluded_orfs" and r["value"] == "1" for r in summ)
    corr = ig.read_table(out / "codon_TE_correlations.tsv")
    hm = next(r for r in corr if r["organism"] == "host" and r["group"] == "hpi8" and r["metric"] == "cai")
    assert float(hm["rho"]) > 0.5 and hm["n"] == "40"
    vm = next(r for r in corr if r["organism"] == "HSV-1" and r["group"] == "mock" and r["metric"] == "cai")
    assert vm["n"] == "0" and vm["rho"] == "NA"
    assert any(r["term"] == "cai" for r in ig.read_table(out / "regression_results.tsv"))
    again = tmp_path / "out2"
    run_integration.main(["--te-matrix", str(tmp_path / "te_matrix.tsv"), "--codon-dir", str(d), "--outdir", str(again), "--n-boot", "50", "--no-plots"])
    for f in out.iterdir():
        assert f.read_text() == (again / f.name).read_text()


def _org_rows(n, org="host", grp="hpi8", zero_rna=0, seed=5):
    import random

    rnd = random.Random(seed)
    rows = []
    for i in range(n):
        lr = rnd.gauss(3, 1)  # log2 RNA CPM drives both CAI and TE
        rna = 0.0 if i < zero_rna else 2**lr
        rows.append(
            {
                "gene_id": f"{org}{i}",
                "organism": org,
                "group": grp,
                "cai": 0.1 * lr + rnd.gauss(0, 0.02),
                "gc3": rnd.random(),
                "gc": rnd.random(),
                "cds_length": 300 + rnd.randint(0, 900),
                "log2_te": 2.0 * lr + rnd.gauss(0, 0.3),
                "rna_mean_cpm": rna,
            }
        )
    return rows


def _cai(res, org, grp, model):
    return next(
        r for r in res if r["organism"] == org and r["group"] == grp and r["model"] == model and r["term"] == "cai"
    )


def test_org_rna_covariate_absorbs_cai():
    res = ig.organism_regression(_org_rows(300))
    base = _cai(res, "host", "hpi8", "organism_base")
    rna = _cai(res, "host", "hpi8", "organism_plus_rna")
    assert abs(base["coef"]) > 5
    assert abs(rna["coef"]) < 1.5 and rna["p"] > 0.01
    assert base["n"] == 300 and rna["n"] == 300
    assert all(rna[k] is not None for k in ("se", "ci_low", "ci_high", "vif", "r2"))


def test_org_min_n_rule_reports_too_few():
    res = ig.organism_regression(_org_rows(29))
    r = _cai(res, "host", "hpi8", "organism_base")
    assert r["coef"] is None and "too few" in r["note"]
    assert "too few" in _cai(res, "host", "hpi8", "organism_plus_rna")["note"]
    assert _cai(ig.organism_regression(_org_rows(30)), "host", "hpi8", "organism_base")["coef"] is not None
    # a group with no genes at all is reported too (HSV-1 mock)
    assert _cai(res, "HSV-1", "mock", "organism_base")["n"] == 0


def test_org_rna_positive_filter():
    res = ig.organism_regression(_org_rows(40, zero_rna=15))
    assert _cai(res, "host", "hpi8", "organism_base")["n"] == 40
    assert _cai(res, "host", "hpi8", "organism_plus_rna")["n"] == 25
    # 25 < 30 after the filter: too few for the RNA model only
    res = ig.organism_regression(_org_rows(40, zero_rna=11))
    assert _cai(res, "host", "hpi8", "organism_plus_rna")["n"] == 29
    assert "too few" in _cai(res, "host", "hpi8", "organism_plus_rna")["note"]


def _gc3_rows(n, seed=8):
    import random

    rnd = random.Random(seed)
    rows = _org_rows(n, seed=seed)
    for r in rows:
        r["gc3"] = rnd.random()  # independent of RNA CPM
        r["log2_te"] += 3.0 * r["gc3"]
    return rows


def _gc3(res, org, grp, model):
    return next(
        r for r in res if r["organism"] == org and r["group"] == grp and r["model"] == model and r["term"] == "gc3"
    )


def test_gc3_focal_recovers_planted_effect_independent_of_rna():
    res = ig.organism_regression(_gc3_rows(400))
    base = _gc3(res, "host", "hpi8", "organism_gc3_base")
    rna = _gc3(res, "host", "hpi8", "organism_gc3_plus_rna")
    assert base["coef"] == pytest.approx(3.0, abs=0.3)
    assert rna["coef"] == pytest.approx(base["coef"], abs=0.2)
    assert all(rna[k] is not None for k in ("se", "ci_low", "ci_high", "p", "vif", "r2"))
    assert base["n"] == rna["n"] == 400
    # existing CAI rows are unchanged
    assert _cai(res, "host", "hpi8", "organism_base")["coef"] is not None


def test_gc3_focal_min_n_and_rna_filter():
    res = ig.organism_regression(_gc3_rows(29))
    assert "too few" in _gc3(res, "host", "hpi8", "organism_gc3_base")["note"]
    assert _gc3(res, "HSV-1", "mock", "organism_gc3_plus_rna")["n"] == 0
    rows = _gc3_rows(40)
    for r in rows[:15]:
        r["rna_mean_cpm"] = 0.0
    res = ig.organism_regression(rows)
    assert _gc3(res, "host", "hpi8", "organism_gc3_base")["n"] == 40
    assert _gc3(res, "host", "hpi8", "organism_gc3_plus_rna")["n"] == 25
    assert "too few" in _gc3(res, "host", "hpi8", "organism_gc3_plus_rna")["note"]


def test_plot_stratification_cai(tmp_path):
    high = [0.7, 0.72, 0.68, 0.75, 0.71]
    low = [0.6, 0.62, 0.58]
    out = tmp_path / "box.png"
    info = ig.plot_stratification_cai(high, low, 2.49874e-07, out)
    assert out.exists() and out.stat().st_size > 0
    assert info["labels"] == ["High TE\nn=5", "Low TE\nn=3"]
    assert info["p_text"] == "Mann-Whitney p = 2.5e-07"
    info = ig.plot_stratification_cai(high, low, None, tmp_path / "b2.png")
    assert info["p_text"] == "Mann-Whitney p = NA"


def test_quartile_strata_empty_and_tied():
    assert ig.quartile_strata({})[:2] == ([], [])
    high, low, q1, q3 = ig.quartile_strata({"a": 1.0, "b": 1.0, "c": 1.0})
    assert (high, low) == ([], []) and q1 == q3


def test_virus_like_host_genes_empty():
    assert ig.virus_like_host_genes({}) == []
    assert ig.virus_like_host_genes({"g": {"cai": None, "gc3": 0.5}}) == []


def test_num_treats_non_finite_as_missing():
    for v in ("", "NA", "NaN", "Inf", "-Inf", "inf", None):
        assert ig._num(v) is None
    assert ig._num("1.5") == 1.5
