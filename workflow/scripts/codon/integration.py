#!/usr/bin/env python3
"""Integrate codon metrics with translation efficiency (TE).

Exploratory associations only; nothing here is causal. Produces the D1 to D5
analyses (ribold#13). Assumes the HSV-1 time course groups mock, hpi2, hpi4, hpi6, hpi8.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy import stats

VIRUS_PREFIX = "KT899744delRR_"
GROUPS = ["mock", "hpi2", "hpi4", "hpi6", "hpi8"]
METRICS = ["cai", "gc3", "gc", "cds_length"]
# ORFs flagged in the codon module; excluded pending the decision in ribold#15.
EXCLUDED_ORFS = [
    "IRL2.5",
    "IRL2_dORF",
    "ORF-O",
    "UL20.5",
    "UL25.4",
    "US11.5",
    "US2.6",
    "US5_dORF",
    "US9",
]
EXCLUSION_REASON = "pending decision in ribold#15"


def excluded_ids() -> list[str]:
    return [VIRUS_PREFIX + n for n in EXCLUDED_ORFS]


def organism_of(gene_id: str) -> str:
    return "HSV-1" if gene_id.startswith(VIRUS_PREFIX) else "host"


def _num(v: str | None) -> float | None:
    if v is None or v in ("", "NA", "NaN", "nan"):
        return None
    x = float(v)
    return x if np.isfinite(x) else None


def read_table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_metrics(seq_dir: Path) -> dict[str, dict]:
    """Per-gene CAI, GC, GC3 and CDS length from the sequence-based module."""
    out: dict[str, dict] = {}
    for r in read_table(Path(seq_dir) / "gene_gc_content.tsv"):
        out[r["gene_id"]] = {
            "gc": _num(r["gc"]),
            "gc3": _num(r["gc3"]),
            "cds_length": _num(r["length"]),
            "cai": None,
        }
    for r in read_table(Path(seq_dir) / "gene_cai.tsv"):
        if r["gene_id"] in out:
            out[r["gene_id"]]["cai"] = _num(r["cai"])
    return out


def load_te(te_matrix: Path) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for r in read_table(te_matrix):
        if r["gene_id"] in out:
            raise ValueError(f"duplicate gene_id in TE matrix: {r['gene_id']}")
        out[r["gene_id"]] = {
            "gene_name": r["gene_name"],
            "genome": r["genome"],
            "te": {g: _num(r.get(f"te_{g}")) for g in GROUPS},
        }
    return out


def load_cpm(te_by_group: Path) -> dict[tuple[str, str], tuple[float | None, float | None]]:
    return {
        (r["gene_id"], r["group"]): (_num(r["ribo_mean_cpm"]), _num(r["rna_mean_cpm"]))
        for r in read_table(te_by_group)
    }


def build_integrated(
    metrics: dict[str, dict],
    te: dict[str, dict],
    cpm: dict[tuple[str, str], tuple[float | None, float | None]],
    excluded: list[str],
) -> tuple[list[dict], dict]:
    """D1: one row per codon-metric gene and group; missing TE is kept as None.

    Genes with a metric but no TE row are kept with NA TE. TE genes without a
    codon metric are not in the table but are listed in the summary.
    """
    ex = set(excluded)
    summary = {
        "excluded": sorted(ex & (set(metrics) | set(te))),
        "metric_genes_not_in_te": sorted(g for g in metrics if g not in te and g not in ex),
        "te_genes_without_metric": sorted(g for g in te if g not in metrics and g not in ex),
    }
    kept = sorted(g for g in metrics if g not in ex)
    summary["genes_with_metric_and_te_row"] = sum(1 for g in kept if g in te)
    rows = []
    for g in kept:
        m = metrics[g]
        t = te.get(g)
        for grp in GROUPS:
            ribo, rna = cpm.get((g, grp), (None, None))
            rows.append(
                {
                    "gene_id": g,
                    "gene_name": t["gene_name"] if t else g,
                    "organism": organism_of(g),
                    "group": grp,
                    "cai": m["cai"],
                    "gc3": m["gc3"],
                    "gc": m["gc"],
                    "cds_length": m["cds_length"],
                    "log2_te": t["te"][grp] if t else None,
                    "ribo_mean_cpm": ribo,
                    "rna_mean_cpm": rna,
                }
            )
    return rows, summary


# ---------------------------------------------------------------- statistics


def _pairs(x, y):
    p = [(a, b) for a, b in zip(x, y) if a is not None and b is not None]
    return np.array([a for a, _ in p], float), np.array([b for _, b in p], float)


def _rho(x: np.ndarray, y: np.ndarray) -> float | None:
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return None
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    return float(np.corrcoef(rx, ry)[0, 1])


def spearman(x, y) -> tuple[float | None, float | None]:
    """Spearman rho and two-sided p (t approximation); None if undefined."""
    x, y = _pairs(x, y)
    r = _rho(x, y)
    if r is None:
        return None, None
    n = len(x)
    if abs(r) >= 1.0:
        return r, 0.0
    t = r * math.sqrt((n - 2) / (1 - r * r))
    return r, float(2 * stats.t.sf(abs(t), n - 2))


def bootstrap_ci(x, y, n_boot: int = 2000, seed: int = 1) -> tuple[float | None, float | None]:
    """Percentile bootstrap 95% CI of Spearman rho with a fixed seed."""
    x, y = _pairs(x, y)
    if len(x) < 3:
        return None, None
    rng = np.random.default_rng(seed)
    rhos = []
    for _ in range(n_boot):
        i = rng.integers(0, len(x), len(x))
        r = _rho(x[i], y[i])
        if r is not None:
            rhos.append(r)
    if not rhos:
        return None, None
    lo, hi = np.percentile(rhos, [2.5, 97.5])
    return float(lo), float(hi)


def bh_adjust(pvals: list[float | None]) -> list[float | None]:
    """Benjamini-Hochberg adjusted p-values; None entries are ignored."""
    idx = [i for i, p in enumerate(pvals) if p is not None]
    m = len(idx)
    order = sorted(idx, key=lambda i: pvals[i])
    out: list[float | None] = [None] * len(pvals)
    running = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        running = min(running, pvals[i] * m / rank)
        out[i] = running
    return out


def correlations(rows: list[dict], n_boot: int = 2000, seed: int = 1) -> list[dict]:
    """D2: Spearman rho of log2 TE vs each metric, by organism and group."""
    res = []
    for org in ("host", "HSV-1"):
        for grp in GROUPS:
            sub = [r for r in rows if r["organism"] == org and r["group"] == grp]
            for met in METRICS:
                x = [r[met] for r in sub]
                y = [r["log2_te"] for r in sub]
                rho, p = spearman(x, y)
                lo, hi = bootstrap_ci(x, y, n_boot, seed)
                res.append(
                    {
                        "organism": org,
                        "group": grp,
                        "metric": met,
                        "n": len(_pairs(x, y)[0]),
                        "rho": rho,
                        "ci_low": lo,
                        "ci_high": hi,
                        "p": p,
                    }
                )
    adj = bh_adjust([r["p"] for r in res])
    for r, a in zip(res, adj):
        r["p_adj_bh"] = a
    return res


def ols(y, X: dict[str, list[float]]) -> dict:
    """Plain least squares with an intercept (numpy); t-based 95% CIs."""
    names = list(X)
    A = np.column_stack([np.ones(len(y))] + [np.asarray(X[k], float) for k in names])
    yy = np.asarray(y, float)
    beta, *_ = np.linalg.lstsq(A, yy, rcond=None)
    n, k = A.shape
    resid = yy - A @ beta
    dof = n - k
    out = {"n": n, "coef": {}, "se": {}, "ci": {}, "p": {}, "r2": None}
    tot = float(((yy - yy.mean()) ** 2).sum())
    out["r2"] = 1 - float(resid @ resid) / tot if tot > 0 else None
    if dof > 0:
        sigma2 = float(resid @ resid) / dof
        cov = sigma2 * np.linalg.pinv(A.T @ A)
        se = np.sqrt(np.diag(cov))
        tcrit = stats.t.ppf(0.975, dof)
    for j, nm in enumerate(["intercept"] + names):
        out["coef"][nm] = float(beta[j])
        if dof > 0:
            out["se"][nm] = float(se[j])
            out["ci"][nm] = (float(beta[j] - tcrit * se[j]), float(beta[j] + tcrit * se[j]))
            tv = beta[j] / se[j] if se[j] > 0 else float("inf")
            out["p"][nm] = float(2 * stats.t.sf(abs(tv), dof))
    return out


def vifs(X: dict[str, list[float]]) -> dict[str, float]:
    """Variance inflation factor of each predictor, 1 / (1 - R2) on the others."""
    out = {}
    for k in X:
        others = {o: X[o] for o in X if o != k}
        if not others:
            out[k] = 1.0
            continue
        r2 = ols(X[k], others)["r2"]
        out[k] = float("inf") if r2 is None or r2 >= 1 - 1e-12 else 1.0 / (1.0 - r2)
    return out


# --------------------------------------------------------------- regression

VIF_THRESHOLD = 5.0


def _complete(rows: list[dict], cols: list[str]) -> list[dict]:
    return [r for r in rows if all(r.get(c) is not None for c in cols)]


def regression(rows: list[dict]) -> list[dict]:
    """D3: log2 TE ~ CAI + GC3 + log10(CDS length) + organism, per group.

    If CAI and GC3 are collinear (VIF above threshold), CAI-only and GC3-only
    models are added. A sensitivity model adds log2 mean RNA CPM.
    """
    out: list[dict] = []
    for grp in GROUPS:
        sub = _complete([r for r in rows if r["group"] == grp], ["log2_te", "cai", "gc3", "cds_length"])
        if len(sub) < 10:
            continue
        orgs = {r["organism"] for r in sub}

        def preds(use: list[str], data: list[dict]) -> dict[str, list[float]]:
            p: dict[str, list[float]] = {}
            for u in use:
                if u == "log10_cds_length":
                    p[u] = [math.log10(r["cds_length"]) for r in data]
                elif u == "organism_HSV1":
                    p[u] = [1.0 if r["organism"] == "HSV-1" else 0.0 for r in data]
                elif u == "log2_rna_cpm":
                    p[u] = [math.log2(r["rna_mean_cpm"]) for r in data]
                else:
                    p[u] = [r[u] for r in data]
            return p

        org = ["organism_HSV1"] if len(orgs) > 1 else []
        base = ["cai", "gc3", "log10_cds_length"] + org
        models = [("full", base, sub)]
        if max(vifs(preds(base, sub)).values()) > VIF_THRESHOLD:
            models.append(("cai_only", [c for c in base if c != "gc3"], sub))
            models.append(("gc3_only", [c for c in base if c != "cai"], sub))
        rna = [r for r in sub if r["rna_mean_cpm"] is not None and r["rna_mean_cpm"] > 0]
        if len({r["organism"] for r in rna}) > 1 or not org:
            models.append(("full_plus_rna_cpm", base + ["log2_rna_cpm"], rna))
        for name, use, data in models:
            if len(data) < len(use) + 3:
                continue
            X = preds(use, data)
            fit = ols([r["log2_te"] for r in data], X)
            v = vifs(X)
            for term in ["intercept"] + use:
                out.append(
                    {
                        "group": grp,
                        "model": name,
                        "term": term,
                        "n": fit["n"],
                        "coef": fit["coef"][term],
                        "se": fit["se"].get(term),
                        "ci_low": fit["ci"][term][0] if term in fit["ci"] else None,
                        "ci_high": fit["ci"][term][1] if term in fit["ci"] else None,
                        "p": fit["p"].get(term),
                        "vif": v.get(term),
                        "r2": fit["r2"],
                    }
                )
    return out


MIN_GENES_ORG_MODEL = 30


def organism_regression(rows: list[dict], min_n: int = MIN_GENES_ORG_MODEL) -> list[dict]:
    """Per-organism, per-group RNA-abundance sensitivity for the CAI effect.

    organism_base: log2 TE ~ CAI + GC3 + log10 CDS length.
    organism_plus_rna: the same plus log2 mean RNA CPM, on genes with RNA CPM > 0.
    organism_gc3_base / organism_gc3_plus_rna: same designs with GC3 as the focal term.
    Groups below min_n genes get one row with a "too few" note and no fit.
    """
    out: list[dict] = []
    for org in ("host", "HSV-1"):
        for grp in GROUPS:
            sub = _complete(
                [r for r in rows if r["organism"] == org and r["group"] == grp],
                ["log2_te", "cai", "gc3", "cds_length"],
            )
            rna = [r for r in sub if r["rna_mean_cpm"] is not None and r["rna_mean_cpm"] > 0]
            for name, data, extra, focal in (
                ("organism_base", sub, [], "cai"),
                ("organism_plus_rna", rna, ["log2_rna_cpm"], "cai"),
                ("organism_gc3_base", sub, [], "gc3"),
                ("organism_gc3_plus_rna", rna, ["log2_rna_cpm"], "gc3"),
            ):
                key = {"organism": org, "group": grp, "model": name, "n": len(data)}
                if len(data) < min_n:
                    none = dict.fromkeys(("coef", "se", "ci_low", "ci_high", "p", "vif", "r2"))
                    out.append({**key, **none, "term": focal, "note": f"too few (n={len(data)} < {min_n})"})
                    continue
                X = {
                    "cai": [r["cai"] for r in data],
                    "gc3": [r["gc3"] for r in data],
                    "log10_cds_length": [math.log10(r["cds_length"]) for r in data],
                }
                if extra:
                    X["log2_rna_cpm"] = [math.log2(r["rna_mean_cpm"]) for r in data]
                fit = ols([r["log2_te"] for r in data], X)
                v = vifs(X)
                # GC3-focal models report only the focal term; the design is the
                # same as the CAI models, which already list every term.
                terms = [focal] if focal == "gc3" else ["intercept"] + list(X)
                for term in terms:
                    ci = fit["ci"].get(term, (None, None))
                    out.append(
                        {
                            **key,
                            "term": term,
                            "coef": fit["coef"][term],
                            "se": fit["se"].get(term),
                            "ci_low": ci[0],
                            "ci_high": ci[1],
                            "p": fit["p"].get(term),
                            "vif": v.get(term),
                            "r2": fit["r2"],
                            "note": "",
                        }
                    )
    return out


# ------------------------------------------------------------ stratification


def quartile_strata(vals: dict[str, float]) -> tuple[list[str], list[str], float, float]:
    """Genes at or above Q3 (high) and at or below Q1 (low) of the values."""
    if not vals:
        return [], [], float("nan"), float("nan")
    arr = np.array(list(vals.values()), float)
    q1, q3 = (float(v) for v in np.percentile(arr, [25, 75]))
    high = sorted(g for g, v in vals.items() if v >= q3)
    low = sorted(g for g, v in vals.items() if v <= q1)
    if q1 >= q3:  # all values tied: no separate high and low groups
        return [], [], q1, q3
    return high, low, q1, q3


def virus_like_host_genes(host: dict[str, dict]) -> list[str]:
    """Host genes with CAI and GC3 both strictly above the host 75th percentile."""
    ok = {g: m for g, m in host.items() if m["cai"] is not None and m["gc3"] is not None}
    if not ok:
        return []
    c75 = float(np.percentile([m["cai"] for m in ok.values()], 75))
    g75 = float(np.percentile([m["gc3"] for m in ok.values()], 75))
    return sorted(g for g, m in ok.items() if m["cai"] > c75 and m["gc3"] > g75)


def wilcoxon_effect(a: list[float], b: list[float]) -> dict:
    """Wilcoxon rank-sum (Mann-Whitney U) test with rank-biserial effect size."""
    if len(a) < 2 or len(b) < 2:
        return {"n_a": len(a), "n_b": len(b), "median_a": None, "median_b": None, "U": None, "p": None, "rank_biserial": None}
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    return {
        "n_a": len(a),
        "n_b": len(b),
        "median_a": float(np.median(a)),
        "median_b": float(np.median(b)),
        "U": float(u),
        "p": float(p),
        "rank_biserial": float(2 * u / (len(a) * len(b)) - 1),
    }


def stratification(rows: list[dict]) -> dict:
    """D4: viral high/low TE at hpi8; host genes with viral-like codon usage."""
    res: dict = {"tests": []}
    v8 = {
        r["gene_id"]: r
        for r in rows
        if r["organism"] == "HSV-1" and r["group"] == "hpi8" and r["log2_te"] is not None
    }
    high, low, q1, q3 = quartile_strata({g: r["log2_te"] for g, r in v8.items()})
    res.update(q1=q1, q3=q3, high=[v8[g] for g in high], low=[v8[g] for g in low])
    for met in ("cai", "gc3"):
        a = [v8[g][met] for g in high if v8[g][met] is not None]
        b = [v8[g][met] for g in low if v8[g][met] is not None]
        res["tests"].append(
            {"analysis": "viral_high_vs_low_TE_hpi8", "group": "hpi8", "variable": met, **wilcoxon_effect(a, b)}
        )
    host_m = {}
    for r in rows:
        if r["organism"] == "host" and r["gene_id"] not in host_m and r["cai"] is not None:
            host_m[r["gene_id"]] = r
    like = set(virus_like_host_genes(host_m))
    res["host_like"] = like
    res["host_all"] = host_m
    for grp in GROUPS:
        sub = [r for r in rows if r["organism"] == "host" and r["group"] == grp and r["log2_te"] is not None and r["cai"] is not None]
        a = [r["log2_te"] for r in sub if r["gene_id"] in like]
        b = [r["log2_te"] for r in sub if r["gene_id"] not in like]
        res["tests"].append(
            {"analysis": "host_viral_like_vs_other", "group": grp, "variable": "log2_te", **wilcoxon_effect(a, b)}
        )
    return res


# --------------------------------------------------------------- time course


def timecourse(rows: list[dict], n_boot: int = 2000, seed: int = 1) -> list[dict]:
    """D5: correlation per time point, and again on genes with TE at all time points.

    "All time points" means every group in which the organism has any TE value
    (HSV-1 has no TE in mock, so its common set spans hpi2 to hpi8).
    """
    out = []
    for org in ("host", "HSV-1"):
        sub = [r for r in rows if r["organism"] == org]
        have = [g for g in GROUPS if any(r["log2_te"] is not None for r in sub if r["group"] == g)]
        te_by_gene: dict[str, set] = {}
        for r in sub:
            if r["log2_te"] is not None:
                te_by_gene.setdefault(r["gene_id"], set()).add(r["group"])
        common = {g for g, s in te_by_gene.items() if set(have) <= s}
        for met in METRICS:
            for grp in GROUPS:
                a = [r for r in sub if r["group"] == grp]
                c = [r for r in a if r["gene_id"] in common]
                rho_a, _ = spearman([r[met] for r in a], [r["log2_te"] for r in a])
                rho_c, p_c = spearman([r[met] for r in c], [r["log2_te"] for r in c])
                lo, hi = bootstrap_ci([r[met] for r in c], [r["log2_te"] for r in c], n_boot, seed)
                out.append(
                    {
                        "organism": org,
                        "metric": met,
                        "group": grp,
                        "n_all": len(_pairs([r[met] for r in a], [r["log2_te"] for r in a])[0]),
                        "rho_all": rho_a,
                        "n_common": len(_pairs([r[met] for r in c], [r["log2_te"] for r in c])[0]),
                        "rho_common": rho_c,
                        "ci_low_common": lo,
                        "ci_high_common": hi,
                        "p_common": p_c,
                        "rho_change": None if rho_a is None or rho_c is None else rho_c - rho_a,
                    }
                )
    adj = bh_adjust([r["p_common"] for r in out])
    for r, a in zip(out, adj):
        r["p_adj_bh_common"] = a
    return out


# ------------------------------------------------------------------- summary

CAVEATS = [
    (
        "compositional_effect",
        "Host TE uses library-size normalization; viral reads (up to ~90% of Ribo-seq CDS reads at hpi8) change the denominator, so host TE shifts over time for reasons unrelated to host gene regulation.",
    ),
    ("few_viral_genes", "Only a few hundred viral CDSs are valid and fewer have TE at each time point; n is reported in every test."),
    ("length_confounding", "Short CDSs have noisier TE; log10 CDS length is a covariate in the regression."),
    ("not_causal", "Correlation is not causation; CAI and TE may both reflect expression level, so RNA CPM is a covariate in the sensitivity model."),
    ("no_viral_mock_te", "HSV-1 has no TE in mock (no viral reads); viral mock tests have n = 0."),
    ("te_input", "TE matrix used as given (min_count already applied by the TE step); not re-filtered."),
]


def build_summary(rows: list[dict], te: dict[str, dict], metrics: dict[str, dict], jsummary: dict, te_path: str) -> list[dict]:
    """Gene counts at each step, the excluded ORFs and the caveat notes."""
    S: list[dict] = []

    def add(step, item, organism, value, note=""):
        S.append({"step": step, "item": item, "organism": organism, "value": value, "note": note})

    orgs = ("host", "HSV-1")
    cnt = lambda ids, o: sum(1 for g in ids if organism_of(g) == o)  # noqa: E731
    add("input", "te_matrix", "all", te_path)
    for o in orgs:
        add("input", "te_matrix_genes", o, cnt(te, o))
    for o in orgs:
        add("input", "codon_metric_genes", o, cnt(metrics, o))
    ex = jsummary["excluded"]
    for g in ex:
        add("excluded", g, "HSV-1", "excluded", EXCLUSION_REASON)
    add("excluded", "n_excluded_orfs", "HSV-1", len(ex), EXCLUSION_REASON)
    ex_m = sum(1 for g in ex if g in metrics)
    ex_t = sum(1 for g in ex if g in te)
    add("excluded", "excluded_with_codon_metric", "HSV-1", ex_m, "0 expected: these ORFs fail CDS validation in the codon module")
    add("excluded", "excluded_in_te_matrix", "HSV-1", ex_t)
    genes = {r["gene_id"] for r in rows}
    for o in orgs:
        n_m = cnt(metrics, o) - sum(1 for g in ex if g in metrics and organism_of(g) == o)
        n_t = cnt(genes, o)
        add("join", "codon_metric_genes_after_exclusion", o, n_m)
        add("join", "genes_in_integrated_table", o, n_t)
        add("join", "with_te_row", o, sum(1 for g in genes if organism_of(g) == o and g in te))
        add("join", "codon_metric_genes_not_in_te_matrix", o, cnt(jsummary["metric_genes_not_in_te"], o))
        add("join", "te_genes_without_codon_metric", o, cnt(jsummary["te_genes_without_metric"], o), "non-coding or CDS failed validation")
        add("check", "metric_genes_after_exclusion == with_te_row + not_in_te", o, "ok" if n_m == n_t == cnt([g for g in genes if g in te], o) + cnt(jsummary["metric_genes_not_in_te"], o) else "FAIL")
        add(
            "check",
            "te_matrix_genes == excluded + with_te_row + te_without_metric",
            o,
            "ok"
            if cnt(te, o) == cnt([g for g in ex if g in te], o) + cnt([g for g in genes if g in te], o) + cnt(jsummary["te_genes_without_metric"], o)
            else "FAIL",
        )
    for o in orgs:
        for grp in GROUPS:
            sub = [r for r in rows if r["organism"] == o and r["group"] == grp]
            add("tested", f"genes_with_te_{grp}", o, sum(1 for r in sub if r["log2_te"] is not None))
            add("tested", f"genes_with_te_and_cai_gc3_length_{grp}", o, len(_complete(sub, ["log2_te", "cai", "gc3", "cds_length"])))
    for k, text in CAVEATS:
        add("caveat", k, "all", text)
    return S


# ------------------------------------------------------------------- output


def fmt(v) -> str:
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return str(v).lower()
    if isinstance(v, float):
        return "NA" if math.isnan(v) else format(v, ".6g")
    return str(v)


def write_tsv(path: Path, rows: list[dict], cols: list[str]) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r.get(c)) for c in cols) + "\n")


def plot_stratification_cai(high: list[float], low: list[float], p: float | None, path: Path) -> dict:
    """Boxplot of CAI for high- and low-TE HSV-1 genes, with n and the Mann-Whitney p."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = [f"High TE\nn={len(high)}", f"Low TE\nn={len(low)}"]
    p_text = "Mann-Whitney p = " + ("NA" if p is None else format(p, ".2g"))
    fig, ax = plt.subplots(figsize=(4, 5))
    ax.boxplot([high, low], tick_labels=labels, showfliers=True)
    ax.set_ylabel("CAI")
    ax.set_title("HSV-1 genes, hpi8")
    ax.text(0.5, 0.97, p_text, transform=ax.transAxes, ha="center", va="top")
    fig.tight_layout()
    fig.savefig(path, dpi=120, metadata={"Software": None})
    plt.close(fig)
    return {"labels": labels, "p_text": p_text}
