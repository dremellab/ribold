import math
import os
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


# Real-data inputs; override with RIBOLD_TEST_* environment variables. The tests are
# skipped when a file is missing.
def _real(var: str, default: str) -> Path:
    return Path(os.environ.get(var, default))


HOST_GTF = _real("RIBOLD_TEST_HOST_GTF", "/project/dremel_lab/workflows/reference_data/fasta_gtf/hg38.gtf")
HOST_FA = _real("RIBOLD_TEST_HOST_FA", "/project/dremel_lab/workflows/reference_data/fasta_gtf/hg38.fa")
COUNTS = _real("RIBOLD_TEST_COUNTS", "/scratch/cud2td/analysis/GSE59717_BK012101/results/counts/cds_counts_matrix.tsv")
VIRAL_GTF = _real(
    "RIBOLD_TEST_VIRAL_GTF",
    "/project/dremel_lab/GitRepos/hsv1-annotation/output/KT899744delRR/KT899744delRR.master.gtf",
)
VIRAL_FA = _real(
    "RIBOLD_TEST_VIRAL_FA",
    "/project/dremel_lab/GitRepos/hsv1-annotation/sources/KT899744delRR/KT899744delRR.fa",
)
REAL = [HOST_GTF, HOST_FA, COUNTS, VIRAL_GTF, VIRAL_FA]


@pytest.fixture(scope="module")
def real_run(tmp_path_factory):
    import statistics

    import cds_extract as ce
    import codon_metrics as cm

    out = tmp_path_factory.mktemp("real")
    host = {g: r["seq"] for g, r in ce.extract_cds(HOST_FA, HOST_GTF).items()
            if not ce.validate_cds(r["seq"])}
    virus = {g: r["seq"] for g, r in ce.extract_cds(VIRAL_FA, VIRAL_GTF).items()
             if g.startswith("KT899744delRR_") and not ce.validate_cds(r["seq"])}
    ref = cai.run(host, virus, COUNTS, ["mock_rep1", "mock_rep2"], 500, out)
    w = cai.build_weights({g: host[g] for g in ref})
    return {"ref": ref, "host": host, "virus": virus, "w": w,
            "median": statistics.median, "cm": cm}


@pytest.mark.skipif(not all(p.exists() for p in REAL), reason="real reference files absent")
def test_real_reference_500_none_viral(real_run):
    assert len(real_run["ref"]) == 500
    assert len(set(real_run["ref"])) == 500
    assert not any(g.startswith("KT899744delRR_") for g in real_run["ref"])


@pytest.mark.skipif(not all(p.exists() for p in REAL), reason="real reference files absent")
def test_real_gc3_cai_medians_reported(real_run, capsys):
    cm, med, w = real_run["cm"], real_run["median"], real_run["w"]
    out = {}
    for name in ("host", "virus"):
        seqs = real_run[name]
        out[name] = (
            med([cm.gc_gc3(s)[1] for s in seqs.values()]),
            med([cai.cai(s, w) for s in seqs.values()]),
        )
    with capsys.disabled():
        print("\nmedian GC3 / CAI:", out)
    assert all(0 < v < 1 for pair in out.values() for v in pair)  # sanity only


def test_spearman_nan_for_fewer_than_two_values():
    assert math.isnan(cai.spearman([], []))
    assert math.isnan(cai.spearman([1.0], [1.0]))


def test_read_mean_cpm_rejects_zero_count_column(tmp_path):
    f = tmp_path / "c.tsv"
    f.write_text("gene_id\tm1\tm2\nA\t0\t5\nB\t0\t5\n")
    with pytest.raises(ValueError, match="m1"):
        cai.read_mean_cpm(f, ["m1", "m2"])


def test_run_fails_when_counts_ids_do_not_match_gtf(tmp_path):
    f = tmp_path / "c.tsv"
    f.write_text("gene_id\tm1\nENSG1\t10\nENSG2\t20\n")
    with pytest.raises(ValueError, match="no CAI reference genes"):
        cai.run({"ENSG1.5": "ATGGCC"}, {}, f, ["m1"], 2, tmp_path / "out")


def test_write_sensitivity_table(tmp_path):
    res = {"n_small": 2, "overlap": 2, "top20_shared": 1, "viral_spearman": 0.5, "host_spearman": float("nan"),
           "top20_small": ["v1", "v2"], "top20_large": ["v2"]}
    out = tmp_path / "s.tsv"
    cai.write_sensitivity(res, 2, 4, out)
    rows = dict(line.split("\t") for line in out.read_text().splitlines()[1:])
    assert rows["reference_n_large"] == "4" and rows["host_cai_rank_spearman"] == "NA"
    assert rows["top20_viral_small"] == "v1;v2"
