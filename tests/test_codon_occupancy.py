import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "codon"))

import codon_occupancy as co  # noqa: E402

M, I, D, N, S = 0, 1, 2, 3, 4


def test_psite_forward_and_reverse_simple():
    cig = [(M, 30)]
    assert co.psite_position(100, cig, False, 12) == 112
    # reverse: the 5' end is the right-most base (129), the offset walks left
    assert co.psite_position(100, cig, True, 12) == 117


def test_psite_across_splice_junction():
    cig = [(M, 10), (N, 500), (M, 20)]  # blocks 100-109 and 610-629
    assert co.psite_position(100, cig, False, 9) == 109
    assert co.psite_position(100, cig, False, 10) == 610
    assert co.psite_position(100, cig, True, 19) == 610
    assert co.psite_position(100, cig, True, 20) == 109


def test_psite_ignores_clips_and_insertions_and_counts_deletions():
    assert co.psite_position(100, [(S, 3), (M, 10), (I, 2), (M, 10)], False, 11) == 111
    assert co.psite_position(100, [(M, 5), (D, 2), (M, 10)], False, 6) == 106


def test_psite_offset_beyond_read_is_none():
    assert co.psite_position(100, [(M, 30)], False, 30) is None


def test_read_offsets(tmp_path):
    f = tmp_path / "o.tsv"
    f.write_text(
        "length\ttotal_percentage\tcorrected_offset_from_5\nM\n".replace("M\n", "")
        + "24\t1\t12\n25\t2\t\n26\t3\t12\n30\t4\t13\n40\t1\t14\n"
    )
    assert co.read_offsets(f, 25, 35) == {26: 12, 30: 13}


def test_cds_model_plus_and_minus_strand_with_introns():
    exons_plus = [("c", 101, 110, "+", "0"), ("c", 201, 215, "+", "0")]
    m = co.CdsModel("g", "c", "+", exons_plus, 0)
    assert m.length == 25
    assert m.offset(100) == 0 and m.offset(109) == 9 and m.offset(200) == 10 and m.offset(214) == 24
    assert m.offset(150) is None
    exons_minus = [("c", 101, 110, "-", "0"), ("c", 201, 215, "-", "0")]
    mm = co.CdsModel("g", "c", "-", exons_minus, 0)
    assert mm.offset(214) == 0 and mm.offset(200) == 14 and mm.offset(109) == 15 and mm.offset(100) == 24


def test_cds_model_phase_skip():
    m = co.CdsModel("g", "c", "+", [("c", 101, 112, "+", "2")], 2)
    assert m.length == 10 and m.offset(100) is None and m.offset(102) == 0


def test_index_finds_overlapping_cds_and_respects_strand():
    models = {
        "a": co.CdsModel("a", "v", "+", [("v", 1, 300, "+", "0")], 0),
        "b": co.CdsModel("b", "v", "+", [("v", 101, 200, "+", "0")], 0),
        "c": co.CdsModel("c", "v", "-", [("v", 1, 300, "-", "0")], 0),
    }
    idx = co.Index(models)
    assert idx.genes_at("v", "+", 150) == {"a", "b"}
    assert idx.genes_at("v", "+", 250) == {"a"}
    assert idx.genes_at("v", "-", 150) == {"c"}
    assert idx.genes_at("v", "+", 300) == set() and idx.genes_at("x", "+", 5) == set()


def test_assign_counts_frames_and_ambiguity():
    models = {
        "a": co.CdsModel("a", "v", "+", [("v", 1, 30, "+", "0")], 0),
        "b": co.CdsModel("b", "v", "+", [("v", 4, 33, "+", "0")], 0),  # same frame as a, shifted by 3
    }
    idx = co.Index(models)
    sites = {("v", "+", 6): 5, ("v", "+", 7): 2}  # 0-based: offset 6 in a (frame 0), 3 in b (frame 0); 7 is frame 1 in both
    frames, codons, ambiguous = co.assign(sites, models, idx)
    assert frames["a"] == [5, 2, 0] and frames["b"] == [5, 2, 0]
    assert codons["a"][2] == 5 and codons["b"][1] == 5
    assert ambiguous == 5


def test_occupancy_relative_density_and_sites():
    # 20 codons: GCT x19 then AAA; counts: 1 on every GCT, 21 on the AAA codon at index 19
    seq = "GCT" * 19 + "AAA"
    c = np.ones(20)
    c[19] = 21
    res = co.occupancy({"g": seq}, {"g": c}, {"g"}, "P", min_reads=10, excl_start=0, excl_end=0)
    mean = c.mean()
    assert res["AAA"]["occupancy"] == pytest.approx(21 / mean)
    assert res["GCT"]["occupancy"] == pytest.approx(1 / mean)
    # A site: the count at codon j is the P-site count at j - 1, so the high count shows one codon later
    ra = co.occupancy({"g": seq}, {"g": c}, {"g"}, "A", min_reads=10, excl_start=0, excl_end=0)
    assert "AAA" in ra and ra["AAA"]["occupancy"] == pytest.approx(1 / (c[:19].sum() / 20))


def test_occupancy_skips_genes_below_threshold_and_pause_score():
    seq = "GCT" * 10 + "GCC" * 10
    c = np.array([1.0] * 10 + [3.0] * 10)
    assert co.occupancy({"g": seq}, {"g": c}, {"g"}, "P", min_reads=1000, excl_start=0, excl_end=0) == {}
    res = co.occupancy({"g": seq}, {"g": c}, {"g"}, "P", min_reads=10, excl_start=0, excl_end=0)
    # GCC is three times GCT: log2(1.5 / mean(0.5, 1.5)) = log2(1.5)
    assert res["GCC"]["pause_score"] == pytest.approx(np.log2(1.5))
    assert res["GCT"]["pause_score"] == pytest.approx(np.log2(0.5))


def test_main_with_no_usable_reads_writes_empty_tables(tmp_path, monkeypatch):
    from collections import Counter

    cds = tmp_path / "seq"
    cds.mkdir()
    (cds / "cds_sequences.fasta").write_text(">g1\n" + "ATGGCT" * 20 + "\n")
    gtf = tmp_path / "a.gtf"
    gtf.write_text('c\tx\tCDS\t1\t120\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n')
    offsets = tmp_path / "o.tsv"
    offsets.write_text("length\tcorrected_offset_from_5\n")  # placeholder written for low-count samples
    monkeypatch.setattr(co, "count_psites", lambda bam, off: (Counter(), Counter(), Counter()))
    out = tmp_path / "out"
    co.main(["--bam", "x.bam", "--offsets", str(offsets), "--cds-dir", str(cds), "--gtf", str(gtf), "--outdir", str(out)])
    for name in ("footprint_length_distribution", "gene_psite_frames", "gene_codon_psite_counts", "codon_occupancy", "run_summary"):
        assert (out / f"{name}.tsv").exists()
    assert len((out / "codon_occupancy.tsv").read_text().splitlines()) == 1  # header only
    summary = dict(line.split("\t") for line in (out / "run_summary.tsv").read_text().splitlines()[1:])
    assert summary["psites_in_cds"] == "0" and summary["frame0_fraction_all_genes"] == "NA"
    assert summary["weak_periodicity"] == "NA"


def test_frac():
    assert co.frac([6, 2, 2]) == pytest.approx(0.6)
    assert co.frac([0, 0, 0]) is None


def test_main_per_length_frames_and_weak_flag(tmp_path, monkeypatch):
    from collections import Counter

    cds = tmp_path / "seq"
    cds.mkdir()
    (cds / "cds_sequences.fasta").write_text(">g1\n" + "ATGGCT" * 20 + "\n")
    gtf = tmp_path / "a.gtf"
    gtf.write_text('c\tx\tCDS\t1\t120\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n')
    offsets = tmp_path / "o.tsv"
    offsets.write_text("length\tcorrected_offset_from_5\n28\t12\n29\t12\n")
    # length 28: all in frame; length 29: spread over all three frames
    by_len = {28: Counter({("c", "+", 30): 6}), 29: Counter({("c", "+", 60): 2, ("c", "+", 61): 2, ("c", "+", 62): 2})}
    monkeypatch.setattr(co, "count_psites", lambda bam, off: (by_len, Counter({28: 6, 29: 6}), Counter({28: 6, 29: 6})))
    out = tmp_path / "out"
    co.main(["--bam", "x.bam", "--offsets", str(offsets), "--cds-dir", str(cds), "--gtf", str(gtf), "--outdir", str(out)])
    rows = [l.split("\t") for l in (out / "footprint_length_distribution.tsv").read_text().splitlines()[1:]]
    by = {r[0]: r for r in rows}
    assert float(by["28"][5]) == 1.0 and float(by["29"][5]) == pytest.approx(1 / 3)
    summary = dict(l.split("\t") for l in (out / "run_summary.tsv").read_text().splitlines()[1:])
    assert float(summary["frame0_fraction_all_genes"]) == pytest.approx(8 / 12)
    assert summary["weak_periodicity"] == "FALSE"
    co.main(["--bam", "x.bam", "--offsets", str(offsets), "--cds-dir", str(cds), "--gtf", str(gtf), "--outdir", str(out), "--min-frame0", "0.7"])
    summary = dict(l.split("\t") for l in (out / "run_summary.tsv").read_text().splitlines()[1:])
    assert summary["weak_periodicity"] == "TRUE"


def test_aggregate_compares_within_replicate(tmp_path):
    agg = pytest.importorskip("numpy") and __import__("codon_occupancy_aggregate")
    occ = tmp_path / "occ"
    man = ["sampleName\tgroupName"]
    codons = [("GCT", "A"), ("GCC", "A"), ("AAA", "K"), ("AAG", "K")]
    # occupancy per sample; rep1 and rep2 have different baselines, hpi8 doubles GCT in both
    base = {"1": [1.0, 1.0, 2.0, 1.0], "2": [3.0, 1.0, 1.0, 1.0]}
    for g in ("mock", "hpi8"):
        for rep in ("1", "2"):
            s = f"{g}_rep{rep}"
            man.append(f"{s}\t{g}")
            d = occ / s
            d.mkdir(parents=True)
            vals = list(base[rep])
            if g == "hpi8":
                vals[0] *= 2
            (d / "codon_occupancy.tsv").write_text(
                "organism\tsite\tcodon\tamino_acid\tn_occurrences\traw_count\toccupancy\tpause_score\n"
                + "".join(f"host\tA\t{c}\t{aa}\t10\t10\t{v}\tNA\n" for (c, aa), v in zip(codons, vals))
            )
            (d / "run_summary.tsv").write_text("metric\tvalue\nweak_periodicity\tFALSE\n")
    m = tmp_path / "samples.tsv"
    m.write_text("\n".join(man) + "\n")
    out = tmp_path / "out"
    agg.main(["--occupancy-dir", str(occ), "--manifest", str(m), "--outdir", str(out)])
    rows = [l.split("\t") for l in (out / "occupancy_vs_reference.tsv").read_text().splitlines()]
    hdr = rows[0]
    body = {r[3]: dict(zip(hdr, r)) for r in rows[1:]}
    # the 2x change on GCT is exactly 1 in log2 in each replicate, whatever the replicate baseline
    assert float(body["GCT"]["log2_ratio_rep1"]) == pytest.approx(1.0)
    assert float(body["GCT"]["log2_ratio_rep2"]) == pytest.approx(1.0)
    assert body["GCT"]["same_direction"] == "True" and float(body["GCC"]["mean_log2_ratio"]) == pytest.approx(0.0)
    assert (out / "replicate_concordance.tsv").exists() and (out / "occupancy_by_sample.tsv").exists()


def test_occupancy_te_slowness_and_partial(tmp_path):
    te = __import__("codon_occupancy_te")
    pause = {"GCT": 1.0, "GCC": -1.0}
    f = tmp_path / "c.tsv"
    f.write_text("gene_id\tGCT\tGCC\ng1\t3\t1\ng2\t0\t0\n")
    s = te.slowness(f, pause)
    assert s["g1"] == (pytest.approx((3 - 1) / 4), 4) and "g2" not in s
    rho, _ = te.spearman([1, 2, 3, 4, 5, 6], [2, 4, 6, 8, 10, 12])
    assert rho == pytest.approx(1.0)
    # x and y are both driven by z; once z is removed they are unrelated
    rng = np.random.default_rng(1)
    z = rng.normal(size=300)
    x = z + rng.normal(scale=0.3, size=300)
    y = z + rng.normal(scale=0.3, size=300)
    assert te.spearman(list(x), list(y))[0] > 0.8
    assert abs(te.partial_spearman(list(x), list(y), list(z))[0]) < 0.2


def test_codon_demand_shares_and_ratios(tmp_path):
    dm = __import__("codon_demand")
    from codon_metrics import SENSE

    counts = tmp_path / "c.tsv"
    cols = SENSE
    def row(g, **kw):
        return g + "\t" + "\t".join(str(kw.get(c, 0)) for c in cols) + "\n"
    counts.write_text("gene_id\t" + "\t".join(cols) + "\n" + row("h1", GCT=2, GCC=2) + row("v1", GCT=4))
    te = tmp_path / "te.tsv"
    te.write_text(
        "gene_id\torganism\tgroup\trna_mean_cpm\tribo_mean_cpm\n"
        "h1\thost\tmock\t10\t10\nv1\tHSV-1\tmock\t0\t0\n"
        "h1\thost\thpi8\t10\t1\nv1\tHSV-1\thpi8\t10\t30\n"
    )
    dem = dm.demand(te, counts)
    assert dem[("rna", "mock", "host")]["GCT"] == 20 and ("rna", "mock", "virus") not in dem
    assert dem[("rna", "hpi8", "combined")]["GCT"] == 20 + 40
    sup = dm.supply_table(dem, "mock", None)
    assert sup["GCT"] == pytest.approx(0.5) and sup["GCC"] == pytest.approx(0.5)
    rows = dm.ratios(dem, sup, ["mock", "hpi8"])
    by = {(r[0], r[1]): r for r in rows}
    assert by[("mock", "GCT")][5] == pytest.approx(0.0)  # reference group sits on the supply
    # hpi8 RNA demand: GCT 60, GCC 20 -> shares 0.75, 0.25; ratio to 0.5 is log2(1.5)
    assert by[("hpi8", "GCT")][5] == pytest.approx(np.log2(1.5))
    assert by[("hpi8", "GCC")][6] == pytest.approx(np.log2(0.5))


def test_weighted_sequence_metrics(tmp_path):
    dm = __import__("codon_demand")
    te = tmp_path / "te.tsv"
    te.write_text(
        "gene_id\torganism\tgroup\tcai\tgc3\tgc\trna_mean_cpm\tribo_mean_cpm\n"
        "v1\tHSV-1\thpi8\t0.4\t0.8\t0.6\t30\t0\n"
        "v2\tHSV-1\thpi8\t0.8\t0.9\t0.7\t10\t5\n"
        "v3\tHSV-1\thpi8\t0.2\t0.5\t0.5\t0\t0\n"
    )
    rows = {(r[0], r[1], r[2]): r for r in dm.weighted_metrics(te)}
    cai = rows[("hpi8", "virus", "cai")]
    assert cai[3] == 3 and cai[4] == pytest.approx((0.4 + 0.8 + 0.2) / 3)  # all ORFs, unweighted
    assert cai[5] == 2 and cai[6] == pytest.approx((0.4 * 30 + 0.8 * 10) / 40)
    assert cai[7] == 1 and cai[8] == pytest.approx(0.8)
