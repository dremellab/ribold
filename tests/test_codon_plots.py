import itertools
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "codon"))

import plot_sequence_based as psb  # noqa: E402

PNGS = [
    "codon_frequency_host_vs_virus.png",
    "rscu_heatmap.png",
    "synonymous_codon_usage.png",
    "cai_distributions.png",
    "gc3_vs_cai.png",
    "codon_usage_pca.png",
]
STOPS = {"TAA", "TAG", "TGA"}
CODONS = [a + b + c for a, b, c in itertools.product("ACGT", repeat=3) if a + b + c not in STOPS]


def _write(path, header, rows):
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))


def make_indir(d, n_host=30, n_virus=8):
    rng = np.random.default_rng(1)
    genes = [(f"h{i}", "host") for i in range(n_host)] + [(f"v{i}", "virus") for i in range(n_virus)]
    _write(d / "gene_cai.tsv", ["gene_id", "source", "in_reference", "cai"],
           [(g, s, int(i % 5 == 0 and s == "host"), round(rng.uniform(0.3, 0.9), 3)) for i, (g, s) in enumerate(genes)])
    _write(d / "gene_gc_content.tsv", ["gene_id", "length", "gc", "gc3", "length_codons"],
           [(g, 900, round(rng.uniform(0.4, 0.7), 3), round(rng.uniform(0.3, 0.9), 3), 300) for g, _ in genes])
    fr = []
    for g, _ in genes:
        v = rng.random(61) + 0.1
        fr.append([g] + list(v / v.sum()))
    _write(d / "gene_codon_frequencies.tsv", ["gene_id"] + CODONS, fr)
    use = []
    for c in CODONS:
        h, v = rng.uniform(0.005, 0.03, 2)
        use.append((c, "X" + c[0], round(h, 4), round(v, 4), round(rng.uniform(0.2, 2.5), 3),
                    round(rng.uniform(0.2, 2.5), 3), round(float(np.log2(v / h)), 3)))
    use[3] = (use[3][0], use[3][1], "NA", "NA", "NA", "NA", "NA")
    _write(d / "host_vs_virus_codon_usage.tsv",
           ["codon", "amino_acid", "host_frequency", "virus_frequency", "host_rscu", "virus_rscu", "log2_freq_ratio"], use)


def test_all_plots(tmp_path):
    ind, out = tmp_path / "in", tmp_path / "out"
    ind.mkdir()
    make_indir(ind)
    assert psb.main(["--indir", str(ind), "--outdir", str(out)]) == 0
    for n in PNGS:
        assert (out / n).stat().st_size > 0


def test_no_virus(tmp_path):
    ind, out = tmp_path / "in", tmp_path / "out"
    ind.mkdir()
    make_indir(ind, n_virus=0)
    assert psb.main(["--indir", str(ind), "--outdir", str(out)]) == 0
    for n in PNGS:
        assert (out / n).stat().st_size > 0


def test_missing_input(tmp_path, capsys):
    (tmp_path / "in").mkdir()
    assert psb.main(["--indir", str(tmp_path / "in"), "--outdir", str(tmp_path / "o")]) != 0
    assert "not found" in capsys.readouterr().err


def test_pca_helper():
    x = np.random.default_rng(0).random((20, 61))
    scores, ratio = psb.pca(x, 2)
    assert scores.shape == (20, 2)
    assert ratio.shape == (2,)
    assert 0 < ratio.sum() <= 1 + 1e-9
    assert ratio[0] >= ratio[1]
