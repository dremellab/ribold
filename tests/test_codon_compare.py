import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "codon"))

import compare_host_virus as cmp  # noqa: E402


def test_compare_rows():
    host = {"H1": "GCTGCTGCT", "H2": "GCTGCT"}
    virus = {"V1": "GCCGCCGCC"}
    rows = cmp.compare(host, virus)
    gct = next(r for r in rows if r["codon"] == "GCT")
    gcc = next(r for r in rows if r["codon"] == "GCC")
    assert gct["host_frequency"] == 1.0 and gct["virus_frequency"] == 0.0
    assert gcc["virus_frequency"] == 1.0
    assert gct["host_rscu"] > gct["virus_rscu"]
    assert gct["amino_acid"] == "A"
    assert not any(r["codon"] in ("TAA", "TAG", "TGA") for r in rows)


def test_main_writes_table(tmp_path):
    (tmp_path / "h.fa").write_text(">H1\nGCTGCT\n")
    (tmp_path / "v.fa").write_text(">V1\nGCCGCC\n")
    out = tmp_path / "o.tsv"
    cmp.main(["--host", str(tmp_path / "h.fa"), "--virus", str(tmp_path / "v.fa"), "--out", str(out)])
    assert out.read_text().startswith("codon\tamino_acid")
