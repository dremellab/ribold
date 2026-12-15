import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import s3_transfer_ribold as s3  # noqa: E402


def _touch(root, rel):
    p = root / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("x")


def test_gather_files_maps_expected_outputs(tmp_path):
    kept = {
        "samples.tsv": "config/samples.tsv",
        "config.yaml": "config/config.yaml",
        "results/alignmentqc/alignment_summary.tsv": "qc/alignment_summary.tsv",
        "results/multiqc/multiqc_report.html": "qc/multiqc_report.html",
        "results/multiqc/multiqc_report_data/x.txt": "qc/multiqc_data/x.txt",
        "results/counts/ribold_cds_counts.tsv": "counts/ribold_cds_counts.tsv",
        "results/te/te_by_group.tsv": "te/te_by_group.tsv",
        "results/codon_analysis/demand/a.tsv": "codon_analysis/demand/a.tsv",
        "results/ribowaltz/s1/s1.frame_summary.tsv": "ribowaltz/s1/s1.frame_summary.tsv",
    }
    skipped = [
        "results/s1/star/s1.Aligned.sortedByCoord.out.bam",
        "results/s1/contaminants/s1.clean.fastq.gz",
        "config/other.yaml",
    ]
    for rel in [*kept, *skipped]:
        _touch(tmp_path, rel)
    assert dict(s3.gather_files(tmp_path)) == kept


def test_storage_class():
    assert s3.get_storage_class("bams/a.bam", "GLACIER_IR", "GLACIER") == "GLACIER"
    assert s3.get_storage_class("te/a.tsv", "GLACIER_IR", "GLACIER") == "GLACIER_IR"


def test_dry_run_builds_s3_paths(tmp_path, capsys):
    _touch(tmp_path, "samples.tsv")
    rc = s3.run_transfer(tmp_path, "RIBOLD", "set1", "b", "_HTS", "GLACIER_IR", "GLACIER", dry_run=True)
    assert rc == 0
    assert "s3://b/_HTS/RIBOLD/set1/config/samples.tsv" in capsys.readouterr().out
