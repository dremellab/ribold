import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import _alignment_summary as als  # noqa: E402

STAR_LOG = """\
                          Number of input reads |\t600
                   Uniquely mapped reads number |\t300
        Number of reads mapped to multiple loci |\t0
        Number of reads mapped to too many loci |\t100
   Number of reads unmapped: too many mismatches |\t50
             Number of reads unmapped: too short |\t140
                 Number of reads unmapped: other |\t10
"""

BOWTIE2_LOG = """\
perl: warning: Setting locale failed.
1000 reads; of these:
  1000 (100.00%) were unpaired; of these:
    600 (60.00%) aligned 0 times
    380 (38.00%) aligned exactly 1 time
    20 (2.00%) aligned >1 times
40.00% overall alignment rate
"""


def _results(tmp_path, paired=False, low_counts=False):
    res = tmp_path / "results"
    s = "s1"
    (res / s / "trim").mkdir(parents=True)
    (res / s / "contaminants").mkdir(parents=True)
    (res / s / "star").mkdir(parents=True)
    (res / "ribowaltz" / s).mkdir(parents=True)
    (res / "counts").mkdir(parents=True)

    before = {"total_reads": 2400 if paired else 1200}
    if paired:
        before["read2_mean_length"] = 50
    (res / s / "trim" / f"{s}.fastp.json").write_text(
        json.dumps(
            {
                "summary": {"before_filtering": before},
                "adapter_cutting": {"adapter_trimmed_reads": 900},
                "filtering_result": {
                    "low_quality_reads": 150,
                    "too_many_N_reads": 10,
                    "too_short_reads": 40,
                },
            }
        )
    )
    (res / s / "contaminants" / f"{s}.bowtie2.log").write_text(BOWTIE2_LOG)
    (res / s / "star" / f"{s}.Log.final.out").write_text(STAR_LOG)
    (res / s / "star" / f"{s}.idxstats.tsv").write_text(
        "chr1\t1000\t250\t0\nchrR\t44000\t20\t0\nNC_1\t150000\t30\t0\n*\t0\t0\t300\n"
    )
    if low_counts:
        offsets = "length\ttotal_percentage\tcorrected_offset_from_5\tsample\n"
        frames = "sample\tframe\tn_psites\tpct\tstatus\ns1\t0\tNA\tNA\tlow_counts\n"
    else:
        offsets = (
            "length\ttotal_percentage\tcorrected_offset_from_5\tsample\n"
            "28\t40.5\t12\ts1\n29\t30.1\t12\ts1\n"
        )
        frames = (
            "sample\tframe\tn_psites\tpct\tstatus\n"
            "s1\t0\t150\t75.0\tok\ns1\t1\t30\t15.0\tok\ns1\t2\t20\t10.0\tok\n"
        )
    (res / "ribowaltz" / s / f"{s}.psite_offsets.tsv").write_text(offsets)
    (res / "ribowaltz" / s / f"{s}.frame_summary.tsv").write_text(frames)

    fc = res / "counts" / "ribold_cds_counts.featureCounts.summary"
    fc.write_text("Status\ts1\nAssigned\t240\nUnassigned_NoFeatures\t50\nUnassigned_Ambiguity\t10\n")
    counts = res / "counts" / "ribold_cds_counts.tsv"
    counts.write_text("gene_id\ts1\nH1\t200\nV1\t30\nV2\t10\n")

    fa = tmp_path / "virus.fa"
    fa.write_text(">NC_1 some virus\nACGT\n")
    gtf = tmp_path / "virus.gtf"
    gtf.write_text(
        "#header\n"
        'NC_1\tsrc\tCDS\t1\t9\t.\t+\t0\tgene_id "V1"; transcript_id "t1";\n'
        'NC_1\tsrc\tCDS\t20\t29\t.\t+\t0\tgene_id "V2"; transcript_id "t2";\n'
    )
    return res, fc, counts, fa, gtf


def _run(tmp_path, **kw):
    res, fc, counts, fa, gtf = _results(tmp_path, **kw)
    out = tmp_path / "alignmentqc" / "alignment_summary.tsv"
    rc = als.main(
        [
            "--results-dir", str(res),
            "--samples", "s1",
            "--rdna-contig", "chrR",
            "--extra", "virus", str(fa), str(gtf),
            "--fc-summary", str(fc),
            "--counts", str(counts),
            "--output", str(out),
        ]
    )  # fmt: skip
    assert rc == 0
    with out.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 1
    return rows[0]


def test_counts_each_step(tmp_path):
    row = _run(tmp_path)
    assert row["library_type"] == "SE"
    assert row["raw_reads"] == "1200"
    assert row["removed_low_quality"] == "160"
    assert row["trimmed_reads"] == "1000"
    assert row["contaminant_reads"] == "400"
    assert row["clean_reads"] == "600"
    assert row["uniquely_mapped"] == "300"
    assert row["unmapped_too_short"] == "140"
    assert row["pct_unique_of_clean"] == "50.00"


def test_splits_host_rdna_and_extra_genomes(tmp_path):
    row = _run(tmp_path)
    assert row["host_mapped"] == "250"
    assert row["chrR_mapped"] == "20"
    assert row["virus_mapped"] == "30"
    assert row["host_cds"] == "200"
    assert row["virus_cds"] == "40"
    assert row["cds_assigned"] == "240"
    assert row["pct_virus_cds"] == "16.67"


def test_ribowaltz_columns(tmp_path):
    row = _run(tmp_path)
    assert row["top_read_length"] == "28"
    assert row["psite_offset"] == "12"
    assert row["cds_psites"] == "200"
    assert row["top_frame_pct"] == "75.0"
    assert row["ribowaltz_status"] == "ok"


def test_ribowaltz_low_counts_gives_na(tmp_path):
    row = _run(tmp_path, low_counts=True)
    assert row["top_read_length"] == "NA"
    assert row["top_frame_pct"] == "NA"
    assert row["ribowaltz_status"] == "low_counts"


def test_paired_end_reports_pairs(tmp_path):
    row = _run(tmp_path, paired=True)
    assert row["library_type"] == "PE"
    assert row["raw_reads"] == "1200"


def test_multiqc_table(tmp_path):
    res, fc, counts, fa, gtf = _results(tmp_path)
    mqc = tmp_path / "alignmentqc" / "alignment_summary_mqc.tsv"
    als.main(
        [
            "--results-dir", str(res),
            "--samples", "s1",
            "--rdna-contig", "chrR",
            "--extra", "virus", str(fa), str(gtf),
            "--fc-summary", str(fc),
            "--counts", str(counts),
            "--output", str(tmp_path / "full.tsv"),
            "--mqc-output", str(mqc),
        ]
    )  # fmt: skip
    lines = mqc.read_text().splitlines()
    assert lines[0].startswith("# id:")
    assert 'plot_type: "table"' in mqc.read_text()
    assert "#     pct_contaminant:\n#         format: \"{:,.2f}\"" in mqc.read_text()
    table = [ln for ln in lines if not ln.startswith("#")]
    header = table[0].split("\t")
    assert header[0] == "Sample"
    assert header.index("chrR_mapped") == header.index("host_mapped") + 1
    assert "virus_mapped" in header and "pct_virus_cds" in header
    assert table[1].split("\t")[0] == "s1"
