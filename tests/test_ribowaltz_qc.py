import csv
import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "_ribowaltz_qc.R"
GTF = (
    ROOT / "tests" / "data" / "actb_gapdh.fixed.gtf"
)  # GENCODE v38 ACTB + GAPDH, run through _fix_gtf.py
SIF = Path(
    os.environ.get("RIBOWALTZ_SIF", f"/scratch/{os.environ['USER']}/sif/ribowaltz.sif")
)
PLOTS = [
    "length_distribution",
    "frame_psite_region",
    "metaprofile_start_stop",
    "region_psite",
]
OFFSET = 12  # P-site offset from the read 5' end used to place synthetic reads

pytestmark = pytest.mark.skipif(
    shutil.which("apptainer") is None or not SIF.exists(),
    reason="needs apptainer and the riboWaltz SIF",
)


def rw(tmp_path, *args):
    cmd = [
        "apptainer",
        "exec",
        "--bind",
        f"{tmp_path},{ROOT}",
        str(SIF),
        "Rscript",
        str(SCRIPT),
        *map(str, args),
    ]
    return subprocess.run(cmd, capture_output=True, text=True)


@pytest.fixture(scope="module")
def annotation(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("annot")
    tsv = tmp / "annotation.tsv"
    res = rw(tmp, "annotation", f"gtf={GTF}", f"out={tsv}")
    assert res.returncode == 0, res.stderr
    with open(tsv) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert {r["transcript"] for r in rows} == {
        "ENST00000229239.10",
        "ENST00000646664.1",
    }
    return tsv, rows


def write_bam(tmp_path, rows, n_reads):
    """Transcriptome BAM with reads whose P-site (5' end + OFFSET) is in frame 0 of the CDS."""
    sam = tmp_path / "s.sam"
    lines = ["@HD\tVN:1.6\tSO:unsorted"]
    lines += [f"@SQ\tSN:{r['transcript']}\tLN:{r['l_tr']}" for r in rows]
    i = 0
    while i < n_reads:
        for r in rows:
            l_utr5, l_cds = int(r["l_utr5"]), int(r["l_cds"])
            # every 4th read sits on the start codon, like the initiation peak in real data;
            # psite() derives offsets from reads spanning the start codon and needs a local
            # maximum there, so 1 in 5 start-codon reads is shifted by +/-1 nt
            step = i // len(rows)
            codon = 0 if step % 4 == 0 else step % (l_cds // 3 - 12)
            jitter = (
                (0, 0, 0, 0, 0, 0, 0, 0, 1, -1)[(step // 4) % 10] if codon == 0 else 0
            )
            for length in (28, 29, 29, 30):  # 29 nt dominant; exact ties break psite()
                pos = l_utr5 + 1 + 3 * codon - OFFSET + jitter  # 1-based leftmost
                if pos < 1:
                    continue
                lines.append(
                    f"r{i}\t0\t{r['transcript']}\t{pos}\t255\t{length}M\t*\t0\t0\t{'A' * length}\t{'I' * length}\tNH:i:1"
                )
                i += 1
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "s.bam"
    script = f'Rsamtools::asBam("{sam}", "{tmp_path / "s"}", indexDestination=FALSE, overwrite=TRUE)'
    res = subprocess.run(
        [
            "apptainer",
            "exec",
            "--bind",
            str(tmp_path),
            str(SIF),
            "Rscript",
            "-e",
            script,
        ],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr
    return bam


def read_frames(outdir):
    with open(outdir / "s1.frame_summary.tsv") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_low_count_path_writes_placeholders(tmp_path, annotation):
    tsv, rows = annotation
    bam = write_bam(tmp_path, rows, 10)
    outdir = tmp_path / "out"
    res = rw(
        tmp_path,
        "qc",
        f"tx_bam={bam}",
        f"annotation={tsv}",
        "sample=s1",
        f"outdir={outdir}",
    )
    assert res.returncode == 0, res.stderr
    frames = read_frames(outdir)
    assert [f["frame"] for f in frames] == ["0", "1", "2"]
    assert all(f["status"] == "low_counts" for f in frames)
    assert (outdir / "s1.psite_offsets.tsv").exists()
    for p in PLOTS:
        assert (outdir / f"s1.{p}.png").stat().st_size > 0
        assert (outdir / f"s1.{p}.pdf").stat().st_size > 0


def test_periodic_reads_give_frame0_and_offset(tmp_path, annotation):
    tsv, rows = annotation
    bam = write_bam(tmp_path, rows, 3000)
    outdir = tmp_path / "out"
    res = rw(
        tmp_path,
        "qc",
        f"tx_bam={bam}",
        f"annotation={tsv}",
        "sample=s1",
        f"outdir={outdir}",
    )
    assert res.returncode == 0, res.stderr
    frames = read_frames(outdir)
    assert all(f["status"] == "ok" for f in frames)
    assert float(frames[0]["pct"]) > 90
    with open(outdir / "s1.psite_offsets.tsv") as f:
        offsets = list(csv.DictReader(f, delimiter="\t"))
    assert {int(o["corrected_offset_from_5"]) for o in offsets} == {OFFSET}
    for p in PLOTS:
        assert (outdir / f"s1.{p}.png").stat().st_size > 0
