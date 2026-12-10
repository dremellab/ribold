import gzip
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

from _trim_cmds import fastp_commands, min_reads_guard, trim_mode  # noqa: E402

FASTP_IMAGE = "docker://staphb/fastp:0.24.1"  # same tag as config/config.yaml
INS = "ATGGCTAGCTAGGATCCGATCGATCGTACG"  # 30 nt
ADAPTER = "AGATCGGAAGAGCACACGTCT"
ADAPTER_R2 = "AGATCGGAAGAGCGTCGTGT"
# fixed filler for inserts of other lengths
LONG = "GATTACACCGGTTAACGCGTATGCATCGAGCTCAAGCTTGGATCCATGCA"

TRIM = {
    "adapter_sequence": ADAPTER,
    "adapter_sequence_r2": "auto",
    "trim_front": 0,
    "trim_tail": 0,
    "min_len": 20,
    "max_len": 40,
    "qualified_quality_phred": 15,
    "pe_mode": "merge",
}

needs_apptainer = pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="apptainer not on PATH"
)


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def write_fastq(path, seqs):
    with gzip.open(path, "wt") as f:
        for i, s in enumerate(seqs):
            f.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


def read_seqs(path):
    with gzip.open(path, "rt") as f:
        return [line.strip() for i, line in enumerate(f) if i % 4 == 1]


@pytest.fixture(scope="module")
def fastp_sif():
    sif = Path(f"/scratch/{os.environ['USER']}/sif/fastp.sif")
    if not sif.exists():
        sif.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["apptainer", "pull", str(sif), FASTP_IMAGE], check=True)
    return sif


def run_trim(sif, tmp_path, mode, r1_seqs, r2_seqs=None, **trim_overrides):
    trim = {**TRIM, **trim_overrides}
    r1 = tmp_path / "r1.fastq.gz"
    write_fastq(r1, r1_seqs)
    r2 = ""
    if r2_seqs is not None:
        r2 = tmp_path / "r2.fastq.gz"
        write_fastq(r2, r2_seqs)
    out = tmp_path / "trimmed.fastq.gz"
    cmds = fastp_commands(
        mode,
        str(r1),
        str(r2),
        str(out),
        str(tmp_path / "fastp.json"),
        str(tmp_path / "fastp.html"),
        trim,
    )
    script = "set -eo pipefail\n" + "\n".join(cmds)
    subprocess.run(
        ["apptainer", "exec", "--bind", str(tmp_path), str(sif), "bash", "-c", script],
        check=True,
        capture_output=True,
    )
    return read_seqs(out)


def test_trim_mode_branches():
    assert trim_mode("SE", "merge") == "se"
    assert trim_mode("PE", "merge") == "pe_merge"
    assert trim_mode("PE", "r1") == "pe_r1"


def test_commands_merge_only_for_pe_merge():
    se = fastp_commands("se", "a.fq.gz", "", "o/t.fq.gz", "j", "h", TRIM)
    pe = fastp_commands("pe_merge", "a.fq.gz", "b.fq.gz", "o/t.fq.gz", "j", "h", TRIM)
    assert "--merge" not in se[0] and "-I" not in se[0].split()
    assert "--merge" in pe[0] and "--detect_adapter_for_pe" in pe[0]
    assert "o/pass1.fastq.gz" in se[0] and se[1].startswith("fastp -i o/pass1.fastq.gz")


@needs_apptainer
def test_se_adapter_trimmed_to_insert(fastp_sif, tmp_path):
    seqs = run_trim(fastp_sif, tmp_path, "se", [INS + ADAPTER] * 50)
    assert seqs and all(s == INS for s in seqs)


@needs_apptainer
def test_pe_merge_returns_insert_in_r1_orientation(fastp_sif, tmp_path):
    seqs = run_trim(
        fastp_sif,
        tmp_path,
        "pe_merge",
        [INS + ADAPTER] * 50,
        [revcomp(INS) + ADAPTER_R2] * 50,
    )
    assert seqs and all(s == INS for s in seqs)


@needs_apptainer
def test_pe_merge_short_insert(fastp_sif, tmp_path):
    # inserts below fastp's default 30-nt overlap requirement must still merge
    ins = LONG[:22]
    seqs = run_trim(
        fastp_sif,
        tmp_path,
        "pe_merge",
        [ins + ADAPTER + "ACGT"] * 50,
        [revcomp(ins) + ADAPTER_R2 + "ACGTA"] * 50,
    )
    assert len(seqs) == 50 and all(s == ins for s in seqs)


@needs_apptainer
def test_pe_r1_mode_ignores_r2(fastp_sif, tmp_path):
    seqs = run_trim(
        fastp_sif,
        tmp_path,
        "pe_r1",
        [INS + ADAPTER] * 50,
        ["N" * 51] * 50,
        pe_mode="r1",
    )
    assert seqs and all(s == INS for s in seqs)


@needs_apptainer
def test_trim_front_and_tail_4n(fastp_sif, tmp_path):
    reads = ["ACGT" + INS + "TGCA" + ADAPTER] * 50
    seqs = run_trim(fastp_sif, tmp_path, "se", reads, trim_front=4, trim_tail=4)
    assert seqs and all(s == INS for s in seqs)


@needs_apptainer
def test_length_window_drops_short_and_long(fastp_sif, tmp_path):
    short, long_ = LONG[:15], LONG[:45]
    reads = [short + ADAPTER] * 20 + [INS + ADAPTER] * 20 + [long_ + ADAPTER] * 20
    seqs = run_trim(fastp_sif, tmp_path, "se", reads)
    assert len(seqs) == 20 and all(s == INS for s in seqs)


def test_min_reads_guard_fails_with_sample_name(tmp_path):
    fq = tmp_path / "t.fastq.gz"
    write_fastq(fq, [INS] * 10)
    snippet = min_reads_guard(str(fq), "sampleX", "x.fastp.json")
    res = subprocess.run(
        ["bash", "-c", "set -eo pipefail\n" + snippet], capture_output=True, text=True
    )
    assert res.returncode == 1
    assert "sampleX" in res.stderr and "10 reads" in res.stderr


def test_min_reads_guard_passes(tmp_path):
    fq = tmp_path / "t.fastq.gz"
    write_fastq(fq, [INS] * 10)
    snippet = min_reads_guard(str(fq), "sampleX", "x.fastp.json", min_reads=5)
    res = subprocess.run(
        ["bash", "-c", "set -eo pipefail\n" + snippet], capture_output=True, text=True
    )
    assert res.returncode == 0


def test_overlap_len_require_from_config():
    pe = fastp_commands(
        "pe_merge",
        "a.fq.gz",
        "b.fq.gz",
        "o/t.fq.gz",
        "j",
        "h",
        {**TRIM, "overlap_len_require": 15},
    )
    assert "--overlap_len_require 15" in pe[0]
