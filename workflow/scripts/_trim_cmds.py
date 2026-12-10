"""fastp command lines for the trim_adapters rule.

Trimming runs in two fastp passes because fastp applies --trim_tail before
adapter removal and its length filter before PE merging:

- pass 1: adapter removal, trim_front, quality trimming and (PE) merging
- pass 2: trim_tail (SE and pe_r1 mode) and the min_len..max_len window

Every sample leaves this step as one single-end FASTQ.
"""

from __future__ import annotations

import os
import shlex

TRIM_MODES = ("se", "pe_merge", "pe_r1")

# fastp's default --overlap_len_require is 30, which is longer than most
# Ribo-seq footprints, so short inserts would never merge.
# Override with trim.overlap_len_require in config.yaml.
OVERLAP_LEN_REQUIRE = 10


def trim_mode(layout: str, pe_mode: str) -> str:
    """Return the fastp mode for a sample: "se", "pe_merge" or "pe_r1"."""
    if layout == "SE":
        return "se"
    if pe_mode == "merge":
        return "pe_merge"
    if pe_mode == "r1":
        return "pe_r1"
    raise ValueError(f"unknown pe_mode {pe_mode!r}")


def pass1_path(out: str) -> str:
    """Intermediate FASTQ written by pass 1, next to the final output."""
    return os.path.join(os.path.dirname(out), "pass1.fastq.gz")


def fastp_commands(
    mode: str,
    r1: str,
    r2: str,
    out: str,
    json: str,
    html: str,
    trim: dict,
    threads: int = 1,
) -> list[str]:
    """Return [pass1_cmd, pass2_cmd] as shell-quoted strings."""
    if mode not in TRIM_MODES:
        raise ValueError(f"mode must be one of {TRIM_MODES}, got {mode!r}")
    adapter = str(trim["adapter_sequence"])
    adapter_r2 = str(trim.get("adapter_sequence_r2", "auto"))
    trim_front = int(trim.get("trim_front", 0))
    trim_tail = int(trim.get("trim_tail", 0))
    pass1 = pass1_path(out)

    cmd1 = ["fastp", "--length_required", "1"]
    cmd1 += ["-q", str(trim["qualified_quality_phred"]), "-w", str(threads)]
    cmd1 += ["-j", json, "-h", html]
    if mode == "pe_merge":
        cmd1 += ["-i", r1, "-I", r2, "--merge", "--merged_out", pass1]
        cmd1 += [
            "--overlap_len_require",
            str(trim.get("overlap_len_require", OVERLAP_LEN_REQUIRE)),
        ]
        # the insert's 3' end sits at the 5' end of R2
        cmd1 += ["--trim_front1", str(trim_front), "--trim_front2", str(trim_tail)]
        if adapter.lower() != "auto":
            cmd1 += ["--adapter_sequence", adapter]
        if adapter_r2.lower() == "auto":
            cmd1 += ["--detect_adapter_for_pe"]
        else:
            cmd1 += ["--adapter_sequence_r2", adapter_r2]
    else:
        cmd1 += ["-i", r1, "-o", pass1, "--adapter_sequence", adapter]
        cmd1 += ["--trim_front1", str(trim_front)]

    tail = 0 if mode == "pe_merge" else trim_tail
    cmd2 = ["fastp", "-i", pass1, "-o", out, "-w", str(threads)]
    cmd2 += [
        "--disable_adapter_trimming",
        "--disable_quality_filtering",
        "--disable_trim_poly_g",
    ]
    cmd2 += ["--trim_tail1", str(tail)]
    cmd2 += [
        "--length_required",
        str(trim["min_len"]),
        "--length_limit",
        str(trim["max_len"]),
    ]
    cmd2 += ["-j", "/dev/null", "-h", "/dev/null"]

    return [shlex.join(cmd1), shlex.join(cmd2)]


def min_reads_guard(fastq: str, sample: str, json: str, min_reads: int = 10000) -> str:
    """Shell snippet that exits 1 when fastq holds fewer than min_reads reads."""
    msg = (
        f"ERROR: sample {sample} has $n reads after trimming (<{min_reads}); "
        f"check trim.adapter_sequence and {json}"
    )
    return (
        f"n=$(zcat {shlex.quote(fastq)} | awk 'END{{printf \"%d\\n\", NR/4}}')\n"
        f'if [ "$n" -lt {min_reads} ]; then echo "{msg}" >&2; exit 1; fi'
    )
