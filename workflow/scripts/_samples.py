"""Sample sheet parsing and trim-config validation for RIBOLD.

samples.tsv columns: sampleName, groupName, path_to_R1[, path_to_R2].
An empty (or whitespace-only) path_to_R2 marks a sample as single-end.
"""

from __future__ import annotations

import os
import re

import pandas as pd

SAMPLE_NAME_RE = r"^[A-Za-z0-9_.-]+$"
REQUIRED_COLUMNS = ["sampleName", "groupName", "path_to_R1"]
PE_MODES = {"merge", "r1"}


def _readable(path: str) -> bool:
    return path != "" and os.path.isfile(path) and os.access(path, os.R_OK)


def parse_samples(df: pd.DataFrame, check_exists: bool = True) -> pd.DataFrame:
    """Validate the sample sheet and add a per-sample ``layout`` column (SE/PE)."""
    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(
            f"Missing required columns in samples.tsv: {', '.join(missing)} "
            f"(found: {', '.join(map(str, df.columns))})"
        )

    out = df.copy()
    if "path_to_R2" not in out.columns:
        out["path_to_R2"] = ""
    for col in REQUIRED_COLUMNS + ["path_to_R2"]:
        out[col] = out[col].fillna("").astype(str).str.strip()

    dups = sorted(set(out.loc[out["sampleName"].duplicated(keep=False), "sampleName"]))
    if dups:
        raise ValueError(f"Duplicate sampleNames found: {', '.join(dups)}")

    bad = [s for s in out["sampleName"] if not re.match(SAMPLE_NAME_RE, s)]
    if bad:
        raise ValueError(
            f"Invalid sampleNames (allowed: letters, digits, _ . -): {', '.join(repr(b) for b in bad)}"
        )

    empty_group = list(out.loc[out["groupName"] == "", "sampleName"])
    if empty_group:
        raise ValueError(f"Empty groupName for samples: {', '.join(empty_group)}")

    out["layout"] = ["PE" if r2 else "SE" for r2 in out["path_to_R2"]]

    if check_exists:
        unreadable = []
        for _, row in out.iterrows():
            paths = [row["path_to_R1"]] + (
                [row["path_to_R2"]] if row["layout"] == "PE" else []
            )
            unreadable.extend(
                f"{row['sampleName']}: {p or '<empty path_to_R1>'}"
                for p in paths
                if not _readable(p)
            )
        if unreadable:
            raise FileNotFoundError(
                "FASTQ files missing or not readable:\n  " + "\n  ".join(unreadable)
            )

    return out


def validate_trim_config(trim: dict, layouts: set[str]) -> None:
    """Reject trim settings that cannot work for the layouts present."""
    pe_mode = trim.get("pe_mode")
    if pe_mode not in PE_MODES:
        raise ValueError(
            f"trim.pe_mode must be one of {sorted(PE_MODES)}, got {pe_mode!r}"
        )
    # SE samples (and PE samples in r1 mode) are trimmed as single-end, where
    # fastp adapter auto-detection is unreliable on short inserts.
    single_end_trimmed = "SE" in layouts or ("PE" in layouts and pe_mode == "r1")
    if single_end_trimmed and str(trim.get("adapter_sequence", "")).lower() == "auto":
        raise ValueError(
            "trim.adapter_sequence is 'auto' but some samples are trimmed as single-end; "
            "set the library kit's 3' adapter sequence in config.yaml"
        )
