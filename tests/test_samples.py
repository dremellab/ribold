import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

from _samples import parse_samples, validate_trim_config  # noqa: E402


def _df(rows, columns=("sampleName", "groupName", "path_to_R1", "path_to_R2")):
    return pd.DataFrame(rows, columns=list(columns), dtype=str)


def test_se_only_sheet_without_r2_column():
    df = _df(
        [["s1", "g1", "a.fq.gz"], ["s2", "g1", "b.fq.gz"]],
        columns=("sampleName", "groupName", "path_to_R1"),
    )
    out = parse_samples(df, check_exists=False)
    assert list(out["layout"]) == ["SE", "SE"]
    assert list(out["path_to_R2"]) == ["", ""]


def test_pe_only():
    out = parse_samples(
        _df([["s1", "g1", "a_R1.fq.gz", "a_R2.fq.gz"]]), check_exists=False
    )
    assert list(out["layout"]) == ["PE"]


def test_mixed_sheet():
    df = _df([["s1", "g1", "a.fq.gz", ""], ["s2", "g1", "b_R1.fq.gz", "b_R2.fq.gz"]])
    out = parse_samples(df, check_exists=False)
    assert list(out["layout"]) == ["SE", "PE"]


def test_whitespace_r2_is_se():
    out = parse_samples(_df([["s1", "g1", "a.fq.gz", "   "]]), check_exists=False)
    assert list(out["layout"]) == ["SE"]
    assert list(out["path_to_R2"]) == [""]


def test_missing_r2_cell_is_se():
    df = _df([["s1", "g1", "a.fq.gz", None]])
    out = parse_samples(df, check_exists=False)
    assert list(out["layout"]) == ["SE"]


def test_duplicate_sample_rejected():
    df = _df([["s1", "g1", "a.fq.gz", ""], ["s1", "g1", "b.fq.gz", ""]])
    with pytest.raises(ValueError, match="s1"):
        parse_samples(df, check_exists=False)


def test_bad_sample_name_rejected():
    df = _df([["s 1", "g1", "a.fq.gz", ""], ["s/1", "g1", "b.fq.gz", ""]])
    with pytest.raises(ValueError) as e:
        parse_samples(df, check_exists=False)
    assert "s 1" in str(e.value) and "s/1" in str(e.value)


def test_empty_group_rejected():
    with pytest.raises(ValueError, match="groupName"):
        parse_samples(_df([["s1", " ", "a.fq.gz", ""]]), check_exists=False)


def test_missing_required_column():
    df = _df([["s1", "g1"]], columns=("sampleName", "groupName"))
    with pytest.raises(ValueError, match="path_to_R1"):
        parse_samples(df, check_exists=False)


def test_missing_r2_file_rejected(tmp_path):
    r1 = tmp_path / "s1_R1.fastq.gz"
    r1.write_text("")
    df = _df([["s1", "g1", str(r1), str(tmp_path / "missing_R2.fastq.gz")]])
    with pytest.raises(FileNotFoundError, match="s1"):
        parse_samples(df)


def test_existing_files_accepted(tmp_path):
    r1 = tmp_path / "s1_R1.fastq.gz"
    r2 = tmp_path / "s1_R2.fastq.gz"
    r1.write_text("")
    r2.write_text("")
    out = parse_samples(_df([["s1", "g1", str(r1), str(r2)]]))
    assert list(out["layout"]) == ["PE"]


def test_invalid_pe_mode_rejected():
    with pytest.raises(ValueError, match="pe_mode"):
        validate_trim_config({"pe_mode": "both", "adapter_sequence": "ACGT"}, {"PE"})


def test_se_with_auto_adapter_rejected():
    with pytest.raises(ValueError, match="adapter_sequence"):
        validate_trim_config({"pe_mode": "merge", "adapter_sequence": "auto"}, {"SE"})


def test_pe_r1_mode_with_auto_adapter_rejected():
    # pe_r1 processes R1 as single-end, so it needs an explicit adapter too
    with pytest.raises(ValueError, match="adapter_sequence"):
        validate_trim_config({"pe_mode": "r1", "adapter_sequence": "auto"}, {"PE"})


def test_pe_only_with_auto_adapter_ok():
    validate_trim_config({"pe_mode": "merge", "adapter_sequence": "auto"}, {"PE"})
