"""Tests for argument handling in the `ribold` wrapper."""

from __future__ import annotations

import importlib.machinery
import importlib.util
from pathlib import Path

WRAPPER = Path(__file__).resolve().parents[1] / "ribold"


def _load_wrapper():
    loader = importlib.machinery.SourceFileLoader("ribold_wrapper", str(WRAPPER))
    spec = importlib.util.spec_from_loader("ribold_wrapper", loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


ribold = _load_wrapper()


def test_short_equals_split():
    assert ribold.split_short_equals(["-w=/x/y", "-m=dryrun"]) == [
        "-w",
        "/x/y",
        "-m",
        "dryrun",
    ]


def test_space_form_unchanged():
    argv = ["-w", "/x/y", "-m", "run"]
    assert ribold.split_short_equals(argv) == argv


def test_long_equals_unchanged():
    argv = ["--workdir=/x/y", "--runmode=run"]
    assert ribold.split_short_equals(argv) == argv


def test_value_containing_equals_kept():
    assert ribold.split_short_equals(["-v=a=b"]) == ["-v", "a=b"]


def test_flags_unchanged():
    argv = ["-h", "-V"]
    assert ribold.split_short_equals(argv) == argv
