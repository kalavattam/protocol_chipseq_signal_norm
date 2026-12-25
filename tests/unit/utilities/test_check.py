#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_check.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


import pickle
import warnings
from collections.abc import Callable
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.utilities.utils_check import (
    InputError,
    as_tuple,
    check_exists,
    check_writable,
    pair_values_and_thresholds,
    validate_comparison,
    validate_output_path,
)

ROOT = Path(__file__).resolve().parents[3]

# Any existing file serves these checks; this one is a recipe-built fixture.
SAMPLE = ROOT / "tests" / "fixtures" / "utilities" / "text" / "sample.txt"


def test_input_error_is_a_value_error_that_survives_pickling() -> None:
    # A worker process sends its error to the parent as a pickle.
    error = pickle.loads(pickle.dumps(InputError("line 3 is bad")))

    assert type(error) is InputError
    assert isinstance(error, ValueError)
    assert str(error) == "line 3 is bad"


def test_as_tuple_treats_strings_and_paths_as_scalars() -> None:
    assert as_tuple("abc") == ("abc",)
    assert as_tuple(Path("x")) == (Path("x"),)
    assert as_tuple([1, 2]) == (1, 2)


def test_pair_values_and_thresholds_broadcasts_scalar_threshold() -> None:
    assert pair_values_and_thresholds([1, 2, 3], 0) == [(1, 0), (2, 0), (3, 0)]


def test_validate_comparison_validates_scalars_and_iterables() -> None:
    validate_comparison([1, 2, None], "gt", 0, "value")

    with pytest.raises(InputError, match="'--value' must be > 0"):
        validate_comparison(0, "gt", 0, "value")


@pytest.mark.parametrize(
    ("call", "message"),
    [
        (lambda: validate_comparison(1, "above", 0, "n"), "Unknown compar"),
        (lambda: validate_comparison([1, 2], "gt", [0] * 3, "n"), "Length"),
        (
            lambda: validate_comparison(None, "gt", 0, "n", allow_none=False),
            "'--n' must be > 0",
        ),
        (lambda: check_exists(SAMPLE, kind="folder"), "Unknown kind"),
    ],
    ids=["comparison", "lengths", "none", "kind"],
)
def test_checks_treat_a_wrong_call_as_a_bug(
    call: Callable[[], object],
    message: str,
) -> None:
    with pytest.raises(ValueError, match=message) as caught:
        call()

    assert not isinstance(caught.value, InputError)


def test_validate_output_path_preserves_extension_and_gzip() -> None:
    assert validate_output_path("signal.bedGraph.gz") == (
        "signal.bedGraph.gz",
        "bedGraph",
        True,
    )

    with pytest.raises(InputError, match="Invalid extension"):
        validate_output_path("signal.txt")


def test_check_exists_accepts_files_and_rejects_missing(
    tmp_path: Path,
) -> None:
    check_exists(SAMPLE, kind="file")

    with pytest.raises(FileNotFoundError):
        check_exists(tmp_path / "missing.txt", kind="file")


def test_check_writable_warns_about_must_exist_for_directories(
    tmp_path: Path,
) -> None:
    with pytest.warns(UserWarning) as record:
        check_writable(tmp_path, kind="dir", must_exist=True)

    assert [str(item.message) for item in record] == [
        "'must_exist' has no effect with kind='dir' and is ignored.",
    ]


def test_check_writable_does_not_warn_about_must_exist_for_files(
    tmp_path: Path,
) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        check_writable(SAMPLE, kind="file", must_exist=True)
        check_writable(tmp_path, kind="dir")


def test_validate_comparison_chains_the_failed_lookup() -> None:
    with pytest.raises(ValueError) as caught:
        validate_comparison(1, "above", 0, "n")

    assert isinstance(caught.value.__cause__, KeyError)
