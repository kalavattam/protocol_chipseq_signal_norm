#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_format.py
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


import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_format import (
    format_cell,
    format_value,
)

ROOT = Path(__file__).resolve().parents[3]


def test_format_value_writes_full_by_default() -> None:
    # Formatting with '%.17g' would write 0.1 as '0.10000000000000001'.
    assert format_value(0.1) == "0.1"
    assert format_value(1 / 3) == "0.3333333333333333"
    assert format_value(5.0) == "5"


@pytest.mark.parametrize("digits", [17, 24])
def test_format_value_writes_full_from_17_digits(digits: int) -> None:
    assert format_value(0.1, digits) == "0.1"
    assert format_value(1 / 3, digits) == "0.3333333333333333"
    assert format_value(0.1 + 0.2, digits) == "0.30000000000000004"


@pytest.mark.parametrize(
    ("value", "digits", "text"),
    [
        (1 / 3, 3, "0.333"),
        (123.456, 2, "120"),
        (1234567.0, 3, "1230000"),
        (0.000123456, 2, "0.00012"),
        (2.5, 1, "2"),
        (1.2300, 4, "1.23"),
        # Sixteen digits are the most that still round; 17 write in full.
        (0.1 + 0.2, 16, "0.3"),
    ],
)
def test_format_value_keeps_significant_digits(
    value: float,
    digits: int,
    text: str,
) -> None:
    assert format_value(value, digits) == text


def test_format_value_spells_out_tiny_and_huge_values() -> None:
    assert format_value(2.42e-07) == "0.000000242"
    assert format_value(1e16) == "10000000000000000"
    assert format_value(1.23456789e8, 6) == "123457000"


def test_format_value_collapses_negative_zero() -> None:
    assert format_value(-0.0) == "0"
    assert format_value(-0.0001, 1) == "-0.0001"


def test_format_value_spells_nonfinite_values_once() -> None:
    assert format_value(float("nan"), 3) == "nan"
    assert format_value(float("inf")) == "inf"
    assert format_value(float("-inf")) == "-inf"


@pytest.mark.parametrize("digits", [0, -1])
def test_format_value_refuses_fewer_than_one_digit(digits: int) -> None:
    with pytest.raises(ValueError, match="'digits' must be >= 1") as caught:
        format_value(1.0, digits)

    assert not isinstance(caught.value, InputError)


@pytest.mark.parametrize(
    ("value", "text"),
    [
        (math.nan, "nan"),
        (math.inf, "inf"),
        (-math.inf, "-inf"),
        (-0.0, "0"),
        (1e-05, "0.00001"),
        (np.float64(0.5), "0.5"),
        (np.float32(0.25), "0.25"),
        (np.float64(math.nan), "nan"),
        (3, "3"),
        (np.int64(3), "3"),
        (2**60 + 1, "1152921504606846977"),
        (np.int64(2**60 + 1), "1152921504606846977"),
        (True, "true"),
        (False, "false"),
        (np.bool_(True), "true"),
        (np.bool_(False), "false"),
        (None, ""),
        ("a", "a"),
        ("", ""),
        (np.str_("b"), "b"),
    ],
)
def test_format_cell_spells_each_kind(value: object, text: str) -> None:
    assert format_cell(value) == text


@pytest.mark.parametrize(
    ("value", "name"),
    [(object(), "object"), ([1], "list"), (b"x", "bytes")],
)
def test_format_cell_refuses_another_type(value: object, name: str) -> None:
    message = f"cannot write a value of type '{name}' as a table cell."

    with pytest.raises(TypeError, match=re.escape(message)):
        format_cell(value)


def test_format_cell_leaves_numpy_unloaded() -> None:
    # A console script that never loads NumPy must not pay for its import, and
    # every kind of cell must still be spelled without it.
    code = (
        "import sys; from protocol_chipseq_signal_norm.utilities import "
        "utils_io; from protocol_chipseq_signal_norm.utilities.utils_format "
        "import format_cell; cells = [format_cell(v) for v in (1, 0.5, 'a', "
        "None, True)]; print(cells, 'numpy' in sys.modules)"
    )
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))

    result = subprocess.run(
        [sys.executable, "-B", "-c", code],
        capture_output=True,
        check=True,
        env=env,
        text=True,
    )

    assert result.stdout == "['1', '0.5', 'a', '', 'true'] False\n"
