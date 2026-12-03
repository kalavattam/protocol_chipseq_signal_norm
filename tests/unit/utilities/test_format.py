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
# - Anthropic Claude Code (Opus 5.5).
#
# Distributed under the MIT license.


import pytest

from protocol_chipseq_signal_norm.utilities.utils_format import format_value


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
    with pytest.raises(ValueError, match="'digits' must be >= 1"):
        format_value(1.0, digits)
