#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_relativize.py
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


import pytest

from protocol_chipseq_signal_norm.cli.relativize_scaling_factors import (
    determine_scaling_column,
    relativize,
)
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_format import format_value


@pytest.mark.parametrize(
    ("dp", "scaled"),
    [(None, format_value(3 / 7)), (3, "0.429"), (1, "0.4")],
)
def test_relativize_writes_scaled_through_format_value(
    dp: int | None,
    scaled: str,
) -> None:
    rows = [
        {"sample": "IP_A", "spike": "3"},
        {"sample": "IP_B", "spike": "7"},
    ]

    _, out_rows = relativize(["sample", "spike"], rows, "spike", False, dp)

    assert [row["scaled"] for row in out_rows] == [scaled, "1"]


def test_determine_scaling_column_prefers_siq() -> None:
    assert determine_scaling_column(["sample", "siq", "spike"]) == "siq"


def test_relativize_scales_ip_and_optionally_input() -> None:
    header = ["sample", "spike"]
    rows = [
        {"sample": "IP_A", "spike": "2"},
        {"sample": "IP_B", "spike": "4"},
        {"sample": "in_A", "spike": "1"},
    ]

    out_header, out_rows = relativize(header, rows, "spike", True, 3)

    assert out_header == ["sample", "spike", "scaled"]
    assert [row["scaled"] for row in out_rows] == ["0.5", "1", "0.25"]


def test_relativize_rejects_missing_sample_column() -> None:
    with pytest.raises(InputError, match="sample"):
        relativize(["spike"], [{"spike": "1"}], "spike", False, 3)
