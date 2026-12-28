#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_sum.py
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


from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.cli.sum_bdg import main, sum_bdg
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_io import DEF_SKP_PFX

ROOT = Path(__file__).resolve().parents[3]
BEDGRAPH_UNIT = ROOT / "tests" / "fixtures" / "bedgraph"


def test_sum_bdg_sums_finite_values() -> None:
    path = BEDGRAPH_UNIT / "sum" / "header_and_nan.bedGraph"

    assert sum_bdg(str(path), weight=False, skp_pfx=DEF_SKP_PFX) == 3.0


def test_sum_bdg_can_weight_by_interval_width() -> None:
    path = BEDGRAPH_UNIT / "sum" / "two_widths.bedGraph"

    assert sum_bdg(str(path), weight=True, skp_pfx=DEF_SKP_PFX) == 50.0


def test_sum_bdg_refuses_a_blank_line() -> None:
    path = BEDGRAPH_UNIT / "sum" / "blank_line.bedGraph"

    with pytest.raises(InputError) as caught:
        sum_bdg(str(path), weight=False, skp_pfx=DEF_SKP_PFX)

    assert str(caught.value) == (
        f"line 2 in '{path}' is blank; blank lines are not allowed."
    )


def test_main_prints_a_header_and_one_row_for_each_input(
    capsys: pytest.CaptureFixture[str],
) -> None:
    path_nan = BEDGRAPH_UNIT / "sum" / "header_and_nan.bedGraph"
    path_wide = BEDGRAPH_UNIT / "sum" / "two_widths.bedGraph"

    assert main(["--weight", str(path_nan), str(path_wide)]) == 0

    assert capsys.readouterr().out == (
        f"path\ttotal\n{path_nan}\t30\n{path_wide}\t50\n"
    )


def test_main_prints_no_table_when_a_later_input_is_bad(
    capsys: pytest.CaptureFixture[str],
) -> None:
    path_good = BEDGRAPH_UNIT / "sum" / "two_widths.bedGraph"
    path_bad = BEDGRAPH_UNIT / "sum" / "blank_line.bedGraph"

    assert main([str(path_good), str(path_bad)]) == 2

    captured = capsys.readouterr()

    assert captured.out == ""
    assert captured.err == (
        f"error(sum_bdg.py::main): line 2 in '{path_bad}' is blank; blank "
        "lines are not allowed.\n"
    )
