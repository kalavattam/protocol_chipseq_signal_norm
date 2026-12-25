#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_merge_bins.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.5, GPT-5.6);
# - Anthropic Claude Code (Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.cli.merge_bins_bdg import (
    merge_bins,
    validate_merge_options,
)
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_io import DEF_SKP_PFX

ROOT = Path(__file__).resolve().parents[3]
MERGE_BINS = ROOT / "tests" / "fixtures" / "bedgraph" / "merge_bins"


def run_merge(
    tmp_path: Path,
    name: str,
    *,
    dp: int | None = None,
    eps: float | None = None,
    skp_pfx: tuple[str, ...] = DEF_SKP_PFX,
) -> str:
    fil_in = MERGE_BINS / name
    fil_out = tmp_path / "output.bedGraph"

    merge_bins(
        str(fil_in),
        str(fil_out),
        dp=dp,
        eps=eps,
        skp_pfx=skp_pfx,
    )

    return fil_out.read_text(encoding="utf-8")


def test_validate_merge_options_accepts_none_one_digit_and_zero_eps() -> None:
    validate_merge_options(None, None)
    validate_merge_options(1, 0.0)


def test_merge_bins_full_mode_compares_parsed_values(tmp_path: Path) -> None:
    # The texts '1' and '1.0' parse to the same float, so they merge.
    observed = run_merge(
        tmp_path,
        "exact_text.bedGraph",
    )

    assert observed == "chrI\t0\t40\t1\n"


def test_merge_bins_flushes_on_midstream_header(tmp_path: Path) -> None:
    observed = run_merge(
        tmp_path,
        "midstream_header.bedGraph",
    )

    assert observed == (
        "chrI\t0\t20\t2\ntrack type=bedGraph\nchrI\t20\t40\t2\n"
    )


def test_merge_bins_rounding_mode(tmp_path: Path) -> None:
    observed = run_merge(
        tmp_path,
        "rounding.bedGraph",
        dp=3,
    )

    assert observed == "chrI\t0\t20\t1\nchrI\t20\t30\t1.01\n"


def test_merge_bins_epsilon_compares_values_rounded_to_dp(
    tmp_path: Path,
) -> None:
    # Rounded to three significant digits, 1.014 is 1.01, within 0.01 of 1;
    # unrounded, it is more than 0.01 from both 1.001 and 1.002.
    observed = run_merge(
        tmp_path,
        "rounding.bedGraph",
        dp=3,
        eps=0.01,
    )

    assert observed == "chrI\t0\t30\t1\n"


def test_merge_bins_epsilon_mode(tmp_path: Path) -> None:
    observed = run_merge(
        tmp_path,
        "epsilon.bedGraph",
        eps=0.001,
    )

    assert observed == "chrI\t0\t20\t1\nchrI\t20\t30\t1.002\n"


def test_merge_bins_rounding_plus_epsilon_mode(tmp_path: Path) -> None:
    observed = run_merge(
        tmp_path,
        "rounding_epsilon.bedGraph",
        dp=3,
        eps=0.01,
    )

    assert observed == "chrI\t0\t20\t1\nchrI\t20\t30\t1.02\n"


def test_merge_bins_never_merges_nonfinite_values(tmp_path: Path) -> None:
    observed = run_merge(
        tmp_path,
        "nonfinite.bedGraph",
    )

    assert observed == (
        "chrI\t0\t10\tnan\n"
        "chrI\t10\t20\tnan\n"
        "chrI\t20\t30\tinf\n"
        "chrI\t30\t40\tinf\n"
    )


def test_merge_bins_rejects_malformed_rows(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="Malformed bedGraph line"):
        run_merge(tmp_path, "malformed.bedGraph")


def test_merge_bins_rejects_nonpositive_intervals(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="Non-positive interval width"):
        run_merge(tmp_path, "zero_width.bedGraph")


@pytest.mark.parametrize("dp", [0, -1])
def test_merge_bins_rejects_fewer_than_one_digit(
    tmp_path: Path,
    dp: int,
) -> None:
    with pytest.raises(InputError, match="'--dp' must be >= 1"):
        run_merge(tmp_path, "one_row.bedGraph", dp=dp)


def test_merge_bins_rejects_negative_epsilon(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="'--eps' must be >= 0"):
        run_merge(tmp_path, "one_row.bedGraph", eps=-0.1)
