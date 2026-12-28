#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_dp_option.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5, Opus 5.6) was used in design, development,
# and documentation, with all output reviewed, edited, and approved by the
# author.
#
# Distributed under the MIT license.


"""
Regressions for the shared '--dp' contract across the writing commands.

Every command that writes numbers leaves '--dp' unset by default, refuses it
below 1, and writes each value through 'format_value'.
"""

import importlib
import io
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest

from protocol_chipseq_signal_norm.cli.add_coeffs_namespaced import (
    COEFFICIENT_NAMES,
    REFERENCE_KEYS,
    _adjusted_value,
    _augmented_rows,
)
from protocol_chipseq_signal_norm.cli.compute_signal import format_bdg_rows
from protocol_chipseq_signal_norm.cli.compute_signal_ratio import (
    _write_ratio_row,
)
from protocol_chipseq_signal_norm.cli.sum_bdg import main as sum_bdg_main
from protocol_chipseq_signal_norm.utilities.utils_bdg import write_bdg
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_format import format_value

ROOT = Path(__file__).resolve().parents[3]
DIR_FIX = ROOT / "tests" / "fixtures"
FIL_BAM = DIR_FIX / "compute_signal" / "bam" / "se" / "tiny_se.bam"
FIL_RATIO_A = DIR_FIX / "compute_signal" / "bedgraph" / "ratio_A.bedGraph"
FIL_RATIO_B = DIR_FIX / "compute_signal" / "bedgraph" / "ratio_B.bedGraph"
FIL_MERGE = DIR_FIX / "bedgraph" / "merge_bins" / "one_row.bedGraph"

# Places and significant digits disagree on this value at every 'dp' below 8,
# and 24 places, the former default, write digits past its full form.
VALUE = 1234.5678

# Two significant digits would change both counts, so a count written at
# '--dp 2' shows.
COUNTS = ["--n_ovlp_A", "1234.567", "--n_ovlp_B", "2345.678"]


def build_argv(command: str, tmp_path: Path) -> list[str]:
    """
    Return arguments that reach each command's '--dp' check.

    Count-only modes stand in for inputs where a command allows them, and the
    remaining inputs are recipe-built fixtures that are read, never written.
    """

    fil_out = str(tmp_path / "out.bedGraph")
    table = {
        "add_coeffs_namespaced": [str(tmp_path / "unread.tsv")],
        "calculate_scaling_factor_siqchip": [
            "--mass_ip",
            "1",
            "--mass_in",
            "1",
            "--vol_all",
            "2",
            "--vol_in",
            "1",
            "--len_ip",
            "1",
            "--len_in",
            "1",
        ],
        "calculate_scaling_factor_spike": [
            "--main_ip",
            "100",
            "--spike_ip",
            "10",
            "--main_in",
            "100",
            "--spike_in",
            "10",
        ],
        "compute_input_floor": [
            "--mode",
            "norm",
            "--siz_bin",
            "10",
            "--siz_gen",
            "100",
        ],
        "compute_pseudo": [
            *COUNTS,
            "--method",
            "edger",
            "--typ_sig",
            "norm",
            "--n_frg_A",
            "10",
            "--n_frg_B",
            "10",
        ],
        "compute_pseudo_deeptools": [*COUNTS, "--typ_sig", "CPM"],
        "compute_signal": [
            "--fil_in",
            str(FIL_BAM),
            "--fil_out",
            fil_out,
            "--method",
            "unadj",
            "--siz_bin",
            "10",
        ],
        "compute_signal_ratio": [
            "--fil_A",
            str(FIL_RATIO_A),
            "--fil_B",
            str(FIL_RATIO_B),
            "--fil_out",
            fil_out,
        ],
        "merge_bins_bdg": ["--fil_in", str(FIL_MERGE), "--fil_out", fil_out],
        "relativize_scaling_factors": [
            "--fil_in",
            str(tmp_path / "unread.tsv"),
        ],
        "sum_bdg": [str(FIL_RATIO_B)],
    }

    return table[command]


COMMANDS = [
    "add_coeffs_namespaced",
    "calculate_scaling_factor_siqchip",
    "calculate_scaling_factor_spike",
    "compute_input_floor",
    "compute_pseudo",
    "compute_pseudo_deeptools",
    "compute_signal",
    "compute_signal_ratio",
    "merge_bins_bdg",
    "relativize_scaling_factors",
    "sum_bdg",
]


def load_command(command: str) -> object:
    return importlib.import_module(
        f"protocol_chipseq_signal_norm.cli.{command}",
    )


@pytest.mark.parametrize("command", COMMANDS)
def test_dp_defaults_to_unset(command: str, tmp_path: Path) -> None:
    module = load_command(command)

    args = module.parse_args(build_argv(command, tmp_path))

    assert args.dp is None


def run_refused(main: Callable[[list[str]], int], argv: list[str]) -> str:
    """
    Run 'main' and return the refusal text, failing if the run succeeds.

    Commands refuse through 'SystemExit' with a message, through 'InputError',
    or through a nonzero status with the message on stderr, so all three count
    as a refusal.
    """

    try:
        status = main(argv)
    except SystemExit as error:
        assert error.code not in (0, None)

        return str(error.code)
    except InputError as error:
        return str(error)

    assert status != 0

    return ""


@pytest.mark.parametrize("dp", ["0", "-1"])
@pytest.mark.parametrize("command", COMMANDS)
def test_dp_below_one_is_refused(
    command: str,
    dp: str,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    module = load_command(command)
    argv = [*build_argv(command, tmp_path), "--dp", dp]

    text = run_refused(module.main, argv)

    assert "'--dp' must be >= 1" in text + capsys.readouterr().err


@pytest.mark.parametrize("dp", [None, 3])
def test_write_bdg_matches_format_value(
    dp: int | None,
    tmp_path: Path,
) -> None:
    fil_out = tmp_path / "out.bedGraph"

    write_bdg({("chrI", 0): VALUE}, str(fil_out), 10, dp)

    row = fil_out.read_text(encoding="utf-8").rstrip("\n")

    assert row == f"chrI\t0\t10\t{format_value(VALUE, dp)}"


def test_write_bdg_refuses_dp_below_one_without_rows(tmp_path: Path) -> None:
    # Empty coverage never reaches 'format_value', so the writer refuses on its
    # own.
    with pytest.raises(ValueError, match="'dp' must be >= 1") as caught:
        write_bdg({}, str(tmp_path / "out.bedGraph"), 10, 0)

    assert not isinstance(caught.value, InputError)


@pytest.mark.parametrize("dp", [None, 3])
def test_format_bdg_rows_matches_format_value(dp: int | None) -> None:
    text = format_bdg_rows(
        "chrI",
        np.array([0]),
        np.array([VALUE]),
        10,
        dp,
        None,
    )

    assert text == f"chrI\t0\t10\t{format_value(VALUE, dp)}\n"


@pytest.mark.parametrize("dp", [None, 3])
def test_write_ratio_row_matches_format_value(dp: int | None) -> None:
    handle = io.StringIO()

    _write_ratio_row(
        handle,
        None,
        "chrI",
        0,
        10,
        VALUE,
        dp=dp,
        drop_nonfinite=False,
    )

    assert handle.getvalue() == f"chrI\t0\t10\t{format_value(VALUE, dp)}\n"


@pytest.mark.parametrize("dp", [None, 3])
def test_adjusted_value_matches_format_value(dp: int | None) -> None:
    observed = _adjusted_value(VALUE, {"siq": 2.0}, "siq", dp)

    assert observed == format_value(VALUE / 2.0, dp)


@pytest.mark.parametrize("dp", [None, 3])
def test_augmented_raw_columns_match_format_value(dp: int | None) -> None:
    columns = {name: name for name in COEFFICIENT_NAMES}
    row = {"sample": "s1", **dict.fromkeys(COEFFICIENT_NAMES, str(VALUE))}
    references = {
        name: dict.fromkeys(REFERENCE_KEYS, 2.0) for name in COEFFICIENT_NAMES
    }

    (output_row,) = _augmented_rows([row], columns, references, dp)

    assert [output_row[name] for name in COEFFICIENT_NAMES] == [
        format_value(VALUE, dp),
    ] * len(COEFFICIENT_NAMES)


def test_sum_bdg_rounds_the_total_to_significant_digits(
    capsys: pytest.CaptureFixture[str],
) -> None:
    # The weighted total is 8.54: one place would write '8.5', and one
    # significant digit writes '9'.
    assert sum_bdg_main([str(FIL_RATIO_B), "--dp", "1"]) == 0

    assert capsys.readouterr().out == f"{FIL_RATIO_B}\t9\n"


@pytest.mark.parametrize(
    "command",
    ["compute_pseudo", "compute_pseudo_deeptools"],
)
def test_counts_are_written_in_full_under_dp(
    command: str,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    module = load_command(command)
    argv = [*build_argv(command, tmp_path), "--dp", "2", "--verbose"]

    assert module.main(argv) == 0

    lines = capsys.readouterr().err.splitlines()

    assert "n_ovlp_A        1234.567" in lines
    assert "n_ovlp_B        2345.678" in lines
