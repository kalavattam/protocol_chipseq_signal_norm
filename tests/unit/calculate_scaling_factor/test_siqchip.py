#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_siqchip.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


from collections.abc import Callable

import pytest

from protocol_chipseq_signal_norm.cli.calculate_scaling_factor_siqchip import (
    calculate_alpha,
    main,
    parse_args,
)
from protocol_chipseq_signal_norm.utilities.utils_check import InputError

# The six mass, volume, and length options are required; the depths are not.
REQUIRED_SIQCHIP = (
    "--mass_ip",
    "1",
    "--mass_in",
    "1",
    "--vol_all",
    "1",
    "--vol_in",
    "1",
    "--len_ip",
    "1",
    "--len_in",
    "1",
)


def test_parse_args_binds_unsupplied_depths_to_none() -> None:
    """
    '--dep_ip' and '--dep_out' are read as 'getattr(args, ..., None)'.

    'CapArgumentParser' sets 'argument_default=argparse.SUPPRESS', so without
    an explicit 'default=None' an unsupplied depth is absent from the namespace
    and plain attribute access raises instead of reporting None.
    """

    args = parse_args(list(REQUIRED_SIQCHIP))

    assert args.dep_ip is None
    assert args.dep_in is None


def test_calculate_alpha_equations() -> None:
    assert calculate_alpha("5", 2, 4, 100, 10, 50, 100, 20, 40) == 0.2
    assert calculate_alpha("5nd", 2, 4, 100, 10, None, None, 20, 40) == 0.1
    assert calculate_alpha(
        "6nd", 2, 4, 100, 10, None, None, 20, 40
    ) == pytest.approx(1 / 9)


def test_calculate_alpha_applies_library_volume_ratio() -> None:
    observed_alpha = calculate_alpha(
        "5nd",
        2,
        4,
        100,
        10,
        None,
        None,
        20,
        40,
        lib_vol_ip=5,
        lib_vol_in=10,
    )

    assert observed_alpha == 0.2


@pytest.mark.parametrize("equation", ["5", "5nd", "6", "6nd"])
def test_six_digit_lengths_move_alpha_by_a_hundred_thousandth(
    equation: str,
) -> None:
    """
    A mean length of six digits, as AWK prints it, barely moves alpha.

    Rounding moves a length by at most 5 parts in a million, and the most just
    above a power of ten. Alpha holds the ratio of two lengths, so it moves by
    at most 10 parts in a million, when the lengths move in opposite ways.
    """

    len_ip, len_in = 100.000499, 100.000501
    dep_ip, dep_in = (None, None) if equation.endswith("nd") else (50, 100)

    def alpha(length_ip: float, length_in: float) -> float:
        return calculate_alpha(
            equation, 2, 4, 100, 10, dep_ip, dep_in, length_ip, length_in
        )

    full = alpha(len_ip, len_in)
    rounded = alpha(float(f"{len_ip:.6g}"), float(f"{len_in:.6g}"))

    assert 9e-6 < abs(rounded / full - 1) <= 1.0001e-5


def test_calculate_alpha_rejects_bad_equation_and_volume() -> None:
    with pytest.raises(ValueError, match="Unsupported equation") as caught:
        calculate_alpha("bad", 1, 1, 10, 1, 1, 1, 1, 1)

    assert not isinstance(caught.value, InputError)

    with pytest.raises(ValueError, match="vol_all") as caught:
        calculate_alpha("6", 1, 1, 10, 10, 1, 1, 1, 1)

    assert not isinstance(caught.value, InputError)


# A zero '--vol_all' is refused before the 'vol_in/vol_all' warning divides.
ZERO_VOL_ALL_CASES = (
    pytest.param(["--eqn", "5nd"], id="5nd"),
    pytest.param(["--eqn", "5", "--dep_ip", "1", "--dep_in", "1"], id="5"),
)


@pytest.mark.parametrize("eqn_args", ZERO_VOL_ALL_CASES)
def test_main_refuses_a_zero_total_volume(
    eqn_args: list[str],
    run_refused: Callable[..., str],
) -> None:
    argv = [
        *eqn_args,
        "--mass_ip",
        "1",
        "--mass_in",
        "1",
        "--vol_all",
        "0",
        "--vol_in",
        "1",
        "--len_ip",
        "200",
        "--len_in",
        "200",
    ]

    assert run_refused(main, argv) == "'--vol_all' must be > 0.0."
