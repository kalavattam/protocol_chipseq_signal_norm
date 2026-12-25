#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_spike.py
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


import json

import pytest

from protocol_chipseq_signal_norm.cli import (
    calculate_scaling_factor_spike as spike,
)
from protocol_chipseq_signal_norm.cli.calculate_scaling_factor_spike import (
    COEF_ORDER,
    calculate_scaling_factors,
    emit_output,
    normalize_coef,
    parse_args,
    validate_counts,
)
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_format import format_value


def test_normalize_coef_accepts_documented_aliases() -> None:
    assert normalize_coef("chiprx-ratio") == "chiprx_alpha_ratio"
    assert normalize_coef("bio_protocol") == "fractional"
    assert normalize_coef("rxi") == "rxinput_alpha"
    assert normalize_coef("main_spike_ratio") == "main_per_spike"
    assert normalize_coef("main-per-spike") == "main_per_spike"
    assert normalize_coef("mps") == "main_per_spike"
    assert normalize_coef("m") == "main_per_spike"


def test_coef_order_pins_the_all_output_order() -> None:
    """
    '--coef all' emits one row per name in 'COEF_ORDER', in that order.

    The tuple is therefore a consumer-facing contract. Pinning it makes a
    reordering a deliberate edit rather than a silent change for anything
    reading those rows by position.
    """

    assert COEF_ORDER == (
        "fractional",
        "main_per_spike",
        "chiprx_alpha_ip",
        "chiprx_alpha_in",
        "chiprx_alpha_ratio",
        "rxinput_alpha",
    )


def test_calculate_scaling_factors_computes_core_coefficients() -> None:
    vals = calculate_scaling_factors(100, 10, 100, 20)

    assert vals["fractional"] == pytest.approx(11 / 6)
    assert vals["chiprx_alpha_ip"] == pytest.approx(100000.0)
    assert vals["chiprx_alpha_in"] == pytest.approx(50000.0)
    assert vals["chiprx_alpha_ratio"] == pytest.approx(2.0)
    assert vals["rxinput_alpha"] == pytest.approx(50000 / 3)


def test_calculate_scaling_factors_rejects_invalid_inputs() -> None:
    with pytest.raises(ValueError, match="must be >= 0") as caught:
        calculate_scaling_factors(-1, 10, 100, 20)

    assert not isinstance(caught.value, InputError)

    with pytest.raises(InputError, match="spike_ip"):
        calculate_scaling_factors(100, 0, 100, 20)


# Each zero divisor is refused; none is a 'ZeroDivisionError'. A zero total is
# refused earlier, by 'validate_counts', so only our own code can bring one.
ZERO_COUNT_CASES = (
    pytest.param((0, 0, 100, 20), "IP totals are zero", id="total_ip"),
    pytest.param((100, 10, 0, 0), "Input totals are zero", id="total_input"),
    pytest.param((100, 0, 100, 20), "'spike_ip' is 0", id="spike_ip"),
    pytest.param((100, 10, 100, 0), "'spike_in' is 0", id="spike_in"),
)


@pytest.mark.parametrize(("counts", "message"), ZERO_COUNT_CASES)
def test_calculate_scaling_factors_refuses_a_zero_divisor(
    counts: tuple[int, int, int, int],
    message: str,
) -> None:
    with pytest.raises(ValueError, match=message) as caught:
        calculate_scaling_factors(*counts)

    is_bug = "totals are zero" in message

    assert isinstance(caught.value, InputError) is not is_bug


@pytest.mark.parametrize(
    ("counts", "message"),
    (
        pytest.param(("0", "0", "5", "5"), "IP totals are zero", id="ip"),
        pytest.param(("5", "5", "0", "0"), "Input totals are zero", id="in"),
    ),
)
def test_validate_counts_refuses_a_zero_total(
    counts: tuple[str, str, str, str],
    message: str,
) -> None:
    main_ip, spike_ip, main_in, spike_in = counts
    args = parse_args(
        [
            "--coef",
            "fractional",
            "--main_ip",
            main_ip,
            "--spike_ip",
            spike_ip,
            "--main_in",
            main_in,
            "--spike_in",
            spike_in,
        ],
    )

    with pytest.raises(InputError, match=message):
        validate_counts(args)


@pytest.mark.parametrize("dp", [None, 2])
def test_emit_output_writes_text_through_format_value(
    dp: int | None,
    capsys: pytest.CaptureFixture[str],
) -> None:
    factors = dict.fromkeys(COEF_ORDER, 1 / 3)

    emit_output(factors, "all", "tsv", dp)

    rows = capsys.readouterr().out.splitlines()[1:]

    assert rows == [f"{key}\t{format_value(1 / 3, dp)}" for key in COEF_ORDER]


@pytest.mark.parametrize("coef", ["all", COEF_ORDER[1]])
@pytest.mark.parametrize(("dp", "value"), [(None, "123.456"), (2, "120")])
def test_emit_output_writes_the_exact_tsv_text(
    coef: str,
    dp: int | None,
    value: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    factors = dict.fromkeys(COEF_ORDER, 123.456)
    keys = COEF_ORDER if coef == "all" else [coef]
    expected = "coef\tvalue\n" + "".join(f"{key}\t{value}\n" for key in keys)

    emit_output(factors, coef, "tsv", dp)

    assert capsys.readouterr().out == expected


@pytest.mark.parametrize("coef", ["all", COEF_ORDER[1]])
def test_emit_output_writes_tsv_through_the_shared_writer(
    coef: str,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls = []

    def record(path: str, header: list[str], rows: list[list[str]]) -> None:
        calls.append((path, header, [list(row) for row in rows]))

    monkeypatch.setattr(spike, "write_tsv", record)
    factors = dict.fromkeys(COEF_ORDER, 0.5)
    keys = COEF_ORDER if coef == "all" else [coef]

    emit_output(factors, coef, "tsv", None)

    assert calls == [("-", ["coef", "value"], [[key, "0.5"] for key in keys])]


def test_emit_output_rounds_json_numbers_to_significant_digits(
    capsys: pytest.CaptureFixture[str],
) -> None:
    factors = dict.fromkeys(COEF_ORDER, 123.456)
    factors[COEF_ORDER[0]] = -0.0

    emit_output(factors, "all", "json", 2)

    text = capsys.readouterr().out

    payload = json.loads(text)

    assert "-0.0" not in text
    assert payload[COEF_ORDER[0]] == 0.0
    assert payload[COEF_ORDER[1]] == 120.0


@pytest.mark.parametrize("output_format", ["plain", "tsv", "json"])
def test_emit_output_rounds_one_coefficient_to_significant_digits(
    output_format: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    key = COEF_ORDER[1]
    factors = dict.fromkeys(COEF_ORDER, 123.456)
    expected = {
        "plain": "120\n",
        "tsv": f"coef\tvalue\n{key}\t120\n",
        "json": json.dumps({key: 120.0}) + "\n",
    }

    emit_output(factors, key, output_format, 2)

    assert capsys.readouterr().out == expected[output_format]


def test_main_per_spike_is_yeast_material_per_reference() -> None:
    """
    'main_per_spike' is the IP-over-input ratio of main over spike counts.

    It divides main by spike counts within each sample, then takes the
    IP-over-input ratio.
    """

    vals = calculate_scaling_factors(100, 10, 100, 20)

    assert vals["main_per_spike"] == pytest.approx((100 / 10) / (100 / 20))


def test_main_per_spike_restores_what_norm_divided_out() -> None:
    """
    'main_per_spike' cancels the main-count division of a 'norm' track.

    A 'norm' track divides by its own main count, so the coefficient that
    cancels that division is 'chiprx_alpha_ratio' times the main-count ratio.
    This identity is why 'main_per_spike' is the exact partner of 'norm'.
    """

    main_ip, spike_ip, main_in, spike_in = 16568363, 284655, 18576743, 364252
    vals = calculate_scaling_factors(main_ip, spike_ip, main_in, spike_in)

    assert vals["main_per_spike"] == pytest.approx(
        vals["chiprx_alpha_ratio"] * (main_ip / main_in), rel=1e-15
    )


def test_fractional_approaches_main_per_spike_as_spike_share_falls() -> None:
    """
    'fractional' approaches 'main_per_spike' as the spike-in share falls.

    'fractional' divides by the whole library, 'main_per_spike' by the main
    counts alone, so they differ by the ratio of main shares. The gap shrinks
    with the spike-in share and vanishes in the limit.
    """

    main_ip, spike_ip, main_in, spike_in = 16568363, 284655, 18576743, 364252
    vals = calculate_scaling_factors(main_ip, spike_ip, main_in, spike_in)

    share_ip = spike_ip / (main_ip + spike_ip)
    share_in = spike_in / (main_in + spike_in)

    assert vals["fractional"] * (1 - share_ip) / (1 - share_in) == (
        pytest.approx(vals["main_per_spike"], rel=1e-15)
    )

    # A thousandfold smaller spike-in share collapses the gap.
    lean = calculate_scaling_factors(main_ip, 285, main_in, 364)

    assert lean["fractional"] == pytest.approx(
        lean["main_per_spike"], rel=1e-4
    )


def test_main_per_spike_rejects_a_zero_main_input() -> None:
    """
    'main_per_spike' refuses a zero 'main_in'.

    It is the only coefficient that divides by 'main_in', so it is the only one
    that has to guard against it being zero.
    """

    with pytest.raises(InputError, match="main_in"):
        calculate_scaling_factors(100, 10, 0, 20, required=("main_per_spike",))
