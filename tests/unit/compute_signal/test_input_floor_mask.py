#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_input_floor_mask.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Test the input floor for tracks made under an exclusion mask.
"""

import math
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.cli.compute_input_floor import (
    InputFloorValidationError,
    compute_input_floor,
    main,
)
from protocol_chipseq_signal_norm.utilities.utils_check import InputError

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "compute_signal"
BAM = str(FIXTURES / "bam" / "pe" / "mask.bam")
CLASSES = str(FIXTURES / "bam" / "pe" / "classes.bam")
CRAM = str(FIXTURES / "cram" / "pe" / "classes.cram")
REF = str(FIXTURES / "reference" / "classes.fa")
MASKS = FIXTURES / "mask"
REGIONS = str(MASKS / "accepted" / "regions.bed")
EMPTY = str(MASKS / "accepted" / "empty.bed")
BOTH = str(MASKS / "species" / "both.bed")
SIZES = str(MASKS / "species" / "both.sizes")

# The mask 'regions.bed' covers 81 bases of the 1205 of the file, and 2 of its
# 12 fragments lie wholly inside the regions.
SIZ_GEN = 1205
N_MASKED = 81
N_FRG = 12
N_FRG_LEFT = 10


def floor_of(n_frg: int, siz_bin: int, siz_gen: int) -> float:
    """
    Return the floor that the formula gives.
    """

    share = siz_bin / siz_gen

    return n_frg * share / (1 - share)


@pytest.mark.parametrize(
    ("mode", "n_frg", "n_left"),
    [("frag", N_FRG, N_FRG_LEFT), ("norm", 1, 1)],
)
def test_mask_leaves_out_its_fragments_and_its_bases(
    mode: str,
    n_frg: int,
    n_left: int,
    capsys: pytest.CaptureFixture[str],
) -> None:
    masked = compute_input_floor(
        BAM,
        10,
        SIZ_GEN,
        mode=mode,
        fil_mask=REGIONS,
    )
    err = capsys.readouterr().err

    assert masked == pytest.approx(
        floor_of(n_left, 10, SIZ_GEN - N_MASKED),
        rel=1e-12,
    )
    assert "sha256=235d1122b4695ef8" in err
    assert "mode=clip" in err
    assert "The genome size used is 1124" in err

    path = BAM if mode == "frag" else "-"
    whole = compute_input_floor(path, 10, SIZ_GEN, mode=mode)

    assert whole == pytest.approx(floor_of(n_frg, 10, SIZ_GEN), rel=1e-12)
    assert capsys.readouterr().err == ""


@pytest.mark.parametrize(
    ("name", "n_masked"),
    [("regions_split", N_MASKED), ("overlapping", 300), ("abutting", 300)],
)
def test_each_masked_base_comes_off_once(name: str, n_masked: int) -> None:
    dep_min = compute_input_floor(
        BAM,
        10,
        SIZ_GEN,
        mode="norm",
        fil_mask=str(MASKS / "accepted" / f"{name}.bed"),
    )

    assert dep_min == floor_of(1, 10, SIZ_GEN - n_masked)


@pytest.mark.parametrize("threads", ["1", "8"])
def test_bam_and_cram_give_one_masked_floor(
    threads: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    options = [
        "--threads",
        threads,
        "--mode",
        "frag",
        "--siz_gen",
        "1200",
        "--fil_mask",
        str(MASKS / "accepted" / "other.bed"),
    ]

    assert main([*options, "--fil_in", CLASSES]) == 0

    bam = capsys.readouterr()

    assert main([*options, "--fil_in", CRAM, "--ref_fa", REF]) == 0

    cram = capsys.readouterr()

    # The mask has 100 bases, and one of nine fragments lies wholly inside.
    assert float(bam.out) == pytest.approx(floor_of(8, 10, 1100))
    assert cram == bam


@pytest.mark.parametrize("mode", ["frag", "norm"])
def test_mask_without_rows_changes_nothing(
    mode: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    options = ["--mode", mode, "--siz_gen", str(SIZ_GEN)]
    named = ["--fil_in", BAM]

    assert main([*options, *(named if mode == "frag" else [])]) == 0

    without = capsys.readouterr()

    assert main([*options, *named, "--fil_mask", EMPTY]) == 0

    assert capsys.readouterr() == without


@pytest.mark.parametrize("mode", ["frag", "norm"])
def test_chr_siz_only_checks(
    mode: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    options = ["--mode", mode, "--fil_in", BAM, "--siz_gen", str(SIZ_GEN)]
    one = [*options, "--fil_mask", REGIONS]

    assert main(one) == 0

    without = capsys.readouterr()

    assert main([*one, "--chr_siz", SIZES]) == 0
    assert capsys.readouterr() == without

    # The rows of the other species take nothing off this genome.
    assert main([*options, "--fil_mask", BOTH, "--chr_siz", SIZES]) == 0
    assert capsys.readouterr().out == without.out


@pytest.mark.parametrize(
    ("options", "message"),
    [
        pytest.param(
            ["--fil_mask", BOTH],
            "--chr_siz",
            id="unknown_chromosome",
        ),
        pytest.param(
            [
                "--fil_mask",
                REGIONS,
                "--chr_siz",
                str(MASKS / "species" / "wrong_length.sizes"),
            ],
            "1004",
            id="other_length",
        ),
        pytest.param(
            ["--fil_mask", REGIONS, "--flags_pe", "99"],
            "see issue #79",
            id="flags",
        ),
        pytest.param(
            ["--fil_mask", str(MASKS / "missing.bed")],
            "missing.bed",
            id="missing_mask",
        ),
        pytest.param(
            ["--mode_mask", "clip"],
            "'--mode_mask' is for '--fil_mask'",
            id="mode_without_mask",
        ),
        pytest.param(
            ["--fil_mask", REGIONS, "--siz_gen", "91"],
            "What is left must be more than 'siz_bin' (10)",
            id="nothing_left",
        ),
    ],
)
def test_main_refuses_what_does_not_fit_a_mask(
    options: list[str],
    message: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    assert main(["--mode", "frag", "--fil_in", BAM, *options]) == 2

    captured = capsys.readouterr()

    assert captured.out == ""
    assert message in captured.err


@pytest.mark.parametrize("mode", ["frag", "norm"])
@pytest.mark.parametrize(
    ("given", "message"),
    [
        ([], "'--fil_in' is required with '--fil_mask'"),
        (["--fil_in", "-", "--fmt_in", "bam"], "a named BAM or CRAM"),
        (["--fil_in", "reads.bed"], "a named BAM or CRAM"),
        (["--fil_in", CRAM], "CRAM input requires '--ref_fa'"),
    ],
)
def test_main_needs_a_header_for_a_mask(
    mode: str,
    given: list[str],
    message: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    assert main(["--mode", mode, "--fil_mask", REGIONS, *given]) == 2

    captured = capsys.readouterr()

    assert captured.out == ""
    assert message in captured.err


def test_main_refuses_a_mask_for_a_track(
    capsys: pytest.CaptureFixture[str],
) -> None:
    assert main(["--fil_in", "x.bedGraph", "--fil_mask", REGIONS]) == 2

    err = capsys.readouterr().err

    assert "'--fil_mask' is for '--mode frag' or '--mode norm'" in err


def test_main_ignores_chr_siz_without_a_mask(
    capsys: pytest.CaptureFixture[str],
    recwarn: pytest.WarningsRecorder,
) -> None:
    options = ["--mode", "norm", "--siz_gen", str(SIZ_GEN)]

    assert main(options) == 0

    without = capsys.readouterr()

    assert main([*options, "--chr_siz", str(MASKS / "missing.sizes")]) == 0

    given = capsys.readouterr()

    assert given.out == without.out
    assert "'--chr_siz'" in given.err

    # The command does not pass the option on, so nothing warns a second time.
    assert not recwarn.list


def test_verbose_reports_the_mask_after_the_input(
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = main(
        [
            "--verbose",
            "--mode",
            "norm",
            "--fil_in",
            BAM,
            "--siz_gen",
            str(SIZ_GEN),
            "--fil_mask",
            BOTH,
            "--chr_siz",
            SIZES,
        ],
    )
    lines = [
        line
        for line in capsys.readouterr().err.splitlines()
        if line.startswith("--")
    ]

    assert status == 0
    assert [line.split(maxsplit=1)[0] for line in lines] == [
        "--verbose",
        "--mode",
        "--fil_in",
        "--skp_pfx",
        "--fil_mask",
        "--mode_mask",
        "--chr_siz",
        "--siz_bin",
        "--siz_gen",
        "--dp",
    ]


@pytest.mark.parametrize(
    ("path", "options", "message"),
    [
        (BAM, {"mode": "dist"}, "for modes 'frag' and 'norm'"),
        ("-", {"mode": "frag", "fmt_in": "bam"}, "a named BAM or CRAM"),
        ("reads.bed", {"mode": "norm"}, "a named BAM or CRAM"),
        (BAM, {"mode": "frag", "paired_flags": {99}}, "see issue #79"),
        (BAM, {"mode": "frag", "single_flags": {0}}, "see issue #79"),
    ],
)
def test_callable_refuses_what_a_mask_cannot_act_on(
    path: str,
    options: dict[str, object],
    message: str,
) -> None:
    with pytest.raises(ValueError, match=message):
        compute_input_floor(path, 10, SIZ_GEN, fil_mask=REGIONS, **options)


def test_callable_warns_of_chr_siz_without_a_mask() -> None:
    with pytest.warns(UserWarning, match="'chr_siz' has no effect"):
        dep_min = compute_input_floor(
            "-",
            10,
            SIZ_GEN,
            mode="norm",
            chr_siz=SIZES,
        )

    assert math.isclose(dep_min, floor_of(1, 10, SIZ_GEN))


def test_callable_reports_a_bad_mask_as_bad_input() -> None:
    with pytest.raises(InputError, match="SP_I"):
        compute_input_floor(BAM, 10, SIZ_GEN, mode="norm", fil_mask=BOTH)

    with pytest.raises(InputFloorValidationError, match="requires '--ref_fa'"):
        compute_input_floor(CRAM, 10, SIZ_GEN, mode="norm", fil_mask=REGIONS)

    with pytest.raises(InputFloorValidationError, match="excludes 81 bases"):
        compute_input_floor(BAM, 10, 91, mode="norm", fil_mask=REGIONS)
