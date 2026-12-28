#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_opt_applicability.py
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
Tests of 'HELP.PARAMETER.APPLICABILITY' in the compute_signal Python layer.

Each case gives a parameter where it has no effect and checks that it is
refused or warned about, never ignored silently.
"""

from __future__ import annotations

import argparse
import json
from collections.abc import Callable
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.cli import compute_pseudo as pseudo
from protocol_chipseq_signal_norm.cli import compute_pseudo_deeptools as dtools
from protocol_chipseq_signal_norm.cli import compute_signal as signal
from protocol_chipseq_signal_norm.cli import compute_signal_ratio as ratio
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_cli import (
    check_opts_apply,
    find_supplied,
)
from protocol_chipseq_signal_norm.utilities.utils_stabilizer import (
    compute_pseudo_edger,
    determine_coef_eff,
    iter_vals_bdg,
    pick_stabilizer,
)

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures"
FIL_A = str(FIXTURES / "compute_pseudo" / "bedgraph" / "pair_A.bedGraph")
FIL_B = str(FIXTURES / "compute_pseudo" / "bedgraph" / "pair_B.bedGraph")
BAM_SE = str(FIXTURES / "compute_signal" / "bam" / "se" / "tiny_se.bam")
REF_FA = str(FIXTURES / "compute_signal" / "reference" / "tiny.fa")


# The function 'find_supplied' reports what argparse took from the command
# line, in any spelling that argparse accepts: joined, abbreviated, or
# repeated, with or without an optional value, and with the default given
# explicitly.
SPELLINGS = (
    ([], set()),
    (["--coef", "0.05"], {"coef"}),
    (["--coef=0.05"], {"coef"}),
    (["-c", "0.05"], {"coef"}),
    (["-c0.05"], {"coef"}),
    (["-sp", "#"], {"skp_pfx"}),
    (["-s", "max"], {"sym"}),
    (["-v", "-c", "0.05"], {"verbose", "coef"}),
    (["-vc", "0.05"], {"verbose", "coef"}),
    (["-vc0.05"], {"verbose", "coef"}),
    (["-vvs", "max"], {"verbose", "sym"}),
    (["--co", "0.05"], {"coef"}),
    (["--coef", "1", "-c", "2"], {"coef"}),
    (["--coef", "none"], {"coef"}),
    (["--coef=--sym"], {"coef"}),
    (["--report"], {"report"}),
    (["--report", "n.txt", "-v"], {"report", "verbose"}),
    (["--quiet"], {"quiet"}),
)


@pytest.mark.parametrize(("argv", "expected"), SPELLINGS)
def test_find_supplied_reads_every_spelling(
    argv: list[str],
    expected: set[str],
) -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("-v", "--verbose", action="store_true")
    parser.add_argument("-c", "--coef", dest="coef", default="none")
    parser.add_argument("-sp", "--skp_pfx", dest="skp_pfx")
    parser.add_argument("-s", "--sym", dest="sym")
    parser.add_argument("--report", nargs="?", const="auto")
    parser.add_argument(
        "--quiet",
        action="store_true",
        default=argparse.SUPPRESS,
    )
    args = parser.parse_args(argv)

    assert find_supplied(parser, argv, args) == expected


def test_find_supplied_takes_no_option_after_a_double_hyphen() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("name")
    parser.add_argument("-c", "--coef", dest="coef")
    parser.add_argument("-s", "--sym", dest="sym")
    argv = ["--coef", "1", "--", "--sym"]
    args = parser.parse_args(argv)

    assert find_supplied(parser, argv, args) == {"name", "coef"}


def test_find_supplied_leaves_the_parsed_values_alone() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("-c", "--coef", default="none")
    parser.add_argument("-s", "--sym", default="max")
    args = parser.parse_args(["-c", "1"])

    find_supplied(parser, ["-c", "1"], args)

    assert vars(args) == {"coef": "1", "sym": "max"}


def test_check_opts_apply_refuses_warns_and_passes(
    capsys: pytest.CaptureFixture[str],
) -> None:
    opts = {"coef": "--coef"}

    with pytest.raises(InputError) as caught:
        check_opts_apply({"coef"}, "refuse", opts, "'A'", "'B'")

    assert str(caught.value) == (
        "'--coef' is for 'A'; it has no effect with 'B'."
    )

    check_opts_apply({"coef"}, "warn", opts, "'A'", "'B'")
    check_opts_apply(set(), "refuse", opts, "'A'", "'B'")

    assert capsys.readouterr().err == (
        "Note: '--coef' has no effect with 'B' and is ignored.\n"
    )


# Library parameters given where they cannot act raise.
RAISING = (
    pytest.param(
        lambda: pick_stabilizer([1.0], "frc_mdn_nz", qntl_pct=5.0),
        id="pick_stabilizer qntl_pct",
    ),
    pytest.param(
        lambda: pick_stabilizer([1.0], "min_nz", qntl_rule="floor"),
        id="pick_stabilizer qntl_rule",
    ),
    pytest.param(
        lambda: pick_stabilizer([1.0], "qntl_nz", coef=0.5),
        id="pick_stabilizer coef",
    ),
    pytest.param(
        lambda: determine_coef_eff("bogus", 0.5),
        id="determine_coef_eff method",
    ),
    pytest.param(
        lambda: list(iter_vals_bdg(FIL_A, eps=1.0, mode_nz="off")),
        id="iter_vals_bdg eps",
    ),
    pytest.param(
        lambda: list(iter_vals_bdg(FIL_A, mode_nz="open", nz_policy="off")),
        id="iter_vals_bdg mode_nz",
    ),
    pytest.param(
        lambda: compute_pseudo_edger(
            typ_sig="count",
            n_ovlp_a=6.0,
            n_ovlp_b=18.0,
            n_frg_a=2.0,
        ),
        id="compute_pseudo_edger n_frg",
    ),
    pytest.param(
        lambda: compute_pseudo_edger(
            typ_sig="norm",
            n_ovlp_a=6.0,
            n_ovlp_b=18.0,
            n_frg_a=2.0,
            n_frg_b=6.0,
            total_a=6.0,
        ),
        id="compute_pseudo_edger total",
    ),
    pytest.param(
        lambda: compute_pseudo_edger(
            typ_sig="CPM",
            n_ovlp_a=6.0,
            n_ovlp_b=18.0,
            scale_a=1.0,
        ),
        id="compute_pseudo_edger scale",
    ),
)


@pytest.mark.parametrize("call", RAISING)
def test_library_refuses_a_parameter_that_cannot_act(
    call: Callable[[], object],
) -> None:
    with pytest.raises(ValueError, match="no effect|Unknown") as caught:
        call()

    assert not isinstance(caught.value, InputError)


def test_library_warns_about_an_unused_bin_width() -> None:
    with pytest.warns(UserWarning, match="'siz_bin' has no effect with 'CPM'"):
        compute_pseudo_edger(
            typ_sig="CPM",
            n_ovlp_a=6.0,
            n_ovlp_b=18.0,
            siz_bin=10,
        )


# CLI options given where they have no effect: argv and the message expected.
REFUSED_CLI = (
    pytest.param(
        pseudo.main,
        ["--method", "frc_mdn_nz", "--prior_count", "1"],
        "'--prior_count' is for '--method edger'",
        id="compute_pseudo prior_count",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "frc_mdn_nz", "--typ_sig", "count"],
        "'--typ_sig' is for '--method edger'",
        id="compute_pseudo typ_sig",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "frc_mdn_nz", "--siz_bin", "10"],
        "'--siz_bin' is for '--method edger'",
        id="compute_pseudo siz_bin",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "frc_mdn_nz", "--n_ovlp_A", "6"],
        "'--n_ovlp_A' is for '--method edger'",
        id="compute_pseudo n_ovlp_A",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "frc_mdn_nz", "--n_ovlp_B", "18"],
        "'--n_ovlp_B' is for '--method edger'",
        id="compute_pseudo n_ovlp_B",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "frc_mdn_nz", "--n_frg_A", "2"],
        "'--n_frg_A' is for '--method edger'",
        id="compute_pseudo n_frg_A",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "frc_mdn_nz", "--n_frg_B", "2"],
        "'--n_frg_B' is for '--method edger'",
        id="compute_pseudo n_frg_B",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "qntl_nz", "--coef", "0.5"],
        "'--coef' is for '--method frc_mdn_nz'",
        id="compute_pseudo coef",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "min_nz", "--qntl_nz", "5"],
        "'--qntl_nz' is for '--method qntl_nz'",
        id="compute_pseudo qntl_nz",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "min_nz", "--mode_nz", "off", "--eps", "1"],
        "'--eps' is for '--mode_nz closed' or 'open'",
        id="compute_pseudo eps",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "CPM", "--sf_A", "1", "--sf_B", "1"],
        "'--sf_A' is for '--typ_sig RPGC'",
        id="compute_pseudo_deeptools sf",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "CPM", "--sf_B", "1"],
        "'--sf_B' is for '--typ_sig RPGC'",
        id="compute_pseudo_deeptools sf_B",
    ),
)


@pytest.mark.parametrize(("main", "argv", "message"), REFUSED_CLI)
def test_pseudo_clis_refuse(
    main: Callable[[list[str]], int],
    argv: list[str],
    message: str,
    run_refused: Callable[..., str],
) -> None:
    caught = run_refused(main, ["--fil_A", FIL_A, "--fil_B", FIL_B, *argv])

    assert message in caught


WARNED_CLI = (
    pytest.param(
        pseudo.main,
        ["--method", "edger", "--typ_sig", "count", "--siz_bin", "10"],
        "'--siz_bin' has no effect",
        id="compute_pseudo siz_bin",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "edger", "--typ_sig", "count", "--n_frg_A", "2"],
        "'--n_frg_A' has no effect",
        id="compute_pseudo n_frg",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "CPM", "--siz_bin", "10"],
        "'--siz_bin' has no effect",
        id="compute_pseudo_deeptools siz_bin",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "edger", "--typ_sig", "count", "--skp_pfx", "track"],
        "'--skp_pfx' has no effect",
        id="compute_pseudo skp_pfx",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "CPM", "--skp_pfx", "track"],
        "'--skp_pfx' has no effect",
        id="compute_pseudo_deeptools skp_pfx",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "edger", "--typ_sig", "count"],
        "'--fil_A' has no effect with '--n_ovlp_A' given",
        id="compute_pseudo fil_A",
    ),
    pytest.param(
        pseudo.main,
        ["--method", "edger", "--typ_sig", "count"],
        "'--fil_B' has no effect with '--n_ovlp_B' given",
        id="compute_pseudo fil_B",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "CPM"],
        "'--fil_A' has no effect with '--n_ovlp_A' given",
        id="compute_pseudo_deeptools fil_A",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "CPM"],
        "'--fil_B' has no effect with '--n_ovlp_B' given",
        id="compute_pseudo_deeptools fil_B",
    ),
)


@pytest.mark.parametrize(("main", "argv", "message"), WARNED_CLI)
def test_pseudo_clis_warn_when_no_track_is_read(
    main: Callable[[list[str]], int],
    argv: list[str],
    message: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = main(
        [
            "--fil_A",
            FIL_A,
            "--fil_B",
            FIL_B,
            "--n_ovlp_A",
            "6",
            "--n_ovlp_B",
            "18",
            *argv,
        ],
    )

    assert status == 0
    assert message in capsys.readouterr().err


# Counts that cannot act draw a warning and leave the result unchanged. With a
# whole-count type, a track's fragment count only checks an overlap count
# inferred from that track, so it does nothing when that count is given. With
# one track, B copies A, so '--n_frg_B' and '--sf_B' do nothing.
UNUSED_COUNT = (
    pytest.param(
        pseudo.main,
        [
            "--method",
            "edger",
            "--typ_sig",
            "count",
            "--fil_B",
            FIL_B,
            "--n_ovlp_A",
            "6",
        ],
        ["--n_frg_A", "2"],
        "'--n_frg_A' has no effect with '--typ_sig count' and "
        "'--n_ovlp_A' given",
        id="compute_pseudo n_frg_A",
    ),
    pytest.param(
        pseudo.main,
        [
            "--method",
            "edger",
            "--typ_sig",
            "cpm",
            "--fil_A",
            FIL_A,
            "--n_ovlp_B",
            "18",
        ],
        ["--n_frg_B", "2"],
        "'--n_frg_B' has no effect with '--typ_sig cpm' and "
        "'--n_ovlp_B' given",
        id="compute_pseudo n_frg_B",
    ),
    pytest.param(
        pseudo.main,
        [
            "--method",
            "edger",
            "--typ_sig",
            "frag",
            "--n_ovlp_A",
            "6",
            "--n_frg_A",
            "2",
        ],
        ["--n_frg_B", "3"],
        "'--n_frg_B' has no effect with a single track",
        id="compute_pseudo n_frg_B one track",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "RPGC", "--n_ovlp_A", "6", "--sf_A", "1"],
        ["--sf_B", "2"],
        "'--sf_B' has no effect with a single track",
        id="compute_pseudo_deeptools sf_B one track",
    ),
)


@pytest.mark.parametrize(("main", "argv", "extra", "message"), UNUSED_COUNT)
def test_pseudo_clis_warn_about_an_unused_count(
    main: Callable[[list[str] | None], int],
    argv: list[str],
    extra: list[str],
    message: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    status_expected = main(argv)
    expected = capsys.readouterr()

    status = main([*argv, *extra])
    result = capsys.readouterr()

    assert status_expected == 0
    assert "has no effect" not in expected.err
    assert status == 0
    assert message in result.err
    assert result.out == expected.out


# Each CLI with the arguments that select edgeR's prior from a count alone.
COUNT_ONLY = (
    pytest.param(
        pseudo.main,
        ["--method", "edger", "--typ_sig", "count"],
        id="compute_pseudo",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "CPM"],
        id="compute_pseudo_deeptools",
    ),
)


@pytest.mark.parametrize(("main", "argv"), COUNT_ONLY)
def test_pseudo_clis_neither_need_nor_check_an_unread_track(
    main: Callable[[list[str]], int],
    argv: list[str],
    capsys: pytest.CaptureFixture[str],
) -> None:
    assert main([*argv, "--n_ovlp_A", "6"]) == 0

    expected = capsys.readouterr()

    assert "has no effect" not in expected.err

    status = main([*argv, "--n_ovlp_A", "6", "--fil_A", "missing.bedGraph"])
    result = capsys.readouterr()

    assert status == 0
    assert "'--fil_A' has no effect with '--n_ovlp_A' given" in result.err
    assert result.out == expected.out


def test_compute_pseudo_summary_does_not_record_an_unread_track(
    capsys: pytest.CaptureFixture[str],
) -> None:
    argv = ["--method", "edger", "--typ_sig", "count", "--prt_jsn"]

    status = pseudo.main([*argv, "--fil_A", FIL_A, "--n_ovlp_A", "6"])
    summary = json.loads(capsys.readouterr().out.splitlines()[-1])

    assert status == 0
    assert summary["fil_A"] is None


REQUIRED_TRACK = (
    pytest.param(
        pseudo.main,
        ["--method", "edger", "--typ_sig", "count"],
        "'--fil_A' is required unless '--method edger' is given '--n_ovlp_A'",
        id="compute_pseudo fil_A",
    ),
    pytest.param(
        pseudo.main,
        [
            "--method",
            "edger",
            "--typ_sig",
            "unadj",
            "--fil_A",
            FIL_A,
            "--n_ovlp_A",
            "6",
            "--n_ovlp_B",
            "18",
            "--n_frg_A",
            "2",
            "--n_frg_B",
            "3",
        ],
        "'--fil_B' is required for '--typ_sig unadj' with two tracks",
        id="compute_pseudo unadj fil_B",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "CPM"],
        "'--fil_A' is required unless '--n_ovlp_A' is given.",
        id="compute_pseudo_deeptools fil_A",
    ),
)


@pytest.mark.parametrize(("main", "argv", "message"), REQUIRED_TRACK)
def test_pseudo_clis_require_a_track_that_is_read(
    main: Callable[[list[str]], int],
    argv: list[str],
    message: str,
    run_refused: Callable[..., str],
) -> None:
    caught = run_refused(main, argv)

    assert message in caught


# The 'unadj' method reads both tracks for their column totals, so the tracks
# and the bin width that checks them act even with both overlap counts given.
UNADJ = [
    "--method",
    "edger",
    "--typ_sig",
    "unadj",
    "--fil_A",
    FIL_A,
    "--fil_B",
    FIL_B,
    "--n_ovlp_A",
    "6",
    "--n_ovlp_B",
    "18",
    "--n_frg_A",
    "2",
    "--n_frg_B",
    "3",
]


def test_compute_pseudo_reads_tracks_and_bin_width_for_unadj(
    capsys: pytest.CaptureFixture[str],
    run_refused: Callable[..., str],
) -> None:
    assert pseudo.main([*UNADJ, "--siz_bin", "10"]) == 0
    assert "has no effect" not in capsys.readouterr().err

    caught = run_refused(pseudo.main, [*UNADJ, "--siz_bin", "20"])

    assert "disagrees with" in caught


# The 'compute_signal' options that do nothing for the output being written.
SIGNAL_REFUSED = (
    (["--method", "unadj"], "'--method' is for bedGraph output"),
    (["--scl_fct", "2"], "'--scl_fct' is for bedGraph output"),
    (["--siz_bin", "10"], "'--siz_bin' is for bedGraph output"),
)


@pytest.mark.parametrize(("argv", "message"), SIGNAL_REFUSED)
def test_compute_signal_refuses_signal_options_for_bed(
    argv: list[str],
    message: str,
    tmp_path: Path,
    run_refused: Callable[..., str],
) -> None:
    caught = run_refused(
        signal.main,
        ["--fil_in", BAM_SE, "--fil_out", str(tmp_path / "x.bed"), *argv],
    )

    assert message in caught


# A report-only run (no '--fil_out') builds no track either.
REPORT_ONLY_REFUSED = (
    (["--method", "unadj"], "'--method' is for bedGraph output"),
    (["--scl_fct", "2"], "'--scl_fct' is for bedGraph output"),
)


@pytest.mark.parametrize(("argv", "message"), REPORT_ONLY_REFUSED)
def test_compute_signal_refuses_signal_options_for_report_only(
    argv: list[str],
    message: str,
    tmp_path: Path,
    run_refused: Callable[..., str],
) -> None:
    caught = run_refused(
        signal.main,
        [
            "--fil_in",
            BAM_SE,
            "--report_n_frg",
            str(tmp_path / "x.n_frg.txt"),
            *argv,
        ],
    )

    assert message in caught
    assert "a report-only run" in caught


# An ignored value is not checked, so an invalid one still only warns.
@pytest.mark.parametrize(
    "argv",
    [
        ["--dp", "3"],
        ["--engine", "window"],
        ["--siz_win", "20"],
        ["--dp", "-1"],
        ["--siz_win", "0"],
    ],
    ids=["dp", "engine", "siz_win", "invalid dp", "invalid siz_win"],
)
def test_compute_signal_warns_for_report_only(
    argv: list[str],
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = signal.main(
        [
            "--fil_in",
            BAM_SE,
            "--report_n_frg",
            str(tmp_path / "x.n_frg.txt"),
            *argv,
        ],
    )
    err = capsys.readouterr().err

    assert status == 0
    assert (tmp_path / "x.n_frg.txt").exists()
    assert f"Note: '{argv[0]}' has no effect with a report-only run" in err


# The flag '--siz_bin' sizes only the track and the overlap report.
@pytest.mark.parametrize(
    "fil_out", [None, "x.bed"], ids=["report-only", "bed"]
)
def test_compute_signal_refuses_siz_bin_without_overlap_report(
    fil_out: str | None,
    tmp_path: Path,
    run_refused: Callable[..., str],
) -> None:
    argv = ["--fil_in", BAM_SE, "--report_n_frg", str(tmp_path / "x.txt")]

    if fil_out is not None:
        argv += ["--fil_out", str(tmp_path / fil_out)]

    caught = run_refused(signal.main, [*argv, "--siz_bin", "20"])

    assert "'--siz_bin' is for bedGraph output or '--report_n_ovlp'" in str(
        caught,
    )


def test_compute_signal_takes_siz_bin_for_overlap_report(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = signal.main(
        [
            "--fil_in",
            BAM_SE,
            "--report_n_ovlp",
            str(tmp_path / "x.n_ovlp.txt"),
            "--siz_bin",
            "20",
        ],
    )

    assert status == 0
    assert "has no effect" not in capsys.readouterr().err


SIGNAL_WARNED = (
    pytest.param("x.bed", ["--dp", "3"], "'--dp'", id="bed dp"),
    pytest.param(
        "x.bed", ["--engine", "window"], "'--engine'", id="bed engine"
    ),
    pytest.param(
        "x.bedGraph", ["--siz_win", "20"], "'--siz_win'", id="chrom siz_win"
    ),
    pytest.param(
        "x.bedGraph", ["--ref_fa", REF_FA], "'--ref_fa'", id="BAM ref_fa"
    ),
    pytest.param(
        "x.bedGraph",
        ["--ref_fa", "missing.fa"],
        "'--ref_fa'",
        id="BAM missing ref_fa",
    ),
    pytest.param(
        "x.bedGraph",
        ["--siz_win", "0"],
        "'--siz_win'",
        id="chrom invalid siz_win",
    ),
    pytest.param(
        "x.bed", ["--siz_win", "0"], "'--siz_win'", id="bed invalid siz_win"
    ),
)


@pytest.mark.parametrize(("name", "argv", "flag"), SIGNAL_WARNED)
def test_compute_signal_warns_and_runs(
    name: str,
    argv: list[str],
    flag: str,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = signal.main(
        ["--fil_in", BAM_SE, "--fil_out", str(tmp_path / name), *argv],
    )

    assert status == 0
    assert f"Note: {flag} has no effect with" in capsys.readouterr().err


def test_compute_signal_stays_silent_for_options_that_apply(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = signal.main(
        [
            "--fil_in",
            BAM_SE,
            "--fil_out",
            str(tmp_path / "x.bedGraph"),
            "--engine",
            "window",
            "--siz_win",
            "20",
            "--dp",
            "3",
        ],
    )

    assert status == 0
    assert "has no effect" not in capsys.readouterr().err


# A short option joined to '-v' is given as much as one apart from it: the run
# ends, prints, and writes the same, and an option that cannot act is refused
# or warned about either way. The last column is text that standard error must
# hold. No short option of 'compute_pseudo_deeptools' can follow '-v', so its
# case joins the value, after '=', instead.
JOINED = (
    pytest.param(
        pseudo.main,
        ["--fil_A", FIL_A, "--method", "min_nz"],
        ["-v", "-e", "1"],
        ["-ve", "1"],
        "",
        id="compute_pseudo eps",
    ),
    pytest.param(
        pseudo.main,
        ["--fil_A", FIL_A, "--method", "min_nz", "--mode_nz", "off"],
        ["-v", "-e", "1"],
        ["-ve", "1"],
        "'--eps' is for '--mode_nz closed' or 'open'",
        id="compute_pseudo eps refused",
    ),
    pytest.param(
        pseudo.main,
        ["--fil_A", FIL_A, "--method", "qntl_nz"],
        ["-v", "-c", "0.5"],
        ["-vc", "0.5"],
        "'--coef' is for '--method frc_mdn_nz'",
        id="compute_pseudo coef refused",
    ),
    pytest.param(
        pseudo.main,
        ["--fil_A", FIL_A, "--method", "min_nz"],
        ["-v", "-q", "5"],
        ["-vq", "5"],
        "'--qntl_nz' is for '--method qntl_nz'",
        id="compute_pseudo qntl_nz refused",
    ),
    pytest.param(
        dtools.main,
        ["--typ_sig", "CPM", "--n_ovlp_A", "6", "--n_ovlp_B", "18"],
        ["-sb", "10"],
        ["-sb=10"],
        "Note: '--siz_bin' has no effect",
        id="compute_pseudo_deeptools siz_bin warned",
    ),
    pytest.param(
        signal.main,
        ["--fil_in", BAM_SE, "--fil_out", "x.bedGraph", "--siz_win", "20"],
        ["-v", "-t", "1"],
        ["-vt", "1"],
        "Note: '--siz_win' has no effect",
        id="compute_signal threads",
    ),
    pytest.param(
        ratio.main,
        ["--fil_A", FIL_A, "--fil_B", FIL_B, "--fil_out", "x.bedGraph"],
        ["-v", "-e", "1.5"],
        ["-ve", "1.5"],
        "",
        id="compute_signal_ratio eps",
    ),
    pytest.param(
        ratio.main,
        [
            "--fil_A",
            FIL_A,
            "--fil_B",
            FIL_B,
            "--fil_out",
            "x.bedGraph",
            "--dep_min",
            "1",
        ],
        ["-v", "-e", "0.5"],
        ["-ve", "0.5"],
        "Note: '--eps' has no effect",
        id="compute_signal_ratio eps warned",
    ),
)


@pytest.mark.parametrize(
    ("main", "base", "apart", "joined", "message"),
    JOINED,
)
def test_joined_short_options_act_as_separate_ones(
    main: Callable[[list[str]], int],
    base: list[str],
    apart: list[str],
    joined: list[str],
    message: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.chdir(tmp_path)
    fil_out = Path("x.bedGraph")
    ends = []

    for argv in (apart, joined):
        status = main([*base, *argv])
        result = capsys.readouterr()
        track = fil_out.read_bytes() if fil_out.exists() else None
        ends.append((status, result.out, result.err, track))

    assert ends[0] == ends[1]
    assert message in ends[1][2]
    assert ends[1][2].count("Note: ") == message.count("Note: ")


# The value of '--eps' reaches the calculation in either spelling.
@pytest.mark.parametrize("argv", (["-v", "-e", "1"], ["-ve", "1"]))
def test_compute_pseudo_applies_a_joined_eps(
    argv: list[str],
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = pseudo.main(["--fil_A", FIL_A, "--method", "min_nz", *argv])

    assert status == 0
    assert capsys.readouterr().out == "2\n"


# The denominator is clamped to at least '--dep_min', so with a minimum above
# '--eps' and no '--skip_00', '--eps' acts nowhere: it warns, its value is not
# checked, and the ratios match the run without it.
@pytest.mark.parametrize("eps", ("0.5", "-3"))
def test_compute_signal_ratio_warns_about_eps_below_dep_min(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    eps: str,
) -> None:
    argv = ["--fil_A", FIL_A, "--fil_B", FIL_B, "--dep_min", "1"]
    fil_exp = tmp_path / "expected.bedGraph"
    fil_out = tmp_path / "out.bedGraph"

    status_expected = ratio.main([*argv, "--fil_out", str(fil_exp)])
    expected = capsys.readouterr()

    status = ratio.main([*argv, "--fil_out", str(fil_out), "--eps", eps])
    result = capsys.readouterr()

    assert status_expected == 0
    assert "has no effect" not in expected.err
    assert status == 0
    assert (
        "Note: '--eps' has no effect with '--dep_min' above it and no "
        "'--skip_00' and is ignored." in result.err
    )
    assert fil_out.read_bytes() == fil_exp.read_bytes()


# Epsilon acts with a minimum at or below it, or with '--skip_00'.
@pytest.mark.parametrize(
    "argv",
    (
        ["--dep_min", "0.5", "--eps", "0.5"],
        ["--dep_min", "1", "--eps", "0.5", "--skip_00", "pre_scale"],
        ["--eps", "0.5"],
    ),
)
def test_compute_signal_ratio_stays_silent_where_eps_acts(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    argv: list[str],
) -> None:
    status = ratio.main(
        [
            "--fil_A",
            FIL_A,
            "--fil_B",
            FIL_B,
            "--fil_out",
            str(tmp_path / "out.bedGraph"),
            *argv,
        ],
    )

    assert status == 0
    assert "has no effect" not in capsys.readouterr().err
