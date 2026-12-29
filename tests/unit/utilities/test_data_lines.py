#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_data_lines.py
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
Test the 'INPUT.LINES' line check and the readers that go through it.

Every Python reader of line-oriented text data is driven with a blank line, a
whitespace-only line, and an indented header from the fixture recipes.
"""

import io
from collections.abc import Callable
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.cli import (
    add_coeffs_namespaced,
    compute_input_floor,
)
from protocol_chipseq_signal_norm.cli.compute_signal_ratio import comp_sig_rat
from protocol_chipseq_signal_norm.cli.merge_bins_bdg import merge_bins
from protocol_chipseq_signal_norm.cli.parse_metadata_siqchip import load_table
from protocol_chipseq_signal_norm.cli.sum_bdg import sum_bdg
from protocol_chipseq_signal_norm.utilities.utils_bdg import (
    check_grid_bin,
    check_size_bin,
    load_chromosome_sizes,
    sum_counts_bdg,
    validate_bounds_bdg,
)
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_io import (
    DEF_SKP_PFX,
    check_data_line,
    iter_data_lines,
    load_tsv,
)
from protocol_chipseq_signal_norm.utilities.utils_mask import read_mask
from protocol_chipseq_signal_norm.utilities.utils_stabilizer import (
    iter_vals_bdg,
)

ROOT = Path(__file__).resolve().parents[3]
DATA_BDG = ROOT / "tests" / "fixtures" / "bedgraph" / "data_lines"
DATA_MSK = ROOT / "tests" / "fixtures" / "compute_signal" / "mask"
DATA_TSV = ROOT / "tests" / "fixtures" / "utilities" / "data_lines"
CASES = ("blank", "whitespace", "indented_header")
SIZES = {"chrI": 30, "chrII": 40}


def build_message(path: str, case: str, prefix: str, number: int = 3) -> str:
    """
    Return the approved refusal for a bad line.

    Parameters
    ----------
    path : str
        Path the reader names in its message.
    case : str
        One of 'CASES'.
    prefix : str
        Header prefix an indented header starts with after its whitespace.
    number : int, default=3
        One-based number of the bad line.

    Returns
    -------
    message : str
        The 'INPUT.LINES' message for 'case'.
    """

    if case == "indented_header":
        return (
            f"line {number} in '{path}' starts with whitespace before "
            f"'{prefix}'; header lines must start at column 1."
        )

    return f"line {number} in '{path}' is blank; blank lines are not allowed."


def read_ratio(fil_a: str, fil_b: str, tmp_path: Path) -> None:
    """
    Run 'comp_sig_rat' on two bedGraph files with plain settings.

    Parameters
    ----------
    fil_a, fil_b : str
        Numerator and denominator bedGraph paths.
    tmp_path : Path
        Folder for the output file.
    """

    comp_sig_rat(
        fil_a,
        fil_b,
        str(tmp_path / "ratio.bedGraph"),
        scl_a=1.0,
        scl_b=1.0,
        psc_a=0.0,
        psc_b=0.0,
        dep_min=None,
        dp=None,
        log2=False,
        recip=False,
        skip_00=None,
        eps=0.0,
        track=False,
        drp_nan=False,
    )


# Each reader takes the path of a bad or clean file and a scratch folder for
# any output. A pair reader reads the bad file on the named side, opposite
# 'clean.bedGraph'.
CLEAN_BDG = str(DATA_BDG / "clean.bedGraph")
READERS_BDG: dict[str, Callable[[str, Path], object]] = {
    "sum_counts_bdg": lambda path, _tmp: sum_counts_bdg(path),
    "sum_bdg": lambda path, _tmp: sum_bdg(
        path,
        weight=False,
        skp_pfx=DEF_SKP_PFX,
    ),
    "iter_vals_bdg": lambda path, _tmp: list(iter_vals_bdg(path)),
    "check_size_bin_a": lambda path, _tmp: check_size_bin(path, CLEAN_BDG),
    "check_size_bin_b": lambda path, _tmp: check_size_bin(CLEAN_BDG, path),
    "check_grid_bin_a": lambda path, _tmp: check_grid_bin(path, CLEAN_BDG),
    "check_grid_bin_b": lambda path, _tmp: check_grid_bin(CLEAN_BDG, path),
    "validate_bounds_bdg": lambda path, _tmp: validate_bounds_bdg(path, SIZES),
    "comp_sig_rat_a": lambda path, tmp: read_ratio(path, CLEAN_BDG, tmp),
    "comp_sig_rat_b": lambda path, tmp: read_ratio(CLEAN_BDG, path, tmp),
    "merge_bins": lambda path, tmp: merge_bins(
        fil_in=path,
        fil_out=str(tmp / "merged.bedGraph"),
        skp_pfx=DEF_SKP_PFX,
    ),
}
READERS_TSV: dict[str, Callable[[str], object]] = {
    "load_tsv": load_tsv,
    "load_table": lambda path: load_table(path, DEF_SKP_PFX),
}


@pytest.mark.parametrize(
    ("line", "expected"),
    [
        ("chrI 0 10 1\n", True),
        ("  chrI 0 10 1\n", True),
        ("#note\n", False),
        ("track name=x\n", False),
        ("browser position chrI:1-10\n", False),
    ],
)
def test_check_data_line_classifies_data_and_headers(
    line: str,
    expected: bool,
) -> None:
    assert check_data_line(line, 1, "in.bedGraph") is expected


@pytest.mark.parametrize(
    ("line", "message"),
    [
        (
            "\n",
            "line 4 in 'in.bedGraph' is blank; blank lines are not allowed.",
        ),
        ("", "line 4 in 'in.bedGraph' is blank; blank lines are not allowed."),
        (
            " \t\r\n",
            "line 4 in 'in.bedGraph' is blank; blank lines are not allowed.",
        ),
        (
            "  #note\n",
            "line 4 in 'in.bedGraph' starts with whitespace before '#'; header "
            "lines must start at column 1.",
        ),
        (
            "\ttrack name=x\n",
            "line 4 in 'in.bedGraph' starts with whitespace before 'track'; "
            "header lines must start at column 1.",
        ),
        (
            " browser position chrI:1-10\n",
            "line 4 in 'in.bedGraph' starts with whitespace before 'browser'; "
            "header lines must start at column 1.",
        ),
    ],
)
def test_check_data_line_refuses_blank_lines_and_indented_headers(
    line: str,
    message: str,
) -> None:
    with pytest.raises(InputError) as caught:
        check_data_line(line, 4, "in.bedGraph")

    assert str(caught.value) == message


def test_check_data_line_without_prefixes_still_refuses_blank_lines() -> None:
    assert check_data_line("# note\n", 1, "in.tsv", ())
    assert check_data_line("  track name=x\n", 2, "in.tsv", ())

    with pytest.raises(InputError) as caught:
        check_data_line(" \n", 3, "in.tsv", ())

    assert str(caught.value) == (
        "line 3 in 'in.tsv' is blank; blank lines are not allowed."
    )


def test_check_data_line_uses_the_given_prefixes() -> None:
    assert check_data_line("track name=x\n", 1, "in.tsv", ("#",))
    assert not check_data_line("@meta\n", 2, "in.tsv", ("@",))

    with pytest.raises(InputError) as caught:
        check_data_line(" @meta\n", 3, "in.tsv", ("@",))

    assert str(caught.value) == (
        "line 3 in 'in.tsv' starts with whitespace before '@'; header lines "
        "must start at column 1."
    )


def test_iter_data_lines_yields_numbered_data_lines() -> None:
    handle = io.StringIO("# note\ntrack name=x\nchrI 0 10 1\nchrI 10 20 2")

    assert list(iter_data_lines(handle, "in.bedGraph")) == [
        (3, "chrI 0 10 1"),
        (4, "chrI 10 20 2"),
    ]


def test_iter_data_lines_stops_at_a_bad_line() -> None:
    handle = io.StringIO("chrI 0 10 1\n\nchrI 10 20 2\n")
    rows = iter_data_lines(handle, "in.bedGraph")

    assert next(rows) == (1, "chrI 0 10 1")

    with pytest.raises(InputError) as caught:
        next(rows)

    assert str(caught.value) == (
        "line 2 in 'in.bedGraph' is blank; blank lines are not allowed."
    )


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("reader", sorted(READERS_BDG))
def test_bedgraph_readers_refuse_bad_lines(
    reader: str,
    case: str,
    tmp_path: Path,
) -> None:
    path = str(DATA_BDG / f"{case}.bedGraph")

    with pytest.raises(InputError) as caught:
        READERS_BDG[reader](path, tmp_path)

    assert str(caught.value) == build_message(path, case, "track")


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("side", ["a", "b"])
def test_comp_sig_rat_refuses_bad_lines_in_its_own_loop(
    side: str,
    case: str,
    tmp_path: Path,
) -> None:
    path = str(DATA_BDG / f"late_{case}.bedGraph")
    clean = str(DATA_BDG / "late_clean.bedGraph")
    pair = (path, clean) if side == "a" else (clean, path)

    with pytest.raises(InputError) as caught:
        read_ratio(*pair, tmp_path)

    assert str(caught.value) == build_message(path, case, "track", 8)


@pytest.mark.parametrize("reader", sorted(READERS_BDG))
def test_bedgraph_readers_skip_column_1_headers(
    reader: str,
    tmp_path: Path,
) -> None:
    READERS_BDG[reader](CLEAN_BDG, tmp_path)


def test_bedgraph_readers_read_the_clean_rows(tmp_path: Path) -> None:
    out = tmp_path / "merged.bedGraph"

    assert sum_counts_bdg(CLEAN_BDG).total == 6.0
    assert list(iter_vals_bdg(CLEAN_BDG)) == [1.0, 2.0, 3.0]

    merge_bins(fil_in=CLEAN_BDG, fil_out=str(out), skp_pfx=DEF_SKP_PFX)

    assert out.read_text(encoding="utf-8").splitlines()[:3] == [
        "# note",
        "track name=x",
        "browser position chrI:1-30",
    ]


@pytest.mark.parametrize("case", CASES)
def test_load_chromosome_sizes_refuses_bad_lines(case: str) -> None:
    path = str(DATA_BDG / f"sizes_{case}.tsv")

    with pytest.raises(InputError) as caught:
        load_chromosome_sizes(path)

    assert str(caught.value) == build_message(path, case, "track")


def test_load_chromosome_sizes_skips_column_1_headers() -> None:
    path = str(DATA_BDG / "sizes_clean.tsv")

    assert load_chromosome_sizes(path) == SIZES


@pytest.mark.parametrize("case", CASES)
def test_compute_input_floor_refuses_bad_bed_lines(
    case: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    path = str(DATA_BDG / f"{case}.bed")
    argv = ["--mode", "frag", "--fil_in", path, "--siz_bin", "10"]

    message = build_message(path, case, "track")

    assert compute_input_floor.main([*argv, "--siz_gen", "100"]) == 2

    captured = capsys.readouterr()

    assert captured.out == ""
    assert captured.err == f"error(compute_input_floor.py::main): {message}\n"


def test_compute_input_floor_skips_column_1_bed_headers(
    capsys: pytest.CaptureFixture[str],
) -> None:
    path = str(DATA_BDG / "clean.bed")
    argv = ["--mode", "frag", "--fil_in", path, "--siz_bin", "10"]

    assert compute_input_floor.main([*argv, "--siz_gen", "100"]) == 0
    assert capsys.readouterr().out == "0.22222222222222224\n"


@pytest.mark.parametrize("case", CASES)
def test_read_mask_refuses_bad_lines(case: str) -> None:
    path = str(DATA_MSK / "refused" / f"{case}.bed")
    number = 1 if case == "indented_header" else 2

    with pytest.raises(InputError) as caught:
        read_mask(path, {"I": 1005})

    assert str(caught.value) == build_message(path, case, "#", number)


def test_read_mask_skips_column_1_headers() -> None:
    mask = read_mask(
        str(DATA_MSK / "accepted" / "comments.bed"),
        {"I": 1005},
    )

    assert list(mask.iter_intervals()) == [("I", 100, 200)]


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("reader", sorted(READERS_TSV))
def test_table_readers_refuse_bad_lines(reader: str, case: str) -> None:
    path = str(DATA_TSV / f"{case}.tsv")

    with pytest.raises(InputError) as caught:
        READERS_TSV[reader](path)

    assert str(caught.value) == build_message(path, case, "#")


@pytest.mark.parametrize("case", CASES)
def test_add_coeffs_namespaced_refuses_bad_lines(
    case: str,
    run_refused: Callable[..., str],
) -> None:
    path = str(DATA_TSV / f"{case}.tsv")

    assert run_refused(add_coeffs_namespaced.main, [path]) == build_message(
        path,
        case,
        "#",
    )


def test_table_readers_skip_a_column_1_hash_line(
    capsys: pytest.CaptureFixture[str],
) -> None:
    path = str(DATA_TSV / "clean.tsv")
    header, rows = load_tsv(path)

    assert header[0] == "sample"
    assert [row["sample"] for row in rows] == ["A", "B"]
    assert [row["sample"] for row in load_table(path, DEF_SKP_PFX)] == [
        "A",
        "B",
    ]
    assert add_coeffs_namespaced.main([path]) == 0
    assert capsys.readouterr().out.splitlines()[0].startswith("sample\t")
