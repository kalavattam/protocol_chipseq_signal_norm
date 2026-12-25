#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_bdg.py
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


import io
import sys
from collections.abc import Callable
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.utilities.utils_bdg import (
    canon_nonfinite,
    check_grid_bin,
    check_size_bin,
    generate_name_track,
    iter_rows_bdg,
    load_chromosome_sizes,
    sum_counts_bdg,
    try_float,
    validate_bounds_bdg,
    write_bdg,
)
from protocol_chipseq_signal_norm.utilities.utils_check import InputError

ROOT = Path(__file__).resolve().parents[3]
BEDGRAPH_UNIT = ROOT / "tests" / "fixtures" / "bedgraph"


def test_canon_nonfinite_and_try_float() -> None:
    assert canon_nonfinite("+Inf") == "inf"
    assert canon_nonfinite("-INF") == "-inf"
    assert canon_nonfinite("1") is None
    assert try_float("1.5") == 1.5
    assert try_float("bad") is None


def test_iter_rows_bdg_skips_headers_and_reads_nonfinite_as_none() -> None:
    rows = list(
        iter_rows_bdg(
            [
                "track name=x\n",
                "chrI 0 10 1\n",
                "chrI 10 20 NaN\n",
                "chrI 20 30 -inf\n",
            ],
            "a.bedGraph",
        ),
    )

    assert rows == [
        ("chrI", 0, 10, "1", 1.0),
        ("chrI", 10, 20, "NaN", None),
        ("chrI", 20, 30, "-inf", None),
    ]


@pytest.mark.parametrize(
    ("line", "reason"),
    [
        ("chrI 10 20\n", "expected at least 4 fields, found 3"),
        ("chrI a 20 2\n", "start 'a' and end '20' must be integers"),
        ("chrI 10 10 2\n", "end 10 is not after start 10"),
        ("chrI 20 10 2\n", "end 10 is not after start 20"),
        ("chrI 10 20 abc\n", "value 'abc' is not a number"),
    ],
)
def test_iter_rows_bdg_refuses_a_malformed_line(
    line: str,
    reason: str,
) -> None:
    rows = iter_rows_bdg(
        ["track name=x\n", "chrI 0 10 1\n", line],
        "a.bedGraph",
    )

    with pytest.raises(InputError) as caught:
        list(rows)

    assert str(caught.value) == (
        f"Malformed bedGraph line 3 in 'a.bedGraph': {reason}."
    )


def test_sum_counts_bdg_names_the_file_of_a_malformed_line() -> None:
    path = BEDGRAPH_UNIT / "bdg" / "three_fields.bedGraph"

    with pytest.raises(InputError) as caught:
        sum_counts_bdg(str(path))

    assert str(caught.value) == (
        f"Malformed bedGraph line 2 in '{path}': expected at least 4 fields, "
        "found 3."
    )


def test_check_size_bin_rejects_mismatched_bins() -> None:
    file_a = BEDGRAPH_UNIT / "bdg" / "bin_10.bedGraph"
    file_b = BEDGRAPH_UNIT / "bdg" / "bin_20.bedGraph"

    with pytest.raises(InputError, match="Mismatched bin sizes"):
        check_size_bin(str(file_a), str(file_b))


def test_write_bdg_sorts_and_formats_values(tmp_path: Path) -> None:
    out = tmp_path / "signal.bedGraph"

    write_bdg({("chrII", 0): 1.234, ("chrI", 10): -0.0}, str(out), 10, 2)

    assert out.read_text(encoding="utf-8") == (
        "chrI\t10\t20\t0\nchrII\t0\t10\t1.2\n"
    )


def test_write_bdg_clamps_final_bin_to_chromosome_size(tmp_path: Path) -> None:
    out = tmp_path / "signal.bedGraph"

    write_bdg(
        {("chrI", 70): 1.0},
        str(out),
        10,
        2,
        chrom_sizes={"chrI": 75},
    )

    assert out.read_text(encoding="utf-8") == "chrI\t70\t75\t1\n"


def test_load_chromosome_sizes_parses_tsv_and_rejects_duplicates() -> None:
    sizes = BEDGRAPH_UNIT / "bdg" / "sizes_mixed_delimiters.tsv"

    assert load_chromosome_sizes(str(sizes)) == {"chrI": 80, "chrII": 120}

    sizes = BEDGRAPH_UNIT / "bdg" / "sizes_duplicate.tsv"

    with pytest.raises(InputError, match="Duplicate chromosome"):
        load_chromosome_sizes(str(sizes))


def test_validate_bounds_bdg_rejects_out_of_bounds_rows() -> None:
    bdg = BEDGRAPH_UNIT / "bdg" / "out_of_bounds.bedGraph"

    with pytest.raises(InputError, match="extends beyond"):
        validate_bounds_bdg(str(bdg), {"chrI": 80})


def test_check_grid_bin_rejects_late_end_mismatch() -> None:
    file_a = BEDGRAPH_UNIT / "bdg" / "grid_A.bedGraph"
    file_b = BEDGRAPH_UNIT / "bdg" / "grid_late_mismatch_B.bedGraph"

    with pytest.raises(InputError, match="Mismatched bedGraph grids"):
        check_grid_bin(str(file_a), str(file_b))


def test_generate_name_track_preserves_gzip_suffix() -> None:
    assert generate_name_track("signal.bedGraph.gz") == (
        "signal.track.bedGraph.gz"
    )


def test_sum_counts_bdg_expands_run_lengths_over_bins() -> None:
    """
    An interval spanning 'k' bins contributes 'k' times its value, not once.
    """

    path = BEDGRAPH_UNIT / "bdg" / "runs.bedGraph"

    # One bin at 2, then three bins at 3, on a grid the track itself implies.
    result = sum_counts_bdg(str(path))

    assert result.siz_bin == 10
    assert result.total == 2.0 + 3.0 * 3


def test_sum_counts_bdg_counts_a_partial_terminal_bin_as_one_bin() -> None:
    """
    A partial bin still holds a real count, so it rounds up rather than down.
    """

    path = BEDGRAPH_UNIT / "bdg" / "partial_terminal_bin.bedGraph"

    result = sum_counts_bdg(str(path), 10)

    # Scoring the 4 bp remainder as 0.4 of a bin would give 3.0 instead.
    assert result.total == 1.0 + 5.0


def test_sum_counts_bdg_infers_the_bin_width_from_the_track() -> None:
    path = BEDGRAPH_UNIT / "bdg" / "bin_50.bedGraph"

    inferred = sum_counts_bdg(str(path))
    supplied = sum_counts_bdg(str(path), 50)

    assert inferred.siz_bin == 50
    assert inferred.total == supplied.total


def test_sum_counts_bdg_rejects_a_width_the_track_contradicts() -> None:
    """
    A wrong width silently rescales every derived pseudocount, so refuse it.
    """

    path = BEDGRAPH_UNIT / "bdg" / "bin_10_two_rows.bedGraph"

    with pytest.raises(InputError, match="imply a bin width of 10"):
        sum_counts_bdg(str(path), 20)


def test_sum_counts_bdg_rejects_a_nonpositive_width() -> None:
    path = BEDGRAPH_UNIT / "bdg" / "one_row.bedGraph"

    with pytest.raises(ValueError, match="a positive integer") as caught:
        sum_counts_bdg(str(path), 0)

    assert not isinstance(caught.value, InputError)


def test_sum_counts_bdg_rejects_a_track_with_no_usable_interval() -> None:
    path = BEDGRAPH_UNIT / "bdg" / "no_interval.bedGraph"

    with pytest.raises(InputError, match="no usable bedGraph interval"):
        sum_counts_bdg(str(path))


def test_sum_counts_bdg_rounds_up_once_per_chromosome() -> None:
    """
    Only a chromosome's final interval can be partial, so only it rounds up.
    """

    path = BEDGRAPH_UNIT / "bdg" / "two_chromosomes.bedGraph"

    result = sum_counts_bdg(str(path), 10)

    # Two full bins and two rounded-up partials, one partial per chromosome.
    assert result.total == 4.0


def test_sum_counts_bdg_rejects_a_noninteger_width() -> None:
    """
    A float width corrupts the floor and remainder arithmetic downstream.
    """

    path = BEDGRAPH_UNIT / "bdg" / "one_row.bedGraph"

    with pytest.raises(ValueError, match="a positive integer") as caught:
        sum_counts_bdg(str(path), 2.5)

    assert not isinstance(caught.value, InputError)


def test_sum_counts_bdg_survives_a_clamped_terminal_bin() -> None:
    """
    Track ends are clamped to chromosome size, so terminal runs are short.

    A 75 bp chromosome on a 10 bp grid ends in a 5 bp interval. Folding that
    width into the divisor would infer a 5 bp grid and inflate the overlap
    count, so terminal widths stay out of it.
    """

    path = BEDGRAPH_UNIT / "bdg" / "clamped_terminal_bin.bedGraph"

    result = sum_counts_bdg(str(path))

    assert result.siz_bin == 10
    assert result.total == 2.0 + 3.0 * 6 + 4.0


def test_sum_counts_bdg_infers_a_multiple_when_runs_share_a_factor() -> None:
    """
    Pin the documented limit of inference so it is not mistaken for exact.

    Every run here spans an even number of 10 bp bins, so the divisor lands on
    20 and the overlap count halves. Real tracks carry runs of differing
    lengths and do not do this; supplying 'siz_bin' is the stated remedy.
    """

    path = BEDGRAPH_UNIT / "bdg" / "shared_factor.bedGraph"

    inferred = sum_counts_bdg(str(path))
    supplied = sum_counts_bdg(str(path), 10)

    assert inferred.siz_bin == 20
    assert inferred.total == 6.0
    assert supplied.total == 12.0


def test_iter_rows_bdg_chains_the_error_that_int_raised() -> None:
    with pytest.raises(InputError) as caught:
        list(iter_rows_bdg(["chrI a 20 2\n"], "a.bedGraph"))

    assert type(caught.value.__cause__) is ValueError


# Each row is a reader's call on '-', its standard input, and the refusal.
BIN_10 = str(BEDGRAPH_UNIT / "bdg" / "bin_10.bedGraph")
BAD_STDIN = (
    pytest.param(
        lambda: sum_counts_bdg("-"),
        "chrI 0 10 1\n",
        "cannot infer a bin width",
        id="sum_counts_bdg",
    ),
    pytest.param(
        lambda: check_size_bin("-", BIN_10),
        "chrI 0\n",
        "line in first file",
        id="check_size_bin first",
    ),
    pytest.param(
        lambda: check_size_bin(BIN_10, "-"),
        "chrI 0\n",
        "line in second file",
        id="check_size_bin second",
    ),
    pytest.param(
        lambda: check_size_bin("-", BIN_10),
        "chrI 0 x 1\n",
        "Non-integer start/end",
        id="check_size_bin integer",
    ),
    pytest.param(
        lambda: check_grid_bin("-", BIN_10),
        "",
        "one file has additional data rows",
        id="check_grid_bin",
    ),
    *(
        pytest.param(
            lambda: validate_bounds_bdg("-", {"chrI": 80}),
            text,
            message,
            id=f"validate_bounds_bdg {message}",
        )
        for text, message in (
            ("chrI 0\n", "Malformed BED or bedGraph line"),
            ("chrI 0 x 1\n", "Non-integer start/end"),
            ("chrI -5 10 1\n", "Negative start"),
            ("chrI 10 10 1\n", "Non-positive interval width"),
            ("chrII 0 10 1\n", "absent from the chr.sizes file"),
            ("chrI 80 90 1\n", "is outside chromosome"),
        )
    ),
    *(
        pytest.param(
            lambda: load_chromosome_sizes("-"),
            text,
            message,
            id=f"load_chromosome_sizes {message}",
        )
        for text, message in (
            ("chrI\n", "expected at least two columns"),
            ("chrI long\n", "Non-integer chromosome size"),
            ("chrI 0\n", "Chromosome size must be > 0"),
            ("", "No chromosome sizes found"),
        )
    ),
)


@pytest.mark.parametrize(("call", "text", "message"), BAD_STDIN)
def test_readers_refuse_a_bad_file_with_an_input_error(
    monkeypatch: pytest.MonkeyPatch,
    call: Callable[[], object],
    text: str,
    message: str,
) -> None:
    monkeypatch.setattr(sys, "stdin", io.StringIO(text))

    with pytest.raises(InputError, match=message) as caught:
        call()

    # A refusal of text that 'int' cannot read keeps the error 'int' raised.
    is_chained = message.startswith("Non-integer")

    assert (type(caught.value.__cause__) is ValueError) is is_chained


def test_check_size_bin_treats_a_negative_record_limit_as_a_bug() -> None:
    with pytest.raises(ValueError, match="'max_records'") as caught:
        check_size_bin(BIN_10, BIN_10, max_records=-1)

    assert not isinstance(caught.value, InputError)


@pytest.mark.parametrize(
    ("siz_bin", "chrom_sizes", "message"),
    [
        (0, None, "'siz_bin' must be > 0"),
        (10, {"chrII": 40}, "Missing chromosome size"),
        (10, {"chrI": 10}, "outside chromosome bounds"),
    ],
    ids=["siz_bin", "missing", "outside"],
)
def test_write_bdg_treats_bad_computed_bins_as_a_bug(
    tmp_path: Path,
    siz_bin: int,
    chrom_sizes: dict[str, int] | None,
    message: str,
) -> None:
    fil_out = str(tmp_path / "out.bedGraph")

    with pytest.raises(ValueError, match=message) as caught:
        write_bdg({("chrI", 10): 1.0}, fil_out, siz_bin, None, chrom_sizes)

    assert not isinstance(caught.value, InputError)
