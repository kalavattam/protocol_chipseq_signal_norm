#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: utils_bdg.py
#
# Copyright 2025-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5-series models; most recent: GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


"""
Utilities for bedGraph parsing, validation, sorting, and output.

Notes
-----
Helpers are importable and do not parse command-line arguments. BED and
bedGraph intervals are treated as 0-based, half-open coordinates.
"""

from __future__ import annotations

import math
import os
import sys
from collections.abc import Iterator
from dataclasses import dataclass
from typing import TextIO

from .utils_check import InputError
from .utils_chrom import sort_chrom
from .utils_format import format_value
from .utils_io import (
    DEF_SKP_PFX,
    iter_data_lines,
    open_in,
    open_out,
)

assert sys.version_info >= (3, 11), "Python >= 3.11 required."


def canon_nonfinite(token: str) -> str | None:
    """
    Return a canonical non-finite token or None.

    Parameters
    ----------
    token : str
        Raw string token.

    Returns
    -------
    token : str | None
        If the token case-insensitively matches any NaN/±inf spelling
        (including '+inf'); otherwise None.
    """

    normalized = token.strip().lower()

    if normalized in ("nan", "inf", "-inf", "+inf"):
        if normalized == "nan":
            return "nan"

        if normalized.startswith("-"):
            return "-inf"

        return "inf"

    return None


def try_float(token: str) -> float | None:
    """
    Parse a float token.

    Parameters
    ----------
    token : str
        Raw string token.

    Returns
    -------
    value : float | None
        On success, the parsed token as a float; on failure, None.

    Notes
    -----
    Non-finite tokens like 'nan'/'inf' are not canonicalized here; combine with
    'canon_nonfinite' to treat them specially.
    """

    try:
        return float(token)
    except ValueError:
        return None


def _build_error_line_bdg(path: str, number: int, reason: str) -> InputError:
    """
    Build the error for one malformed bedGraph data line.

    Parameters
    ----------
    path : str
        Path of the file holding the line.
    number : int
        One-based line number.
    reason : str
        What is wrong with the line.

    Returns
    -------
    error : InputError
        An error naming the path, the line number, and the reason.
    """

    return InputError(
        f"Malformed bedGraph line {number} in '{path}': {reason}.",
    )


def iter_rows_bdg(
    stream: TextIO,
    path: str,
    skp_pfx: tuple[str, ...] = DEF_SKP_PFX,
) -> Iterator[tuple[str, int, int, str, float | None]]:
    """
    Stream bedGraph-like rows, refusing a malformed data line.

    Parameters
    ----------
    stream : TextIO
        Text stream containing bedGraph records.
    path : str
        Path the stream reads, named in an error.
    skp_pfx : tuple[str, ...], default=DEF_SKP_PFX
        Prefixes that mark a header line when it starts at column 1.

    Yields
    ------
    chromosome, start, end, value_text, numeric_value : tuple[
        str, int, int, str, float | None
    ]
        Chromosome, start, end, original value token, and parsed value. The
        parsed value is None for a non-finite token.

    Raises
    ------
    InputError
        As 'check_data_line' does, for a blank line or an indented header, or
        if a data line has fewer than four fields, non-integer coordinates, an
        end at or before its start, or a value token that is not a number. The
        message names 'path' and the line's one-based number.

    Notes
    -----
    - Classifies each line through 'iter_data_lines', which skips a column-1
      header and refuses a blank line or an indented header.
    - Refuses every other malformed line rather than skipping it, so a damaged
      or truncated track fails instead of yielding a smaller sum.
    - Reads a non-finite value token ('nan', 'inf', '-inf') as no value.
    - Coordinates are not clamped; caller may clamp to chrom bounds.
    """

    for number, line in iter_data_lines(stream, path, skp_pfx):
        fields = line.split()

        if len(fields) < 4:
            raise _build_error_line_bdg(
                path,
                number,
                f"expected at least 4 fields, found {len(fields)}",
            )

        chromosome, start_text, end_text, value_text = fields[:4]

        try:
            start = int(start_text)
            end = int(end_text)
        except ValueError as error:
            raise _build_error_line_bdg(
                path,
                number,
                f"start '{start_text}' and end '{end_text}' must be integers",
            ) from error

        if end <= start:
            raise _build_error_line_bdg(
                path,
                number,
                f"end {end} is not after start {start}",
            )

        nonfinite_name = canon_nonfinite(value_text)
        numeric_value = (
            None if nonfinite_name is not None else try_float(value_text)
        )

        if nonfinite_name is None and numeric_value is None:
            raise _build_error_line_bdg(
                path,
                number,
                f"value '{value_text}' is not a number",
            )

        yield chromosome, start, end, value_text, numeric_value


@dataclass(frozen=True)
class OverlapCountBdg:
    """
    Represent a bedGraph overlap count and the bin width it rests on.

    The total is the column sum over fixed-width bins, which is edgeR's
    'lib.size' for the matrix the track represents. The bin width is carried
    alongside it because a caller that omitted the width still needs the one
    the track implied, and because the total means nothing without it.
    """

    total: float
    siz_bin: int


def sum_counts_bdg(
    path: str,
    siz_bin: int | None = None,
    skp_pfx: tuple[str, ...] | None = None,
) -> OverlapCountBdg:
    """
    Sum a bedGraph over fixed-width bins to recover an overlap count.

    Parameters
    ----------
    path : str
        BedGraph-like path, or '-' for standard input.
    siz_bin : int | None
        Bin width in base pairs used to write the track. When None, infer it
        from the track. When supplied, cross-check it against the track and
        reject a value the track contradicts.
    skp_pfx : tuple[str, ...] | None
        Header prefixes to skip. The default is 'DEF_SKP_PFX'.

    Returns
    -------
    result : OverlapCountBdg
        The overlap count and the bin width it was computed on.

    Raises
    ------
    InputError
        If a data line is malformed (see 'iter_rows_bdg'), if the track holds
        no usable interval or implies no bin width, or if a supplied 'siz_bin'
        disagrees with the width the track implies.
    ValueError
        If 'siz_bin' is supplied and is not a positive integer.

    Notes
    -----
    A bedGraph run-length encodes equal neighbors, so an interval spanning 'k'
    bins contributes 'k' times its value rather than once. Summing rows
    directly understates the overlap count by exactly the compression factor.

    Terminal intervals round up: a chromosome whose length is not a multiple of
    the bin width ends in a partial bin that still holds a real count. Only a
    chromosome's final interval can be partial, so the total folds in every
    earlier one and defers the terminal ones.

    The bin width is the greatest common divisor of the interval starts and of
    the non-terminal widths, both multiples of it. That divisor is always a
    multiple of the true width, and equals it unless every run shares a factor:
    a 10 bp track whose runs all span an even number of bins infers 20 and
    halves the overlap count, silently. Pass 'siz_bin' where the track cannot
    be trusted to resolve it.

    This is the column sum of the bin matrix, not the alignment count. Under
    the overlap counting in 'countReadsPerBin.py:705' one fragment increments
    every bin it touches, so the two differ by roughly '(F / siz_bin) + 1'.
    Passing the alignment count where this value is expected rescales every
    pseudocount by that factor.
    """

    if siz_bin is not None and (not isinstance(siz_bin, int) or siz_bin <= 0):
        raise ValueError("'siz_bin' must be a positive integer.")

    if skp_pfx is None:
        skp_pfx = DEF_SKP_PFX

    grain = 0
    total = 0.0
    order: list[str] = []
    final: dict[str, tuple[float, int]] = {}

    with open_in(path) as stream:
        for chrom, start, end, _text, value in iter_rows_bdg(
            stream,
            path,
            skp_pfx,
        ):
            if value is None or not math.isfinite(value):
                continue

            width = end - start

            if width <= 0:
                continue

            grain = math.gcd(grain, start)

            # Fold in the previous interval for this chromosome now that a
            # later one proves it was not terminal, so only genuinely final
            # intervals stay behind for the rounding-up step below.
            if chrom in final:
                value_prior, width_prior = final[chrom]
                total += value_prior * width_prior
                grain = math.gcd(grain, width_prior)
            else:
                order.append(chrom)

            final[chrom] = (value, width)

    if not order:
        raise InputError(f"no usable bedGraph interval in '{path}'.")

    if grain <= 0:
        # A single-interval track starting at zero resolves nothing.
        grain = 0 if siz_bin is None else siz_bin

    if siz_bin is None:
        if grain <= 0:
            raise InputError(
                f"cannot infer a bin width from '{path}'; pass '--siz_bin'.",
            )

        siz_bin = grain
    elif grain > 0 and grain % siz_bin:
        raise InputError(
            f"'siz_bin' {siz_bin} disagrees with '{path}', whose intervals "
            f"imply a bin width of {grain}.",
        )

    total /= siz_bin

    for chrom in order:
        value, width = final[chrom]
        bin_span = width // siz_bin

        if width % siz_bin:
            bin_span += 1

        total += value * bin_span

    return OverlapCountBdg(total=total, siz_bin=siz_bin)


def check_size_bin(
    fil_a: str,
    fil_b: str,
    skp_pfx: tuple[str, ...] = DEF_SKP_PFX,
    max_records: int | None = 5,
) -> None:
    """
    Verify that the bin sizes in two BED or bedGraph files are identical.

    Parameters
    ----------
    fil_a : str
        Path to first BED or bedGraph input file (file A; e.g., IP).
    fil_b : str
        Path to second BED or bedGraph input file (file B; e.g., input).
    skp_pfx : tuple[str, ...]
        Prefixes to skip as BED or bedGraph header/meta lines.
    max_records : int | None
        Maximum number of paired rows to compare. If None, compare until either
        file reaches EOF.

    Raises
    ------
    InputError
        If the bin sizes differ, if lines are malformed, or if positions are
        not parseable as integers, or as 'check_data_line' does, for a blank
        line or an indented header.
    ValueError
        If 'max_records' is negative.

    Notes
    -----
    Refactored out of 'compute_signal_ratio.py' for modularization.
    """

    if max_records is not None and max_records < 0:
        raise ValueError("'max_records' must be >= 0 or None.")

    with open_in(fil_a) as opn_a, open_in(fil_b) as opn_b:
        rows_a = iter_data_lines(opn_a, fil_a, skp_pfx)
        rows_b = iter_data_lines(opn_b, fil_b, skp_pfx)
        seen = 0

        while max_records is None or seen < max_records:
            item_a = next(rows_a, None)
            item_b = next(rows_b, None)
            if item_a is None or item_b is None:
                break

            lin_a = item_a[1].strip()
            lin_b = item_b[1].strip()

            fields_a = lin_a.split()
            fields_b = lin_b.split()

            if len(fields_a) < 3:
                raise InputError(
                    "Malformed BED or bedGraph line in first file (file A; "
                    f"e.g., IP) during bin-size check: {lin_a!r}",
                )

            if len(fields_b) < 3:
                raise InputError(
                    "Malformed BED or bedGraph line in second file (file B; "
                    f"e.g., input) during bin-size check: {lin_b!r}",
                )

            try:
                bin_a = int(fields_a[2]) - int(fields_a[1])
                bin_b = int(fields_b[2]) - int(fields_b[1])
            except ValueError as error:
                raise InputError(
                    "Non-integer start/end encountered during bin-size "
                    "check:\n"
                    f"  First file (file A; e.g., IP):     {lin_a!r}\n"
                    f"  Second file (file B; e.g., input): {lin_b!r}",
                ) from error

            if bin_a != bin_b:
                raise InputError(
                    f"Error: Mismatched bin sizes detected.\n"
                    f"  - {fil_a}: {bin_a}-bp bins\n"
                    f"  - {fil_b}: {bin_b}-bp bins\n\n"
                    f"Ensure both files are binned identically.",
                )

            seen += 1


def _parse_coords_bdg(line: str, label: str) -> tuple[str, int, int]:
    """
    Parse chromosome, start, and end from one BED or bedGraph data row.

    Parameters
    ----------
    line : str
        Complete nonempty BED or bedGraph data row.
    label : str
        Input identity used in validation diagnostics.

    Returns
    -------
    chrom, start, end : tuple[str, int, int]
        Chromosome, nonnegative start, and strictly greater end coordinate.

    Raises
    ------
    InputError
        If fields are missing, nonnumeric, negative, or non-increasing.
    """

    fields = line.split()
    if len(fields) < 3:
        raise InputError(
            f"Malformed BED or bedGraph line in {label}: {line!r}",
        )

    try:
        chrom = fields[0]
        start = int(fields[1])
        end = int(fields[2])
    except ValueError as e:
        raise InputError(
            f"Non-integer start/end encountered in {label}: {line!r}",
        ) from e

    if start < 0:
        raise InputError(f"Negative start coordinate in {label}: {line!r}")

    if end <= start:
        raise InputError(f"Non-positive interval width in {label}: {line!r}")

    return chrom, start, end


def check_grid_bin(
    fil_a: str,
    fil_b: str,
    skp_pfx: tuple[str, ...] = DEF_SKP_PFX,
) -> None:
    """
    Verify that two BED or bedGraph files have the same ordered bin grid.

    Parameters
    ----------
    fil_a : str
        Path to first BED or bedGraph input file.
    fil_b : str
        Path to second BED or bedGraph input file.
    skp_pfx : tuple[str, ...]
        Prefixes to skip as BED or bedGraph header/meta lines.

    Raises
    ------
    InputError
        If either file has malformed coordinate rows, the ordered
        '(chrom, start, end)' grids differ, or one file has extra rows, or as
        'check_data_line' does, for a blank line or an indented header.
    """

    with open_in(fil_a) as opn_a, open_in(fil_b) as opn_b:
        rows_a = iter_data_lines(opn_a, fil_a, skp_pfx)
        rows_b = iter_data_lines(opn_b, fil_b, skp_pfx)
        idx = 0

        while True:
            item_a = next(rows_a, None)
            item_b = next(rows_b, None)
            lin_a = "" if item_a is None else item_a[1].strip()
            lin_b = "" if item_b is None else item_b[1].strip()

            if not lin_a and not lin_b:
                return

            if not lin_a or not lin_b:
                raise InputError(
                    "Mismatched bedGraph grids: one file has additional data "
                    f"rows after row {idx}.",
                )

            row_a = _parse_coords_bdg(lin_a, "first file (file A)")
            row_b = _parse_coords_bdg(lin_b, "second file (file B)")

            if row_a != row_b:
                raise InputError(
                    "Mismatched bedGraph grids at paired data row "
                    f"{idx + 1}:\n"
                    f"  First file (file A):  {row_a}\n"
                    f"  Second file (file B): {row_b}",
                )

            idx += 1


def load_chromosome_sizes(path: str) -> dict[str, int]:
    """
    Parse a UCSC-style chromosome-size TSV.

    Parameters
    ----------
    path : str
        Path to a chromosome-size file with at least two whitespace-separated
        columns: chromosome name and positive integer size. Lines go through
        'iter_data_lines', which skips a column-1 header ('DEF_SKP_PFX').

    Returns
    -------
    chromosome_sizes : dict[str, int]
        Mapping from chromosome name to size in base pairs.

    Raises
    ------
    InputError
        If the file is empty, malformed, contains duplicate chromosome names,
        or contains non-positive sizes, or as 'check_data_line' does, for a
        blank line or an indented header.
    OSError
        If the file cannot be read.
    """

    chromosome_sizes: dict[str, int] = {}

    with open_in(path) as handle:
        for row_number, raw_line in iter_data_lines(handle, path):
            fields = raw_line.split()

            if len(fields) < 2:
                raise InputError(
                    f"Malformed chr.sizes line {row_number}: expected at "
                    f"least two columns, got {raw_line.rstrip()!r}.",
                )

            chrom, size_raw = fields[:2]

            if chrom in chromosome_sizes:
                raise InputError(
                    f"Duplicate chromosome in chr.sizes line {row_number}: "
                    f"{chrom!r}.",
                )

            try:
                size = int(size_raw)
            except ValueError as error:
                raise InputError(
                    f"Non-integer chromosome size in chr.sizes line "
                    f"{row_number}: {raw_line.rstrip()!r}.",
                ) from error

            if size <= 0:
                raise InputError(
                    f"Chromosome size must be > 0 in chr.sizes line "
                    f"{row_number}: {raw_line.rstrip()!r}.",
                )

            chromosome_sizes[chrom] = size

    if not chromosome_sizes:
        raise InputError(f"No chromosome sizes found in {path!r}.")

    return chromosome_sizes


def validate_bounds_bdg(
    path: str,
    chrom_sizes: dict[str, int],
    skp_pfx: tuple[str, ...] = DEF_SKP_PFX,
    label: str = "bedGraph",
) -> None:
    """
    Validate bedGraph coordinates against chromosome sizes.

    Parameters
    ----------
    path : str
        Path to a bedGraph file.
    chrom_sizes : dict[str, int]
        Chromosome-size mapping.
    skp_pfx : tuple[str, ...]
        Prefixes to skip as BED or bedGraph header/meta lines.
    label : str
        Human-readable file label used in error messages.

    Raises
    ------
    InputError
        If a data row is malformed, uses an unknown chromosome, has invalid
        coordinates, or extends beyond the declared chromosome size, or as
        'check_data_line' does, for a blank line or an indented header.
    """

    with open_in(path) as handle:
        for idx, raw in iter_data_lines(handle, path, skp_pfx):
            chrom, start, end = _parse_coords_bdg(
                raw,
                f"{label} line {idx}",
            )

            chrom_size = chrom_sizes.get(chrom)
            if chrom_size is None:
                raise InputError(
                    f"Chromosome {chrom!r} in {label} line {idx} is absent "
                    "from the chr.sizes file.",
                )

            if start >= chrom_size:
                raise InputError(
                    f"Start coordinate in {label} line {idx} is outside "
                    f"chromosome {chrom!r} (size {chrom_size}): "
                    f"{raw.rstrip()!r}",
                )

            if end > chrom_size:
                raise InputError(
                    f"End coordinate in {label} line {idx} extends beyond "
                    f"chromosome {chrom!r} (size {chrom_size}): "
                    f"{raw.rstrip()!r}",
                )


def key_bin(chrom: str, start: int) -> tuple[tuple[int, int, str], int]:
    """
    Return the sortable chromosome/start key for a bedGraph bin.

    Parameters
    ----------
    chrom : str
        Chromosome identifier for the selected signal calculation.
    start : int
        Zero-based start coordinate for the selected bin.

    Returns
    -------
    key : tuple[tuple[int, int, str], int]
        The chromosome, start, and end key for one bedGraph row.
    """

    return (sort_chrom(chrom), start)


def write_bdg(
    coverage: dict[tuple[str, int], float],
    fil_out: str,
    siz_bin: int,
    dp: int | None,
    chrom_sizes: dict[str, int] | None = None,
) -> None:
    """
    Write binned signal data to a bedGraph file.

    Parameters
    ----------
    coverage : dict[tuple[str, int], float]
        Binned signal data, where keys are (chrom, bin_start) and float values.
    fil_out : str
        Path to the output file ending in '.bedGraph', optionally with '.gz'.
    siz_bin : int
        Bin size in base pairs.
    dp : int | None
        Significant digits kept in each signal value; 'None' writes each value
        in full.
    chrom_sizes : dict[str, int] | None
        Optional chromosome sizes. If provided, output interval ends are
        clamped to chromosome ends and bins outside declared chromosome bounds
        are rejected.

    Raises
    ------
    ValueError
        If 'siz_bin' <= 0 or 'dp' < 1.
    OSError
        On filesystem/permission issues while writing.

    Notes
    -----
    The function writes interval records to 'fil_out'.

    - Signal values are written through 'format_value': in full, or to 'dp'
      significant digits, spelled out without an exponent and stripped of
      trailing zeros.
    - Zero and negative zero are emitted as '0'.
    - Output is automatically gzip-compressed if 'fil_out' ends with '.gz'.
    - bedGraph format: 'chrom<tab>start<tab>end<tab>signal<newline>'.
    - Refactored out of 'compute_signal.py' for modularization.
    """

    if siz_bin <= 0:
        raise ValueError("'siz_bin' must be > 0.")

    if dp is not None and dp < 1:
        raise ValueError("'dp' must be >= 1.")

    with open_out(fil_out) as handle:
        for (chrom, bin_start), value in sorted(
            coverage.items(),
            key=lambda kv: key_bin(kv[0][0], kv[0][1]),
        ):
            value_text = format_value(value, dp)

            bin_end = bin_start + siz_bin

            if chrom_sizes is not None:
                chrom_size = chrom_sizes.get(chrom)
                if chrom_size is None:
                    raise ValueError(
                        "Missing chromosome size for bedGraph row: "
                        f"{chrom!r}.",
                    )

                if bin_start < 0 or bin_start >= chrom_size:
                    raise ValueError(
                        "bedGraph bin start is outside chromosome bounds: "
                        f"{chrom}:{bin_start} (chromosome size {chrom_size}).",
                    )

                bin_end = min(bin_end, chrom_size)

            handle.write(
                f"{chrom}\t{bin_start}\t{bin_end}\t{value_text}\n",
            )


def generate_name_track(fil_out: str) -> str:
    """
    Generate a track file name by inserting '.track' before the main extension.

    Parameters
    ----------
    fil_out : str
        Original output filename.

    Returns
    -------
    track_path : str
        Track filename with '.track' inserted before the main extension.

    Notes
    -----
    - Preserves the original main extension spelling (for example, '.bedGraph'
      remains '.track.bedGraph').
    - Preserves any trailing '.gz'.
    - Refactored out of 'compute_signal_ratio.py' for modularization.
    """

    is_gzip = fil_out.endswith(".gz")
    base_path = fil_out[:-3] if is_gzip else fil_out
    base_name, extension = os.path.splitext(base_path)
    track_path = f"{base_name}.track{extension}"

    if is_gzip:
        track_path += ".gz"

    return track_path
