#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: add_coeffs_namespaced.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.4, GPT-5.5, GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


"""
Augment coefficient tables with namespaced raw and normalized columns.

The CLI accepts input and output paths, in-place mode, and significant digits.
It writes a headered TSV or TSV.GZ containing original coefficient values and
values divided by reference statistics.

Notes
-----
The script loads the coefficient table into memory and computes reference
statistics across samples.

Examples
--------
python add_coeffs_namespaced.py <file> [--in_place | --fil_out <file>]
"""

from __future__ import annotations

import argparse
import gzip
import math
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from typing import TextIO

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_cli import (
    CapArgumentParser,
    add_help_cap,
    run_cli,
)
from protocol_chipseq_signal_norm.utilities.utils_format import format_value
from protocol_chipseq_signal_norm.utilities.utils_io import (
    iter_data_lines,
    write_tsv,
)
from protocol_chipseq_signal_norm.utilities.utils_mask import (
    COLUMNS_STATUS,
    check_mask_columns,
)

REFERENCE_KEYS = ("min", "median", "mean", "gmean", "hmean", "max")
COEFFICIENT_NAMES = (
    "pair_s",
    "pair_alpha_rxinput",
    "ip_alpha_ip",
    "in_alpha_in",
)


# TODO: Integrate this script with the shared table/formatting modules where
# possible, then delete or move duplicated helper functions below.
@contextmanager
def open_maybe_gzip_input(path: str) -> Iterator[TextIO]:
    """
    Open a text input file, transparently handling .gz paths.

    Text that is not UTF-8 is refused with an 'InputError'.
    """

    opener = gzip.open if path.endswith(".gz") else open

    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        try:
            yield handle
        except UnicodeDecodeError as error:
            raise InputError(str(error)) from error


def median(values: list[float]) -> float:
    """
    Return the median of a non-empty list of floats.
    """

    ordered_values = sorted(values)
    count = len(ordered_values)
    if count == 0:
        raise ValueError("median(): empty list")

    midpoint = count // 2
    if count % 2 == 1:
        return ordered_values[midpoint]

    return 0.5 * (ordered_values[midpoint - 1] + ordered_values[midpoint])


def gmean(values: list[float]) -> float:
    """
    Return the geometric mean of positive floats.
    """

    if any(value <= 0 for value in values):
        raise InputError("gmean() requires all values > 0")

    return math.exp(
        sum(math.log(value) for value in values) / len(values),
    )


def hmean(values: list[float]) -> float:
    """
    Return the harmonic mean of positive floats.
    """

    if any(value <= 0 for value in values):
        raise InputError("hmean() requires all values > 0")

    return len(values) / sum(1.0 / value for value in values)


def safe_refs(values: list[float], label: str) -> dict[str, float]:
    """
    Return conventional reference statistics for one float series.
    """

    refs: dict[str, float] = {}
    refs["min"] = min(values)
    refs["median"] = median(values)
    refs["mean"] = sum(values) / len(values)
    refs["max"] = max(values)

    try:
        refs["gmean"] = gmean(values)
    except InputError as e:
        print(f"warning: {label}: gmean unavailable: {e}", file=sys.stderr)

    try:
        refs["hmean"] = hmean(values)
    except InputError as e:
        print(f"warning: {label}: hmean unavailable: {e}", file=sys.stderr)

    return refs


def _parse_tsv_rows(
    handle: TextIO,
    path: str,
) -> tuple[list[str], list[dict[str, str]]]:
    """
    Parse a headered TSV and reject malformed rows.

    Lines go through 'iter_data_lines', which skips a column-1 '#' line and
    refuses a blank line or an indented header.

    Parameters
    ----------
    handle : TextIO
        Text stream positioned at the start of the TSV.
    path : str
        Path the stream reads, named in an error.

    Returns
    -------
    fields, rows : tuple[list[str], list[dict[str, str]]]
        Header fields and data rows keyed by those fields.

    Raises
    ------
    InputError
        If the header is absent or a data row has the wrong field count, or as
        'check_data_line' does, for a blank line or an indented header.
    """

    lines = iter_data_lines(handle, path, ("#",))
    first = next(lines, None)

    if first is None:
        raise InputError("Input has no header.")

    header_line = first[1].rstrip("\r")
    fields = header_line.split("\t")

    if not fields or any(field == "" for field in fields):
        raise InputError("Invalid header: empty field name found.")

    rows: list[dict[str, str]] = []

    for _number, raw in lines:
        line = raw.rstrip("\r")
        parts = line.split("\t")

        if len(parts) != len(fields):
            raise InputError(
                f"Malformed TSV row: expected {len(fields)} fileds, but "
                f"got {len(parts)}: {line!r}.",
            )

        rows.append(dict(zip(fields, parts, strict=True)))

    return fields, rows


def _coefficient_columns(fields: list[str]) -> dict[str, str]:
    """
    Resolve canonical coefficient names to input columns.
    """

    field_names = set(fields)

    if "sample" not in field_names:
        raise InputError("Missing required column: 'sample'.")

    columns = {
        "pair_s": "pair_s" if "pair_s" in field_names else "s",
        "pair_alpha_rxinput": (
            "pair_alpha_rxinput"
            if "pair_alpha_rxinput" in field_names
            else "alpha_rxinput"
        ),
        "ip_alpha_ip": (
            "ip_alpha_ip" if "ip_alpha_ip" in field_names else "alpha_ip"
        ),
        "in_alpha_in": (
            "in_alpha_in" if "in_alpha_in" in field_names else "alpha_in"
        ),
    }

    for column in columns.values():
        if column not in field_names:
            raise InputError(f"Missing required column: '{column}'.")

    return columns


def _column_as_floats(
    rows: list[dict[str, str]],
    column: str,
) -> list[float]:
    """
    Return one whitespace-trimmed input column as floats.
    """

    try:
        return [float(row[column].strip()) for row in rows]
    except ValueError as error:
        raise InputError(str(error)) from error


def _reference_statistics(
    values: dict[str, list[float]],
) -> dict[str, dict[str, float]]:
    """
    Calculate available reference statistics for every coefficient family.
    """

    return {name: safe_refs(values[name], name) for name in COEFFICIENT_NAMES}


def _output_fields() -> list[str]:
    """
    Return canonical output fields in rendering order.
    """

    fields = ["sample"]

    for name in COEFFICIENT_NAMES:
        fields.append(name)
        fields.extend(f"{name}_{key}" for key in REFERENCE_KEYS)

    return fields


def _adjusted_value(
    value: float,
    references: dict[str, float],
    key: str,
    dp: int | None,
) -> str:
    """
    Format one reference-adjusted value or an empty unavailable field.
    """

    reference = references.get(key)
    if reference is None or reference == 0:
        return ""

    return format_value(value / reference, dp)


def _augmented_rows(
    rows: list[dict[str, str]],
    values: dict[str, list[float]],
    references: dict[str, dict[str, float]],
    dp: int | None,
) -> list[dict[str, str]]:
    """
    Return namespaced raw and reference-adjusted output rows.
    """

    output_rows: list[dict[str, str]] = []

    for i, row in enumerate(rows):
        output_row: dict[str, str] = {"sample": row["sample"]}

        for name in COEFFICIENT_NAMES:
            value = values[name][i]
            output_row[name] = format_value(value, dp)

            for key in REFERENCE_KEYS:
                output_row[f"{name}_{key}"] = _adjusted_value(
                    value,
                    references[name],
                    key,
                    dp,
                )

        output_rows.append(output_row)

    return output_rows


def _write_output(
    args: argparse.Namespace,
    input_path: str,
    fields: list[str],
    rows: list[dict[str, str]],
) -> None:
    """
    Write an augmented table to stdout, a selected path, or the input path.
    """

    if args.in_place:
        output_path = input_path
    elif args.fil_out is None:
        output_path = "-"
    else:
        output_path = args.fil_out

    write_tsv(
        output_path,
        fields,
        [[row[field] for field in fields] for row in rows],
    )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """
    Parse CLI args for reading a coefficients TSV and writing an augmented TSV.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    arguments : argparse.Namespace
        Parsed coefficient-input and output options.

    Raises
    ------
    SystemExit
        If argument parsing fails or help is requested.
    """

    p = CapArgumentParser()
    add_help_cap(p)
    p.add_argument(
        "fil_in",
        help=(
            "Input file path: coefficients.all.tsv[.gz]. If it has the "
            "columns 'mask_sha256' and 'mode', the output ends in them too, "
            "and rows that were not all made under the same mask are refused."
        ),
    )
    p.add_argument(
        "-fo",
        "--fil_out",
        dest="fil_out",
        default=None,
        help=(
            "Output file path; '.gz' is supported. If omitted, write to "
            "stdout."
        ),
    )
    p.add_argument(
        "-ip",
        "--in_place",
        dest="in_place",
        action="store_true",
        default=False,
        help="Overwrite fil_in (writes a temp file then replaces).",
    )
    p.add_argument(
        "-dp",
        "--dp",
        dest="dp",
        type=int,
        default=None,
        help=(
            "Number of significant digits kept in each written value; unset, "
            "or 17 or more, writes each value in full (the shortest digits "
            "that read back exactly)."
        ),
    )

    return p.parse_args(argv)


@run_cli
def main(argv: list[str] | None = None) -> int:
    """
    Read coefficient rows, add namespaced columns, and return an exit status.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    status : int
        Zero after the augmented table is written successfully, or 2, through
        '@run_cli', when the coefficient table or requested reference data are
        invalid.
    """

    argv_parse = sys.argv[1:] if argv is None else argv

    if not argv_parse:
        parse_args(["-h"])

        return 0

    args = parse_args(argv_parse)

    if args.dp is not None and args.dp < 1:
        raise InputError("'--dp' must be >= 1.")

    in_path = args.fil_in

    if args.in_place and args.fil_out is not None:
        raise InputError("Use either '--in_place' or '--fil_out', not both.")

    with open_maybe_gzip_input(in_path) as handle:
        input_fields, rows = _parse_tsv_rows(handle, in_path)

    columns = _coefficient_columns(input_fields)

    if not rows:
        raise InputError("Input has a header but no data rows.")

    status = check_mask_columns(input_fields, rows)

    # Each cell is converted once, so every use of it reads the same number.
    values = {
        name: _column_as_floats(rows, columns[name])
        for name in COEFFICIENT_NAMES
    }
    references = _reference_statistics(values)

    output_fields = _output_fields()
    output_rows = _augmented_rows(rows, values, references, args.dp)

    if status is not None:
        output_fields.extend(COLUMNS_STATUS)

        for row in output_rows:
            row.update(zip(COLUMNS_STATUS, status, strict=True))

    _write_output(args, in_path, output_fields, output_rows)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
