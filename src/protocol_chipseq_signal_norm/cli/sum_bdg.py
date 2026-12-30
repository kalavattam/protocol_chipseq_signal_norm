#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: sum_bdg.py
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
Sum values from one or more bedGraph files.

The CLI prints a tab-separated table with the columns 'path' and 'total' and
one row per input. With '--weight', each value is multiplied by interval width
before summing.

Notes
-----
Input is streamed and may be plain text, gzip-compressed, or stdin.

Examples
--------
python -m protocol_chipseq_signal_norm.cli.sum_bdg \\
    [--weight] [--dp <int>] <file> [track_2 ...]
"""

from __future__ import annotations

import argparse
import signal
import sys
from contextlib import redirect_stdout, suppress

from protocol_chipseq_signal_norm.utilities.utils_bdg import iter_rows_bdg
from protocol_chipseq_signal_norm.utilities.utils_check import (
    check_bedgraph_path,
    check_exists,
    validate_comparison,
)
from protocol_chipseq_signal_norm.utilities.utils_cli import (
    CapArgumentParser,
    add_help_cap,
    run_cli,
)
from protocol_chipseq_signal_norm.utilities.utils_format import format_value
from protocol_chipseq_signal_norm.utilities.utils_io import (
    DEF_SKP_PFX,
    ensure_single_stdin,
    open_in,
    parse_skp_pfx,
    write_tsv,
)
from protocol_chipseq_signal_norm.utilities.utils_mask import (
    read_status,
    skip_status,
)

with suppress(AttributeError, ValueError):
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)

assert sys.version_info >= (3, 11), "Python >= 3.11 required."


# TODO: Warn and exit when a user supplies interactive-mode flags.


def sum_bdg(path: str, *, weight: bool, skp_pfx: tuple[str, ...]) -> float:
    """
    Sum (integrate) a bedGraph track.

    Parameters
    ----------
    path : str
        Path to bedGraph file ('.gz' is handled), or '-' for stdin.
    weight : bool
        If True, accumulate 'val * (end - start)'; otherwise just 'val'.
    skp_pfx : tuple[str, ...]
        Header/metadata prefixes to skip when they start at column 1.

    Returns
    -------
    total : float
        The summed total.

    Raises
    ------
    InputError
        If a line is blank or an indented header, or if a data line has fewer
        than four fields, non-integer coordinates, an end at or before its
        start, or a value that is not a number. Also as 'read_status' does, for
        a malformed mask status.

    Notes
    -----
    - Lines beginning at column 1 with any of 'skp_pfx' are ignored.
    - A mask status on line 1 is ignored, whatever 'skp_pfx' holds.
    - Non-finite values (NaN/±inf) are ignored.
    - Sorting is not required for summation.
    """

    skp_pfx = skip_status(skp_pfx, read_status(path))
    total = 0.0

    with open_in(path) as handle:
        for (
            _chromosome,
            start,
            end,
            _token,
            numeric_value,
        ) in iter_rows_bdg(handle, path, skp_pfx):
            if numeric_value is None:
                continue

            total += numeric_value * (end - start) if weight else numeric_value

    return total


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """
    Parse command-line arguments.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    arguments : argparse.Namespace
        Parsed bedGraph inputs and summation options.

    Raises
    ------
    SystemExit
        If argument parsing fails or help is requested.
    """

    parser = CapArgumentParser(
        description=(
            "Sum (integrate) bedGraph file(s) and print a tab-separated table "
            "with the columns 'path' and 'total', one row per file. Use "
            "'--weight' when values are per-base averages (e.g., deepTools "
            "CPM/BPM/RPKM/RPGC). For per-bin totals (e.g., "
            "'compute_signal.py'), '--weight' is not needed."
        ),
    )
    add_help_cap(parser)
    parser.add_argument(
        "-v",
        "--verbose",
        dest="verbose",
        action="store_true",
        default=False,
        help=(
            "Run script in verbose mode.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "-w",
        "--weight",
        dest="weight",
        action="store_true",
        default=False,
        help=(
            "Weight values by width (end - start) prior to integration.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "-dp",
        "--dp",
        dest="dp",
        type=int,
        default=None,
        help=(
            "Number of significant digits kept in each written value; unset, "
            "or 17 or more, writes each value in full (the shortest digits "
            "that read back exactly).\n"
            "\n"
        ),
    )
    parser.add_argument(
        "-sp",
        "--skp_pfx",
        dest="skp_pfx",
        type=str,
        default=",".join(DEF_SKP_PFX),
        help=(
            "Comma-separated list of header prefixes to skip in bedGraph "
            "headers/metadata; to disable skipping, pass an empty string "
            "(default: %(default)s).\n"
            "\n"
        ),
    )
    parser.add_argument(
        "paths",
        nargs="+",
        help=(
            "bedGraph paths ('.gz' is handled), or '-' for stdin (at most, "
            "one '-' is allowed). A name ending in '.bdg' or '.bg' is "
            "refused; use '.bedGraph'."
        ),
    )

    argv_parse = sys.argv[1:] if argv is None else argv

    if not argv_parse:
        parser.print_help(sys.stderr)
        raise SystemExit(0)

    return parser.parse_args(argv_parse)


@run_cli
def main(argv: list[str] | None = None) -> int:
    """
    Execute the primary control flow for the script.

    Parameters
    ----------
    argv : list[str] | None
        Optional argument vector for testing. When None (default), uses
        sys.argv[1:].

    Returns
    -------
    status : int
        Process exit code. Returns 0 on success after printing a table with the
        columns 'path' and 'total' and one row for each input, or 2, through
        '@run_cli', for an anticipated failure.

    Raises
    ------
    SystemExit
        For help or a parser rejection, which '@run_cli' passes through.

    Notes
    -----
    - A missing input or a malformed bedGraph line is reported on stderr as one
      'error(sum_bdg.py::main): ...' line, naming the path, and the run exits
      with status 2.
    - Validates that '--dp', when given, is >= 1, and that at most one '-'
      (stdin) path is given.
    - Header prefixes are parsed once and reused for all inputs.
    - Inputs are summed in the order given, and the table is printed after the
      last one; the first failing input ends the run, and no table is printed.
    - With '--weight' (and equivalent flags), values are multiplied by (end -
      start) before summing; otherwise, the value column is summed as-is.
    - Printed totals are written in full, or to '--dp' significant digits.
    """

    args = parse_args(argv)

    ensure_single_stdin(args.paths)

    for p in args.paths:
        if p != "-":
            check_bedgraph_path(p)
            check_exists(p, "file", "bedGraph")

    validate_comparison(args.dp, "ge", 1, "dp", allow_none=True)

    skp_pfx = parse_skp_pfx(args.skp_pfx, default=DEF_SKP_PFX)

    if args.verbose:
        with redirect_stdout(sys.stderr):
            print("########################")
            print("## Arguments: sum_bdg ##")
            print("########################")
            print("")
            print("--verbose")

            if args.weight:
                print("--weight")

            print(f"--dp     {'unset' if args.dp is None else args.dp}")
            print(f"--skp_pfx {skp_pfx}")

            for path in args.paths:
                print(f"  {path}")

            print("")
            print("")

    rows = []

    for path in args.paths:
        total = sum_bdg(
            path,
            weight=args.weight,
            skp_pfx=skp_pfx,
        )
        rows.append((path, format_value(total, args.dp)))

    write_tsv("-", ("path", "total"), rows)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
