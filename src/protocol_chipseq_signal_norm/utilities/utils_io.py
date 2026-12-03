#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: utils_io.py
#
# Copyright 2025-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5-series models; most recent: GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5).
#
# Distributed under the MIT license.


"""
Input/output helpers for text and compressed workflow files.

Notes
-----
Helpers centralize stdin/stdout handling, gzip-aware open functions, header
prefix parsing, the shared line check for line-oriented text data, and
single-stdin validation.
"""

from __future__ import annotations

import csv
import gzip
import io
import sys
from collections.abc import Iterator
from contextlib import AbstractContextManager, contextmanager, nullcontext
from typing import TextIO

assert sys.version_info >= (3, 11), "Python >= 3.11 required."

DEF_SKP_PFX: tuple[str, ...] = ("#", "track", "browser")


def open_in(
    path: str,
    newline: str | None = None,
) -> AbstractContextManager[TextIO]:
    """
    Open a text input stream.

    Parameters
    ----------
    path : str
        File path or '-' for standard input. A '.gz' suffix is detected
        automatically.
    newline : str | None, default None
        Newline mode passed to 'open' or 'gzip.open'. 'None' translates line
        endings to '\\n'; '""' keeps them, as 'csv' requires. It applies only
        to a file path: 'sys.stdin' is yielded as it is, so it is refused for
        '-'.

    Returns
    -------
    manager : AbstractContextManager[TextIO]
        Context manager yielding a readable text stream. For '-', the manager
        wraps 'sys.stdin' without closing it on exit.

    Raises
    ------
    ValueError
        If 'newline' is given with '-'.
    """

    if path == "-":
        if newline is not None:
            raise ValueError(
                "'newline' applies only to a file path, not to '-' "
                "(standard input).",
            )

        return nullcontext(sys.stdin)

    if path.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline=newline)

    return open(path, encoding="utf-8", newline=newline)


def load_tsv(path: str) -> tuple[list[str], list[dict[str, str]]]:
    """
    Load a TSV table into its header and row dictionaries.

    Parameters
    ----------
    path : str
        File path or '-' for standard input, read through 'open_in', so a '.gz'
        suffix is detected automatically. Each line goes through
        'check_data_line', which skips a column-1 '#' line. Data lines reach
        the CSV reader with their endings, so a quoted field keeps its line
        break.

    Returns
    -------
    header, rows : tuple[list[str], list[dict[str, str]]]
        Column names in file order, and one dictionary per data row.

    Raises
    ------
    ValueError
        If the table has no header or repeats a column name, or as
        'check_data_line' does, for a blank line or an indented header.
    """

    # Standard input keeps its own newline mode, so 'newline' is left unset.
    newline = None if path == "-" else ""

    with open_in(path, newline=newline) as handle:
        lines = (
            line
            for number, line in enumerate(handle, start=1)
            if check_data_line(line, number, path, ("#",))
        )
        reader = csv.DictReader(lines, delimiter="\t")
        header = reader.fieldnames or []
        rows = [dict(row) for row in reader]

    if not header:
        raise ValueError(f"Input TSV has no header: '{path}'.")

    if len(set(header)) != len(header):
        raise ValueError(
            f"Input TSV has duplicate column names: '{path}'.",
        )

    return header, rows


@contextmanager
def _open_gzip_out(path: str) -> Iterator[TextIO]:
    """
    Open a gzip text output stream whose bytes depend only on its text.

    The gzip header records a modification time of zero and no file name, so
    writing the same text to any path at any time gives the same bytes.

    Parameters
    ----------
    path : str
        Output file path.

    Yields
    ------
    handle : TextIO
        Writable UTF-8 text stream with '\\n' line endings. The stream, the
        gzip member, and the file close on exit.
    """

    with (
        open(path, "wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as member,
        io.TextIOWrapper(member, encoding="utf-8", newline="\n") as handle,
    ):
        yield handle


def open_out(path: str) -> AbstractContextManager[TextIO]:
    """
    Open a text output stream.

    Parameters
    ----------
    path : str
        File path or '-' for standard output. A '.gz' suffix is detected
        automatically, and a gzip output records no time or file name, so the
        same text always gives the same bytes.

    Returns
    -------
    manager : AbstractContextManager[TextIO]
        Context manager yielding a writable text stream. For '-', the manager
        wraps 'sys.stdout' without closing it on exit.

    Raises
    ------
    OSError
        If the file cannot be opened for writing.
    """

    if path == "-":
        return nullcontext(sys.stdout)

    if path.lower().endswith(".gz"):
        return _open_gzip_out(path)

    return open(path, "w", encoding="utf-8", newline="\n")


def parse_skp_pfx(
    csv: str | None,
    default: tuple[str, ...] = DEF_SKP_PFX,
) -> tuple[str, ...]:
    """
    Parse a comma-separated list of header prefixes.

    Parameters
    ----------
    csv : str | None
        Comma-delimited prefixes such as '#,track,browser'. 'None' and
        '__default__' select 'default'; an empty string disables skipping.
    default : tuple[str, ...], default=DEF_SKP_PFX
        Fallback prefixes.

    Returns
    -------
    prefixes : tuple[str, ...]
        Effective prefixes for header detection.
    """

    if csv is None:
        return default

    s = csv.strip()
    if not s:
        return ()

    if s == "__default__":
        return default

    return tuple(token.strip() for token in s.split(",") if token.strip())


def is_header(line: str, skp_pfx: tuple[str, ...] = DEF_SKP_PFX) -> bool:
    """
    Return whether a line is a header line.

    Parameters
    ----------
    line : str
        Raw input line, with or without a trailing newline.
    skp_pfx : tuple[str, ...], default=DEF_SKP_PFX
        Prefixes that mark a header line when it starts at column 1.

    Returns
    -------
    is_header : bool
        'True' when the line itself starts with a configured prefix; 'False'
        for every other line, a blank line or an indented header included.
    """

    return line.startswith(skp_pfx)


def check_data_line(
    line: str,
    number: int,
    path: str,
    skp_pfx: tuple[str, ...] = DEF_SKP_PFX,
) -> bool:
    """
    Classify one line of line-oriented text data as data or header.

    This is the Python realization of 'INPUT.LINES': every reader of
    line-oriented text data classifies its lines here, directly or through
    'iter_data_lines'.

    Parameters
    ----------
    line : str
        Raw input line, with or without a trailing newline.
    number : int
        One-based line number, named in an error.
    path : str
        Path of the file holding the line, named in an error.
    skp_pfx : tuple[str, ...], default=DEF_SKP_PFX
        Prefixes that mark a header line when it starts at column 1. An empty
        tuple makes no line a header.

    Returns
    -------
    is_data : bool
        'True' for a data line; 'False' for a header line to skip.

    Raises
    ------
    ValueError
        If the line is blank or holds only whitespace, or if whitespace comes
        before a configured prefix.
    """

    text = line.rstrip("\n")

    if not text.strip():
        raise ValueError(
            f"line {number} in '{path}' is blank; blank lines are not "
            "allowed.",
        )

    if is_header(text, skp_pfx):
        return False

    stripped = text.lstrip()

    for prefix in skp_pfx:
        if stripped.startswith(prefix):
            raise ValueError(
                f"line {number} in '{path}' starts with whitespace before "
                f"'{prefix}'; header lines must start at column 1.",
            )

    return True


def iter_data_lines(
    handle: TextIO,
    path: str,
    skp_pfx: tuple[str, ...] = DEF_SKP_PFX,
) -> Iterator[tuple[int, str]]:
    """
    Yield the data lines of a text stream with their line numbers.

    Parameters
    ----------
    handle : TextIO
        Open text-mode handle positioned at the start of the data.
    path : str
        Path the handle reads, named in an error.
    skp_pfx : tuple[str, ...], default=DEF_SKP_PFX
        Prefixes that mark a header line when it starts at column 1.

    Yields
    ------
    number, line : tuple[int, str]
        One-based line number and the data line without its trailing newline.

    Raises
    ------
    ValueError
        As 'check_data_line' does, for a blank line or an indented header.
    """

    for number, line in enumerate(handle, start=1):
        if check_data_line(line, number, path, skp_pfx):
            yield number, line.rstrip("\n")


def ensure_single_stdin(paths: list[str]) -> None:
    """
    Enforce at most one '-' (stdin) among provided paths.

    Parameters
    ----------
    paths : list[str]
        Positional path arguments provided by the user.

    Raises
    ------
    ValueError
        If more than one '-' is present.
    """

    if paths.count("-") > 1:
        raise ValueError("At most one '-' (stdin) path is allowed.")
