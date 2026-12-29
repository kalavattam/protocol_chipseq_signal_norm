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
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


"""
Input/output helpers for text and compressed workflow files.

Notes
-----
Helpers centralize stdin/stdout handling, gzip-aware open functions, atomic
file output, the shared TSV reader and writer, reading one line ahead, header
prefix parsing, the shared line check for line-oriented text data, and
single-stdin validation.
"""

from __future__ import annotations

import errno
import gzip
import io
import itertools
import os
import secrets
import sys
from collections.abc import Iterable, Iterator, Sequence
from contextlib import (
    AbstractContextManager,
    contextmanager,
    nullcontext,
    suppress,
)
from typing import TextIO, cast

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_format import format_cell

assert sys.version_info >= (3, 11), "Python >= 3.11 required."

# Errors that mean a file system cannot sync a folder, as Linux 'fsync(2)'
# documents them. macOS syncs a folder, as measured on APFS.
ERRNO_SYNC_UNSUPPORTED = frozenset(
    {errno.EINVAL, errno.ENOTSUP, errno.EOPNOTSUPP},
)

DEF_SKP_PFX: tuple[str, ...] = ("#", "track", "browser")


@contextmanager
def open_in(path: str) -> Iterator[TextIO]:
    """
    Open a text input stream.

    Parameters
    ----------
    path : str
        File path or '-' for standard input. A '.gz' suffix is detected
        automatically. A file's line endings are translated to '\\n'.

    Yields
    ------
    handle : TextIO
        Readable text stream. For '-', it is 'sys.stdin', which stays open on
        exit.

    Raises
    ------
    InputError
        If the text read inside the 'with' block is not valid UTF-8.
    OSError
        If the file cannot be opened or read.
    """

    try:
        if path == "-":
            yield sys.stdin
        elif path.lower().endswith(".gz"):
            with gzip.open(path, "rt", encoding="utf-8") as handle:
                yield handle
        else:
            with open(path, encoding="utf-8") as handle:
                yield handle
    except UnicodeDecodeError as error:
        raise InputError(str(error)) from error


def read_first_line(path: str) -> str:
    """
    Read the first line of a text input and no more.

    Parameters
    ----------
    path : str
        File path or '-' for standard input, read through 'open_in', so a '.gz'
        suffix is detected automatically. The line taken from standard input is
        put back, so the next reader of 'sys.stdin' gets every line. That
        reader must iterate over it, as every reader of 'open_in' does.

    Returns
    -------
    line : str
        First line with its newline, or '' if the input is empty.

    Raises
    ------
    InputError
        If the text is not valid UTF-8.
    OSError
        If the file cannot be opened or read.
    """

    with open_in(path) as handle:
        line = next(iter(handle), "")

        if path == "-" and line:
            sys.stdin = cast(TextIO, itertools.chain([line], handle))

    return line


def _check_table_shape(
    header: list[str],
    n_rows: int,
    path: str,
    kind: str,
) -> None:
    """
    Refuse a TSV header that repeats a name, or a table with no rows.

    Parameters
    ----------
    header : list[str]
        Column names in order.
    n_rows : int
        Number of data rows under the header.
    path : str
        Path of the table, named in an error.
    kind : str
        'Input' or 'Output', the first word of an error.

    Raises
    ------
    InputError
        If a column name repeats, or if there are no rows.
    """

    if len(set(header)) != len(header):
        raise InputError(f"{kind} TSV has duplicate column names: '{path}'.")

    if n_rows == 0:
        raise InputError(f"{kind} TSV has a header but no rows: '{path}'.")


def _check_row_length(
    fields: list[str],
    header: list[str],
    number: int,
    path: str,
) -> None:
    """
    Refuse a TSV row whose field count differs from the header's.

    Parameters
    ----------
    fields : list[str]
        Fields of the row.
    header : list[str]
        Column names in order.
    number : int
        One-based line number of the row, named in an error.
    path : str
        Path of the table, named in an error.

    Raises
    ------
    InputError
        If the row has more or fewer fields than the header.
    """

    if len(fields) != len(header):
        noun = "field" if len(fields) == 1 else "fields"

        raise InputError(
            f"line {number} in '{path}' has {len(fields)} {noun}; the header "
            f"has {len(header)}.",
        )


def load_tsv(path: str) -> tuple[list[str], list[dict[str, str]]]:
    """
    Load a TSV table into its header and row dictionaries.

    The table is plain tab-separated text, one line per row, as protocol's
    writers make it. Fields are split on tabs only: a quote mark is part of its
    value, never a delimiter.

    Parameters
    ----------
    path : str
        File path or '-' for standard input, read through 'open_in', so a '.gz'
        suffix is detected automatically. Each line goes through
        'check_data_line', which skips a column-1 '#' line.

    Returns
    -------
    header, rows : tuple[list[str], list[dict[str, str]]]
        Column names in file order, and one dictionary per data row.

    Raises
    ------
    InputError
        If the table has no header, repeats a column name, or has no rows; if a
        row's field count differs from the header's, naming its line; or as
        'check_data_line' does, for a blank line or an indented header.
    """

    with open_in(path) as handle:
        lines = [
            (number, line.rstrip("\n").split("\t"))
            for number, line in enumerate(handle, start=1)
            if check_data_line(line, number, path, ("#",))
        ]

    if not lines:
        raise InputError(f"Input TSV has no header: '{path}'.")

    header = lines[0][1]
    _check_table_shape(header, len(lines) - 1, path, "Input")

    rows = []

    for number, fields in lines[1:]:
        _check_row_length(fields, header, number, path)
        rows.append(dict(zip(header, fields, strict=True)))

    return header, rows


def write_tsv(
    path: str,
    header: Sequence[str],
    rows: Iterable[Sequence[object]],
) -> None:
    """
    Write a table as plain TSV that 'load_tsv' reads back as written.

    Every cell, header names included, is spelled by 'format_cell'. The whole
    text is built and checked in memory before anything is opened, so a refused
    table leaves no file and writes nothing to standard output. The cost is
    that the table is held in memory twice, as cells and as text, which suits
    the small tables protocol writes but not a large stream.

    Parameters
    ----------
    path : str
        File path or '-' for standard output, written through 'open_out', so a
        '.gz' suffix writes gzip and a file appears whole or not at all.
    header : Sequence[str]
        Column names in order.
    rows : Iterable[Sequence[object]]
        Data rows, each with one value per column.

    Raises
    ------
    InputError
        As 'load_tsv' would refuse the text: if a column name repeats, there
        are no rows, a row's length differs from the header's, a line is blank
        or starts with '#', or whitespace comes before a '#'; or if a cell
        holds a tab or a line break, naming its line and field. A user's table
        with CRLF line endings, read from standard input, has such a cell.
    TypeError
        As 'format_cell' does, for a value it cannot spell.
    """

    table = [
        [format_cell(name) for name in header],
        *([format_cell(value) for value in row] for row in rows),
    ]
    _check_table_shape(table[0], len(table) - 1, path, "Output")

    lines = []

    for number, cells in enumerate(table, start=1):
        _check_row_length(cells, table[0], number, path)

        for index, cell in enumerate(cells, start=1):
            if "\t" in cell or "\n" in cell or "\r" in cell:
                raise InputError(
                    f"line {number} in '{path}' has a tab or line break in "
                    f"field {index}.",
                )

        line = "\t".join(cells) + "\n"
        if not check_data_line(line, number, path, ("#",)):
            raise InputError(
                f"line {number} in '{path}' starts with '#', which a reader "
                "skips as a comment.",
            )

        lines.append(line)

    with open_out(path) as handle:
        handle.write("".join(lines))


def _create_temporary_beside(dir_out: str, name: str) -> str:
    """
    Create an empty temporary file in a folder and return its path.

    Parameters
    ----------
    dir_out : str
        Folder that holds the output.
    name : str
        Output file name, used in the temporary name '.<name>.<hex>.tmp'. It is
        cut at the end, so the temporary name fits the folder's longest file
        name when the output name itself does.

    Returns
    -------
    path_tmp : str
        Path of the new file. It is created with mode 0o666, which the kernel
        reduces by the process umask, as 'open(path, "w")' does for a new file,
        so the umask is never read or changed.

    Raises
    ------
    OSError
        If no new file can be created in the folder.
    """

    n_byte_tag = 4
    n_extra = len(f"..{'0' * 2 * n_byte_tag}.tmp")
    n_keep = os.pathconf(dir_out, "PC_NAME_MAX") - n_extra
    stem = os.fsdecode(os.fsencode(name)[:n_keep])

    while True:
        tag = secrets.token_hex(n_byte_tag)
        path_tmp = os.path.join(dir_out, f".{stem}.{tag}.tmp")

        try:
            fd = os.open(path_tmp, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
        except FileExistsError:
            continue

        os.close(fd)

        return path_tmp


def _sync_path(path: str) -> None:
    """
    Flush a file or folder from the system's cache to its disk.

    Parameters
    ----------
    path : str
        File or folder path.

    Raises
    ------
    OSError
        If the path cannot be opened or synced.
    """

    fd = os.open(path, os.O_RDONLY)

    try:
        os.fsync(fd)
    finally:
        os.close(fd)


@contextmanager
def atomic_path(path: str) -> Iterator[str]:
    """
    Yield a temporary path that replaces an output only if the block succeeds.

    The temporary file is created in the output's folder, so the final rename
    stays on one file system. A clean exit renames it over the output; any
    exception deletes it and leaves an existing output as it was. Only a hard
    kill can leave the temporary file behind, and its name, which starts with
    '.<name>.' and ends with '.tmp', marks it as one. A symbolic link is
    followed, so the write lands on its target and the link stays. A hard link
    is not followed: the output gets a new file, and its other names keep the
    old bytes.

    Before the rename, the temporary file is synced to disk, and after it the
    folder is, where the file system allows it. A crash then leaves either the
    old output or the whole new one. On macOS, 'fsync' hands the data to the
    drive but not past the drive's own cache; 'F_FULLFSYNC' would, and is not
    used.

    Parameters
    ----------
    path : str
        Output file path. '-' is refused, since standard output has no path.

    Yields
    ------
    path_tmp : str
        Temporary file path, already created, with the mode the output would
        get from 'open(path, "w")': an existing output's mode, or for a new
        output 0o666 less the umask. The caller writes it by path, as a figure
        or archive writer does.

    Raises
    ------
    ValueError
        If 'path' is '-'.
    IsADirectoryError
        If 'path' is a folder, before the block runs.
    OSError
        If the temporary file cannot be created, synced, or renamed. An error
        on the temporary file names the output path instead. If the folder sync
        fails for a reason other than the file system lacking it, the output is
        already in place, and the error names the folder and says so.
    """

    if path == "-":
        raise ValueError("atomic_path needs a file path, not '-'.")

    path_real = os.path.realpath(path)
    if os.path.isdir(path_real):
        raise IsADirectoryError(errno.EISDIR, os.strerror(errno.EISDIR), path)

    dir_out, name = os.path.split(path_real)

    try:
        path_tmp = _create_temporary_beside(dir_out, name)
    except OSError as error:
        error.filename = path
        raise

    try:
        with suppress(FileNotFoundError):
            os.chmod(path_tmp, os.stat(path_real).st_mode & 0o7777)

        yield path_tmp

        _sync_path(path_tmp)
        os.replace(path_tmp, path_real)
    except BaseException as error:
        with suppress(FileNotFoundError):
            os.unlink(path_tmp)

        if isinstance(error, OSError) and error.filename == path_tmp:
            error.filename = path

        raise

    try:
        _sync_path(dir_out)
    except OSError as error:
        if error.errno in ERRNO_SYNC_UNSUPPORTED:
            return

        raise OSError(
            error.errno,
            f"{error.strerror}; '{path}' was renamed into place, but syncing "
            "its folder failed, so it may not survive a crash",
            dir_out,
        ) from error


@contextmanager
def _open_text_out(path: str) -> Iterator[TextIO]:
    """
    Open a file output as text through a temporary file beside it.

    Parameters
    ----------
    path : str
        Output file path. A '.gz' suffix, in any letter case, writes gzip.

    Yields
    ------
    handle : TextIO
        Writable UTF-8 text stream with '\\n' line endings. It closes before
        the temporary file is renamed over the output.
    """

    with atomic_path(path) as path_tmp:
        if path.lower().endswith(".gz"):
            with _open_gzip_out(path_tmp) as handle:
                yield handle
        else:
            with open(
                path_tmp,
                "w",
                encoding="utf-8",
                newline="\n",
            ) as handle:
                yield handle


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
        wraps 'sys.stdout' without closing it on exit. For a file, the stream
        writes a temporary file beside it through 'atomic_path', so the output
        appears only when the block ends cleanly, and a failed write leaves no
        new file and an existing output as it was.

    Raises
    ------
    OSError
        If the file cannot be opened for writing.
    """

    if path == "-":
        return nullcontext(sys.stdout)

    return _open_text_out(path)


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
    InputError
        If the line is blank or holds only whitespace, or if whitespace comes
        before a configured prefix.
    """

    text = line.rstrip("\n")

    if not text.strip():
        raise InputError(
            f"line {number} in '{path}' is blank; blank lines are not "
            "allowed.",
        )

    if is_header(text, skp_pfx):
        return False

    stripped = text.lstrip()

    for prefix in skp_pfx:
        if stripped.startswith(prefix):
            raise InputError(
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
    InputError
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
    InputError
        If more than one '-' is present.
    """

    if paths.count("-") > 1:
        raise InputError("At most one '-' (stdin) path is allowed.")
