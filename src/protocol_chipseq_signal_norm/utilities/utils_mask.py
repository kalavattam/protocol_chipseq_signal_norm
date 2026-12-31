#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: utils_mask.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Read a mask of excluded regions, clip fragments to it, and state its use.

Notes
-----
The mask status of a file is the mask and mode that it was made under. A masked
file holds it as its first line, and a file without that line is unmasked. The
status is the digest of the merged regions, so a compressed or reordered copy
of a mask is the same mask.

Run as a module with file paths as its arguments, this file prints nothing and
exits with 0 if they share one mask status, and with 2 if they do not.
'submit_compute_signal.sh' uses it so, and it is no command of its own.

A mask is the union of the rows of a BED file, in 0-based, half-open
coordinates. Clipping keeps the pieces of a fragment that lie outside the mask,
and every piece carries the fragment's own length. A piece also carries the end
of the piece before it, so a counter can tell one fragment's pieces from
another fragment.
"""

from __future__ import annotations

import gzip
import hashlib
import os
import re
import sys
import zlib
from bisect import bisect_left, bisect_right
from collections import Counter
from collections.abc import (
    Collection,
    Iterable,
    Iterator,
    Mapping,
    Sequence,
)
from dataclasses import dataclass, field
from itertools import pairwise
from typing import NamedTuple

from protocol_chipseq_signal_norm.utilities.utils_bdg import (
    load_chromosome_sizes,
)
from protocol_chipseq_signal_norm.utilities.utils_check import (
    InputError,
    check_exists,
)
from protocol_chipseq_signal_norm.utilities.utils_chrom import sort_chrom
from protocol_chipseq_signal_norm.utilities.utils_cli import run_cli
from protocol_chipseq_signal_norm.utilities.utils_io import (
    check_data_line,
    open_in,
    open_out,
    read_first_line,
    write_tsv,
)

assert sys.version_info >= (3, 11), "Python >= 3.11 required."

# Name the ways a mask can be applied; the first is the default.
MODE_MASK_CHOICES = ("clip",)

# Name what an output's full name gains for each of the mask's by-products.
EXT_TALLY = ".mask_frg.tsv"
EXT_ZONE = ".mask_zone.bed"

HEADER_TALLY = (
    "chrom",
    "start",
    "end",
    "n_removed",
    "n_clipped",
    "mask_sha256",
    "mode",
)

# Begin the first line of a masked file, and match that whole line.
PFX_STATUS = "# mask"

# The columns that say the same in each row of a scaling-factor table.
COLUMNS_STATUS = ("mask_sha256", "mode")

RE_STATUS = re.compile(
    rf"{PFX_STATUS} sha256=([0-9a-f]{{64}}) mode=({'|'.join(MODE_MASK_CHOICES)})",
)

# Begin every gzip file.
MAGIC_GZIP = b"\x1f\x8b"

# Match a coordinate: ASCII digits only, and too few to overflow 64 bits.
RE_COORD = re.compile(r"[0-9]{1,18}")

# Say once, after the rows on unknown contigs, how a mask may name others.
HINT_CONTIG = (
    "A mask may also name contigs that the alignment file does not have, such "
    "as those of a spike-in species, if '--chr_siz' gives their lengths."
)

# A piece is a contig, start, end, the whole fragment's length, and the end of
# the same fragment's piece before it, or None for its first or only piece.
Piece = tuple[str, int, int, int, int | None]


class MaskStatus(NamedTuple):
    """
    State which mask a file was made under, and how it was applied.

    Parameters
    ----------
    sha256 : str
        Digest of the mask's merged regions, from 'digest_mask'.
    mode : str
        One of 'MODE_MASK_CHOICES'.
    """

    sha256: str
    mode: str

    def format_line(self) -> str:
        """
        Return the first line of a file made under this mask.
        """

        return f"{PFX_STATUS} sha256={self.sha256} mode={self.mode}\n"


@dataclass(frozen=True)
class Mask:
    """
    Hold the excluded regions of each contig as sorted, disjoint intervals.

    Parameters
    ----------
    intervals : dict[str, tuple[list[int], list[int]]]
        Each masked contig's interval starts and their ends, in order.

    Raises
    ------
    ValueError
        If a contig's intervals are empty, unsorted, overlapping, or abutting,
        which 'read_mask' never makes.
    """

    intervals: dict[str, tuple[list[int], list[int]]]

    def __post_init__(self) -> None:
        for chrom, (starts, ends) in self.intervals.items():
            edges = [
                edge
                for interval in zip(starts, ends, strict=True)
                for edge in interval
            ]

            if any(left >= right for left, right in pairwise(edges)):
                raise ValueError(
                    f"Mask intervals on {chrom!r} must be sorted, disjoint, "
                    "and not empty.",
                )

    def iter_intervals(self) -> Iterator[tuple[str, int, int]]:
        """
        Yield each interval as contig, start, and end, in output order.
        """

        for chrom in sorted(self.intervals, key=sort_chrom):
            for start, end in zip(*self.intervals[chrom], strict=True):
                yield chrom, start, end

    def select_contig(self, chrom: str) -> Mask:
        """
        Return the part of the mask on one contig.
        """

        if chrom not in self.intervals:
            return Mask({})

        return Mask({chrom: self.intervals[chrom]})


@dataclass
class MaskTally:
    """
    Count the fragments that each interval of a mask removes or clips.

    Parameters
    ----------
    removed, clipped : Counter[tuple[str, int]]
        Fragments removed or clipped, by contig and interval start.
    n_removed, n_clipped : int
        Fragments removed or clipped in all, each counted once.
    """

    removed: Counter[tuple[str, int]] = field(default_factory=Counter)
    clipped: Counter[tuple[str, int]] = field(default_factory=Counter)
    n_removed: int = 0
    n_clipped: int = 0

    def add_fragment(
        self,
        chrom: str,
        starts: Iterable[int],
        is_removed: bool,
    ) -> None:
        """
        Count one fragment in each interval it touches and once in the totals.

        Parameters
        ----------
        chrom : str
            Contig of the fragment.
        starts : Iterable[int]
            Starts of the intervals that the fragment touches.
        is_removed : bool
            Whether the fragment lies wholly inside the mask.
        """

        counts = self.removed if is_removed else self.clipped

        for start in starts:
            counts[chrom, start] += 1

        if is_removed:
            self.n_removed += 1
        else:
            self.n_clipped += 1

    def add_tally(self, other: MaskTally) -> None:
        """
        Add the counts of another tally, which counted other fragments.
        """

        self.removed.update(other.removed)
        self.clipped.update(other.clipped)
        self.n_removed += other.n_removed
        self.n_clipped += other.n_clipped

    def list_rows(
        self,
        mask: Mask,
    ) -> list[tuple[str, int | None, int | None, int, int]]:
        """
        List one row per interval of the mask, then the totals.

        Parameters
        ----------
        mask : Mask
            Mask whose intervals were counted.

        Returns
        -------
        rows : list[tuple[str, int | None, int | None, int, int]]
            Contig, start, end, and the fragments removed and clipped. The last
            row is named 'total' and has no start or end.
        """

        rows: list[tuple[str, int | None, int | None, int, int]] = [
            (
                chrom,
                start,
                end,
                self.removed[chrom, start],
                self.clipped[chrom, start],
            )
            for chrom, start, end in mask.iter_intervals()
        ]
        rows.append(("total", None, None, self.n_removed, self.n_clipped))

        return rows


def digest_mask(mask: Mask) -> str:
    """
    Return the SHA-256 digest of a mask's merged regions, as BED rows.
    """

    digest = hashlib.sha256()

    for chrom, start, end in mask.iter_intervals():
        digest.update(f"{chrom}\t{start}\t{end}\n".encode())

    return digest.hexdigest()


def parse_status(line: str, path: str) -> MaskStatus | None:
    """
    Parse the mask status from the first line of a file.

    Parameters
    ----------
    line : str
        First line, with or without its newline, or '' for an empty file.
    path : str
        The file's path, named in an error.

    Returns
    -------
    status : MaskStatus | None
        The mask and mode, or None for a line that does not start with
        '# mask', which means that the file is unmasked.

    Raises
    ------
    InputError
        If the line starts with '# mask' and is not a whole status line.
    """

    if not line.startswith(PFX_STATUS):
        return None

    match = RE_STATUS.fullmatch(line.rstrip("\n"))

    if match is None:
        raise InputError(
            f"line 1 in '{path}' starts with '{PFX_STATUS}' and is not a mask "
            f"status: it must read '{PFX_STATUS} sha256=<64 hexadecimal "
            "digits> mode=<mode>', with a mode of "
            f"{', '.join(MODE_MASK_CHOICES)}.",
        )

    return MaskStatus(*match.groups())


def read_status(path: str) -> MaskStatus | None:
    """
    Read the mask status of a file from its first line only.

    Parameters
    ----------
    path : str
        File path or '-' for standard input, read through 'read_first_line', so
        a '.gz' suffix is detected and standard input keeps its first line.

    Returns
    -------
    status : MaskStatus | None
        The mask and mode, or None for an unmasked file.

    Raises
    ------
    InputError
        As 'parse_status' does, or if the line is not UTF-8 text.
    OSError
        If the file cannot be opened or read.
    """

    return parse_status(read_first_line(path), path)


def describe_status(status: MaskStatus | None) -> str:
    """
    Spell a mask status for a message.
    """

    if status is None:
        return "no mask"

    return f"sha256={status.sha256} mode={status.mode}"


def note_scl_fct(status: MaskStatus | None) -> None:
    """
    Say on stderr under which mask a typed scaling factor is used, if any.

    Parameters
    ----------
    status : MaskStatus | None
        Status of the track or tracks that the factor multiplies; nothing is
        printed for None.

    Notes
    -----
    A factor is a bare number, so no command can tell which mask, if any, it
    was worked out under. The scaling-factor table names that mask.
    """

    if status is None:
        return

    print(
        "Note: '--scl_fct' is used as given, under the mask "
        f"{describe_status(status)}. A factor from counts under another mask, "
        "or under none, does not fit it; the columns 'mask_sha256' and "
        "'mode' of the scaling-factor table say which mask it is for.",
        file=sys.stderr,
    )


def check_same_mask(paths: Iterable[str]) -> MaskStatus | None:
    """
    Refuse files that were not all made under one mask and mode.

    Parameters
    ----------
    paths : Iterable[str]
        Paths of the files that a command combines, each as 'read_status' takes
        it.

    Returns
    -------
    status : MaskStatus | None
        The status that the files share, which is None if all are unmasked.

    Raises
    ------
    InputError
        If two files differ in status. The message names every file and its
        status. Also as 'read_status' does.
    OSError
        If a file cannot be opened or read.
    """

    statuses = {path: read_status(path) for path in paths}

    if len(set(statuses.values())) > 1:
        listed = ", ".join(
            f"'{path}' ({describe_status(status)})"
            for path, status in statuses.items()
        )

        raise InputError(
            f"these files were not made under the same mask: {listed}. Make "
            "them again under one mask, or all without one.",
        )

    return next(iter(statuses.values()), None)


def check_mask_columns(
    header: Sequence[str],
    rows: Iterable[Mapping[str, str]],
) -> MaskStatus | None:
    """
    Read the mask that every row of a scaling-factor table was made under.

    Parameters
    ----------
    header : Sequence[str]
        Column names of the table.
    rows : Iterable[Mapping[str, str]]
        Rows of the table, keyed by those names.

    Returns
    -------
    status : MaskStatus | None
        The mask and mode of the rows, or None for a table without the columns
        of 'COLUMNS_STATUS'.

    Raises
    ------
    InputError
        If the table lacks one of the two columns, if a row does not hold a
        digest and a mode, or if two rows were made under different masks.
    """

    col_sha, col_mode = COLUMNS_STATUS

    if col_sha not in header:
        return None

    if col_mode not in header:
        raise InputError(
            f"the table has a column '{col_sha}' without a column "
            f"'{col_mode}'.",
        )

    first: MaskStatus | None = None

    for number, row in enumerate(rows, start=1):
        status = MaskStatus(row[col_sha], row[col_mode])

        if RE_STATUS.fullmatch(status.format_line().rstrip("\n")) is None:
            raise InputError(
                f"data row {number} does not say which mask it was made "
                f"under: '{col_sha}' is '{status.sha256}' and '{col_mode}' is "
                f"'{status.mode}'. Rows made without a mask go in a table of "
                "their own.",
            )

        if first is not None and status != first:
            raise InputError(
                f"data rows 1 and {number} were not made under the same mask: "
                f"{describe_status(first)}, and {describe_status(status)}.",
            )

        first = status

    return first


def check_pseudo_masks(
    fil_a: str | None,
    fil_b: str | None,
    n_ovlp_a: float | None,
    n_ovlp_b: float | None,
) -> MaskStatus | None:
    """
    Refuse a pseudocount pair whose two sides may be under different masks.

    A track is compared even if its count is given and the track is not read
    for it. A count that is given without its track states no mask, so it is
    refused beside a masked track.

    Parameters
    ----------
    fil_a, fil_b : str | None
        Tracks A and B, or None. A path that does not exist is passed over: the
        caller has refused it already unless it does not read it.
    n_ovlp_a, n_ovlp_b : float | None
        Overlap counts given for A and B, or None.

    Returns
    -------
    status : MaskStatus | None
        The status that the tracks share, which is None if they are unmasked.

    Raises
    ------
    InputError
        If the tracks differ in status, or if one is masked and the other side
        is only a count. Also as 'read_status' does.
    OSError
        If a track cannot be opened or read.
    """

    sides = (("A", fil_a, n_ovlp_a), ("B", fil_b, n_ovlp_b))
    tracks = {
        side: path
        for side, path, _ in sides
        if path is not None and (path == "-" or os.path.isfile(path))
    }

    status = check_same_mask(tracks.values())

    if status is None:
        return None

    for side, _, n_ovlp in sides:
        if side not in tracks and n_ovlp is not None:
            path = next(iter(tracks.values()))

            raise InputError(
                f"'{path}' ({describe_status(status)}) was made under a mask, "
                f"and '--n_ovlp_{side}' is a number that states none; give "
                f"'--fil_{side}' as well, made under the same mask.",
            )

    return status


def skip_status(
    skp_pfx: tuple[str, ...],
    status: MaskStatus | None,
) -> tuple[str, ...]:
    """
    Make sure that a reader's header prefixes skip a status line.

    Parameters
    ----------
    skp_pfx : tuple[str, ...]
        Prefixes that mark a header line, from '--skp_pfx'.
    status : MaskStatus | None
        Status of the files to read.

    Returns
    -------
    skp_pfx : tuple[str, ...]
        The prefixes, with that of a status line added if the files have one
        and no prefix covers it.
    """

    if status is None or status.format_line().startswith(skp_pfx):
        return skp_pfx

    return (*skp_pfx, PFX_STATUS)


def _parse_row(
    line: str,
    where: str,
    siz_chr: Mapping[str, int],
) -> tuple[str, int, int]:
    """
    Parse one data row of a mask and check its interval.

    Parameters
    ----------
    line : str
        Data line without its newline.
    where : str
        The line's number and file, which begin an error.
    siz_chr : Mapping[str, int]
        Length of each contig that the run knows.

    Returns
    -------
    chrom, start, end : tuple[str, int, int]
        The row's interval. Its contig may be one that the run does not know.

    Raises
    ------
    InputError
        If the row has fewer than three fields, a coordinate that is not a
        whole number of 0 or more, an empty or reversed interval, or an end
        past its contig's.
    """

    fields = line.split("\t")

    if len(fields) < 3:
        noun = "field" if len(fields) == 1 else "fields"

        raise InputError(
            f"{where} has {len(fields)} tab-separated {noun}; a mask row "
            "needs at least 3.",
        )

    chrom, text_start, text_end = fields[:3]
    are_coords = all(
        RE_COORD.fullmatch(text) for text in (text_start, text_end)
    )

    if not are_coords:
        raise InputError(
            f"{where} has coordinates '{text_start}' and '{text_end}'; each "
            "must be a whole number of 0 or more, in at most 18 digits 0-9.",
        )

    start, end = int(text_start), int(text_end)

    if start >= end:
        raise InputError(
            f"{where} is empty or reversed: start {start}, end {end}.",
        )

    if chrom in siz_chr and end > siz_chr[chrom]:
        raise InputError(
            f"{where} ends at {end}, past the end of '{chrom}' "
            f"({siz_chr[chrom]} bp).",
        )

    return chrom, start, end


def _find_respelled(chrom: str, siz_chr: Mapping[str, int]) -> str | None:
    """
    Find a known contig whose name differs from another by a 'chr' prefix.

    Parameters
    ----------
    chrom : str
        Name to look for, without its prefix or with one.
    siz_chr : Mapping[str, int]
        Length of each known contig.

    Returns
    -------
    name : str | None
        The known contig's name, or None if there is none.
    """

    for name in (chrom.removeprefix("chr"), f"chr{chrom}"):
        if name != chrom and name in siz_chr:
            return name

    return None


def _describe_unknown(
    chrom: str,
    where: str,
    siz_chr: Mapping[str, int],
) -> str:
    """
    Say that a mask row's contig is unknown, and how the run may spell it.

    Parameters
    ----------
    chrom : str
        Contig of the row.
    where : str
        The line's number and file, which begin the message.
    siz_chr : Mapping[str, int]
        Length of each contig that the run knows.

    Returns
    -------
    message : str
        The message, with the matching name if only a 'chr' prefix differs.
    """

    message = f"{where} is on contig '{chrom}', which the run does not use"
    name = _find_respelled(chrom, siz_chr)

    return f"{message}." if name is None else f"{message}; it uses '{name}'."


def _check_first_line(line: str, path: str) -> None:
    """
    Refuse a mask whose first line is, or starts as, a mask status.

    Parameters
    ----------
    line : str
        First line of the mask.
    path : str
        The mask's path, named in an error.

    Raises
    ------
    InputError
        If the line starts with '# mask'. The message says what to do.
    """

    try:
        status = parse_status(line, path)
    except InputError as error:
        raise InputError(
            f"{error} A comment on the first line of a mask may not start "
            f"with '{PFX_STATUS}', so reword it or move it down.",
        ) from error

    if status is not None:
        raise InputError(
            f"'{path}' was itself made under a mask, so its rows are not the "
            "regions of a mask; give the BED file of the regions.",
        )


def _merge_intervals(
    rows: Iterable[tuple[str, int, int]],
) -> dict[str, tuple[list[int], list[int]]]:
    """
    Merge rows that overlap or abut into the union of their intervals.
    """

    intervals: dict[str, tuple[list[int], list[int]]] = {}

    for chrom, start, end in sorted(rows):
        starts, ends = intervals.setdefault(chrom, ([], []))

        if ends and start <= ends[-1]:
            ends[-1] = max(ends[-1], end)
        else:
            starts.append(start)
            ends.append(end)

    return intervals


def _explain_unreadable(path: str, error: Exception) -> str:
    """
    Say why a mask cannot be read as text, naming its path.

    Parameters
    ----------
    path : str
        BED path of the mask, which was opened.
    error : Exception
        What decompressing or decoding the file raised.

    Returns
    -------
    message : str
        That the content does not fit the ending '.gz' or its absence, or else
        the error's own text.

    Raises
    ------
    OSError
        If the file cannot be read again.
    """

    with open(path, "rb") as handle:
        is_gzip = handle.read(len(MAGIC_GZIP)) == MAGIC_GZIP

    if is_gzip and not path.lower().endswith(".gz"):
        return (
            f"'{path}' holds gzip data, which does not fit its ending; give "
            "it the ending '.gz', or decompress it."
        )

    if not is_gzip and path.lower().endswith(".gz"):
        return (
            f"'{path}' does not hold gzip data, which its ending '.gz' "
            "promises; take that ending off, or compress the file."
        )

    return f"'{path}' cannot be read: {error}"


def _iter_mask_lines(path: str) -> Iterator[str]:
    """
    Yield the lines of a mask, and name the mask in any error.

    Parameters
    ----------
    path : str
        BED path, read through 'open_in', so a '.gz' suffix is detected.

    Yields
    ------
    line : str
        Line with its newline.

    Raises
    ------
    InputError
        If the file is not UTF-8 text, or is not whole gzip data under a '.gz'
        suffix.
    OSError
        If the file cannot be opened or read.
    """

    try:
        with open_in(path) as handle:
            yield from handle
    except InputError as error:
        # Only text that 'open_in' cannot decode raises this.
        raise InputError(_explain_unreadable(path, error)) from error.__cause__
    except (gzip.BadGzipFile, EOFError, zlib.error) as error:
        raise InputError(_explain_unreadable(path, error)) from error
    except OSError as error:
        if error.filename is None:
            error.filename = path

        raise


def read_mask(path: str, siz_chr: Mapping[str, int]) -> Mask:
    """
    Read a BED file of excluded regions as the union of its rows.

    Parameters
    ----------
    path : str
        BED path, read through 'open_in', so a '.gz' suffix is detected. Its
        coordinates are 0-based and half-open, and columns past the third are
        not read. Each line goes through 'check_data_line', which skips a '#',
        'track', or 'browser' line. Line 1 may not start with '# mask'.
    siz_chr : Mapping[str, int]
        Length of each contig that the run knows.

    Returns
    -------
    mask : Mask
        Sorted, merged intervals. A file without rows gives an empty mask.

    Raises
    ------
    InputError
        If the file was itself made under a mask, such as a '.mask_zone.bed' or
        a masked BED output, whose rows are not the regions of a mask, or if
        its first line only starts as such a file's does. Also if any line is
        refused by 'check_data_line' or is not a valid interval on a contig in
        'siz_chr', naming every such line, or if the file is not UTF-8 text or
        its content does not fit its ending.
    OSError
        If the file cannot be opened or read.
    """

    rows = []
    problems = []
    has_unknown = False

    for number, line in enumerate(_iter_mask_lines(path), start=1):
        if number == 1:
            _check_first_line(line, path)

        try:
            if check_data_line(line, number, path):
                where = f"line {number} in '{path}'"
                row = _parse_row(line.rstrip("\n"), where, siz_chr)

                if row[0] in siz_chr:
                    rows.append(row)
                else:
                    problems.append(_describe_unknown(row[0], where, siz_chr))
                    has_unknown = True
        except InputError as error:
            problems.append(str(error))

    if has_unknown:
        problems.append(HINT_CONTIG)

    if problems:
        raise InputError(" ".join(problems))

    return Mask(_merge_intervals(rows))


def _add_sizes(siz_chr: Mapping[str, int], path: str) -> dict[str, int]:
    """
    Add the contigs that only a chromosome sizes file names.

    Parameters
    ----------
    siz_chr : Mapping[str, int]
        Length of each contig of the alignment file, from its header.
    path : str
        Path of the chromosome sizes file, as 'load_chromosome_sizes' reads it.

    Returns
    -------
    sizes : dict[str, int]
        Length of each contig that either of the two names.

    Raises
    ------
    InputError
        If the two give one contig different lengths, naming each such contig,
        or as 'load_chromosome_sizes' does.
    OSError
        If the file cannot be read.
    """

    sizes = load_chromosome_sizes(path)
    differ = [
        f"'{chrom}' ({sizes[chrom]} bp, not {size} bp)"
        for chrom, size in siz_chr.items()
        if sizes.get(chrom, size) != size
    ]

    if differ:
        raise InputError(
            f"'--chr_siz {path}' and the header of the alignment file give "
            f"different lengths for {', '.join(differ)}, so they are of "
            "different genomes.",
        )

    return {**sizes, **siz_chr}


def load_mask(
    path: str,
    mode: str,
    siz_chr: Mapping[str, int],
    path_siz: str | None = None,
) -> tuple[Mask | None, MaskStatus | None]:
    """
    Read a mask for one alignment file, which may be of one species of several.

    Parameters
    ----------
    path : str
        BED path, as 'read_mask' takes it.
    mode : str
        One of 'MODE_MASK_CHOICES'.
    siz_chr : Mapping[str, int]
        Length of each contig of the alignment file, from its header.
    path_siz : str | None
        Path of a chromosome sizes file that names further contigs. It only
        checks: a row on a contig that it alone names must end within it, and
        is then left out.

    Returns
    -------
    mask, status : tuple[Mask | None, MaskStatus | None]
        The part of the mask on the file's own contigs, and the status of the
        whole mask, which is the same for each file of a run. Both are None for
        a mask without rows. A mask with rows on other contigs alone has a
        status and no intervals.

    Raises
    ------
    InputError
        As 'read_mask' and 'load_chromosome_sizes' do, if the header and the
        sizes file give one contig different lengths, or if a row would be left
        out although its contig is one of the file's under another spelling.
    OSError
        If a file cannot be opened or read.
    """

    known = siz_chr if path_siz is None else _add_sizes(siz_chr, path_siz)
    mask = read_mask(path, known)

    if not mask.intervals:
        return None, None

    # Skipping such a row would leave its region unmasked without a word.
    respelled = [
        f"'{chrom}' is '{name}' there"
        for chrom in mask.intervals
        if chrom not in siz_chr
        and (name := _find_respelled(chrom, siz_chr)) is not None
        and siz_chr[name] == known[chrom]
    ]

    if respelled:
        raise InputError(
            f"mask '{path}' names contigs of the alignment file with another "
            f"spelling: {', '.join(respelled)}, and has the same length. Spell "
            "the names in the mask as in the alignment file.",
        )

    own = {
        chrom: intervals
        for chrom, intervals in mask.intervals.items()
        if chrom in siz_chr
    }

    return Mask(own), MaskStatus(digest_mask(mask), mode)


def clip_fragment(
    fragment: tuple[str, int, int, int],
    mask: Mask,
    tally: MaskTally | None = None,
) -> list[Piece]:
    """
    Cut a fragment into the pieces that lie outside a mask.

    Parameters
    ----------
    fragment : tuple[str, int, int, int]
        Contig, start, end, and fragment length.
    mask : Mask
        Excluded regions.
    tally : MaskTally | None
        Optional counts, which gain the fragment if the mask touches it.

    Returns
    -------
    pieces : list[Piece]
        Pieces from left to right, each with the fragment's own length. A
        fragment that the mask does not touch is one piece, and a fragment
        wholly inside the mask has none.
    """

    chrom, start, end, length = fragment
    starts, ends = mask.intervals.get(chrom, ([], []))
    first = bisect_right(ends, start)
    last = bisect_left(starts, end)

    pieces: list[Piece] = []
    end_prev = None
    position = start

    for idx in range(first, last):
        if starts[idx] > position:
            pieces.append((chrom, position, starts[idx], length, end_prev))
            end_prev = starts[idx]

        position = ends[idx]

    if position < end:
        pieces.append((chrom, position, end, length, end_prev))

    if tally is not None and first < last:
        tally.add_fragment(chrom, starts[first:last], not pieces)

    return pieces


def trim_shared_bins(
    pieces: Iterable[Piece],
    siz_bin: int,
) -> Iterator[Piece]:
    """
    Leave each bin that two pieces of one fragment share to the first of them.

    Parameters
    ----------
    pieces : Iterable[Piece]
        Pieces, with each fragment's own from left to right.
    siz_bin : int
        Positive bin width in base pairs.

    Yields
    ------
    chrom, start, end, length, end_prev : Piece
        The piece from the first bin that the fragment has not yet touched. A
        piece with no such bin is left out; a fragment's first piece never is.
    """

    for piece in pieces:
        chrom, start, end, length, end_prev = piece

        if end_prev is not None:
            start = max(start, ((end_prev - 1) // siz_bin + 1) * siz_bin)
            if start >= end:
                continue

        yield chrom, start, end, length, end_prev


def list_zone(
    mask: Mask,
    siz_chr: Mapping[str, int],
    siz_bin: int | None,
) -> list[tuple[str, int, int, str]]:
    """
    List a mask's regions and the bins that it covers only in part.

    Parameters
    ----------
    mask : Mask
        Excluded regions.
    siz_chr : Mapping[str, int]
        Contig lengths, which end each contig's last bin.
    siz_bin : int | None
        Bin width in base pairs, or None for an output without bins.

    Returns
    -------
    rows : list[tuple[str, int, int, str]]
        Contig, start, end, and 'masked' for a region or 'partial' for a bin,
        in coordinate order. A bin is listed once, however many regions are in
        it.
    """

    rows = {(*interval, "masked") for interval in mask.iter_intervals()}

    if siz_bin is not None:
        for chrom, start, end in mask.iter_intervals():
            for idx in (start // siz_bin, (end - 1) // siz_bin):
                bin_start = idx * siz_bin
                bin_end = min(bin_start + siz_bin, siz_chr[chrom])

                # Merged regions never abut, so a full bin is in one region.
                if start > bin_start or end < bin_end:
                    rows.add((chrom, bin_start, bin_end, "partial"))

    return sorted(rows, key=lambda row: (sort_chrom(row[0]), *row[1:]))


def list_byproducts(output: str) -> tuple[str, str]:
    """
    Return the paths of an output's affected zone and fragment tally.
    """

    return f"{output}{EXT_ZONE}", f"{output}{EXT_TALLY}"


def write_byproducts(
    output: str,
    mask: Mask,
    status: MaskStatus,
    tally: MaskTally,
    siz_chr: Mapping[str, int],
    siz_bin: int | None,
) -> None:
    """
    Write what a mask did to an output, beside it and under its full name.

    Parameters
    ----------
    output : str
        Path of the output, which is already written.
    mask : Mask
        Excluded regions.
    status : MaskStatus
        Mask status of the output.
    tally : MaskTally
        Fragments that the mask removed or clipped.
    siz_chr : Mapping[str, int]
        Contig lengths.
    siz_bin : int | None
        Bin width in base pairs, or None for an output without bins.

    Raises
    ------
    OSError
        If a file cannot be written.
    """

    path_zone, path_tally = list_byproducts(output)

    with open_out(path_zone) as handle:
        handle.write(status.format_line())

        for chrom, start, end, name in list_zone(mask, siz_chr, siz_bin):
            handle.write(f"{chrom}\t{start}\t{end}\t{name}\n")

    # A table takes no '#' line, so each row states the mask.
    write_tsv(
        path_tally,
        HEADER_TALLY,
        [(*row, *status) for row in tally.list_rows(mask)],
    )


def remove_byproducts(
    output: str,
    status: MaskStatus | None,
    written: Collection[str],
) -> None:
    """
    Remove what an earlier, masked run left beside an output now replaced.

    A file is removed only if this module wrote it: a zone that starts with a
    status line, or a tally with its header. Any other file stays, and a note
    on standard error names it.

    Parameters
    ----------
    output : str
        Path of the output, which is already written.
    status : MaskStatus | None
        Mask status of the output, or None for an unmasked one.
    written : Collection[str]
        Paths of the files that this run wrote, which stay: its by-products,
        and any output that has the name of a by-product of another.

    Raises
    ------
    OSError
        If a file cannot be removed.
    """

    path_zone, path_tally = list_byproducts(output)
    header = "\t".join(HEADER_TALLY) + "\n"

    for path in (path_zone, path_tally):
        if not os.path.lexists(path):
            continue

        if os.path.exists(path) and any(
            os.path.samefile(path, path_new) for path_new in written
        ):
            continue

        try:
            if path == path_zone:
                is_ours = read_status(path) is not None
            else:
                is_ours = read_first_line(path) == header
        except (InputError, OSError):
            is_ours = False

        if is_ours:
            os.unlink(path)
        else:
            print(
                f"Note: '{path}' was left in place; it has the name of a "
                f"by-product of '{output}', which is now "
                f"{'unmasked' if status is None else 'masked'}, but was not "
                "written by 'compute_signal'.",
                file=sys.stderr,
            )


def check_mask_paths(path: str, path_siz: str | None = None) -> None:
    """
    Check that a mask, and the sizes file beside it, are files.

    Parameters
    ----------
    path : str
        Path from '--fil_mask'.
    path_siz : str | None
        Path from '--chr_siz', or None if it is not in use.

    Raises
    ------
    InputError
        If the mask is standard input, a folder, a device, or a pipe.
    OSError
        If either file is missing.
    """

    if path == "-":
        raise InputError(
            "'--fil_mask -' is not supported; provide a BED path.",
        )

    # A folder, a device, or a pipe exists, so 'check_exists' would call it
    # missing.
    if os.path.exists(path) and not os.path.isfile(path):
        kind = "folder" if os.path.isdir(path) else "device or a pipe"

        raise InputError(
            f"Mask file is a {kind}, not a file: {path}; provide a BED path.",
        )

    check_exists(path, kind="file", label="Mask file")

    if path_siz is not None:
        check_exists(path_siz, kind="file", label="chr.sizes file")


def check_outputs_spare_mask(
    path_mask: str,
    outputs: Mapping[str, str | None],
    path_siz: str | None = None,
) -> None:
    """
    Refuse an output that would replace the mask or its sizes file.

    Parameters
    ----------
    path_mask : str
        Path of the mask, which must exist.
    outputs : Mapping[str, str | None]
        What to call each output in an error, and its path, or None if it is
        not in use.
    path_siz : str | None
        Path of the chromosome sizes file, which must exist, or None if it is
        not in use.

    Raises
    ------
    InputError
        If an output is the mask or the sizes file, by any path or link.
    """

    for label, path in outputs.items():
        if path is None or not os.path.exists(path):
            continue

        if os.path.samefile(path, path_mask):
            raise InputError(
                f"{label} names the mask itself, '{path_mask}', which the run "
                "would replace; choose another path.",
            )

        if path_siz is not None and os.path.samefile(path, path_siz):
            raise InputError(
                f"{label} names the '--chr_siz' file, '{path_siz}', which the "
                "run would replace; choose another path.",
            )


@run_cli
def main(argv: list[str] | None = None) -> int:
    """
    Check that the files named as arguments share one mask status.

    Parameters
    ----------
    argv : list[str] | None
        File paths. The process arguments are used by default.

    Returns
    -------
    status : int
        Zero if they do, or 2, through '@run_cli', if they do not or if one
        cannot be read.
    """

    check_same_mask(sys.argv[1:] if argv is None else argv)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
