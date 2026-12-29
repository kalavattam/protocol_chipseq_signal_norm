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
Read a mask of excluded regions, clip fragments to it, and record its use.

Notes
-----
A mask is the union of the rows of a BED file, in 0-based, half-open
coordinates. Clipping keeps the pieces of a fragment that lie outside the mask,
and every piece carries the fragment's own length. A piece also carries the end
of the piece before it, so a counter can tell one fragment's pieces from
another fragment.
"""

from __future__ import annotations

import hashlib
import os
import re
import sys
from bisect import bisect_left, bisect_right
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass, field
from itertools import pairwise

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_chrom import sort_chrom
from protocol_chipseq_signal_norm.utilities.utils_io import (
    check_data_line,
    load_tsv,
    open_in,
    open_out,
    write_tsv,
)

assert sys.version_info >= (3, 11), "Python >= 3.11 required."

# Name the ways a mask can be applied; the first is the default.
MODE_MASK_CHOICES = ("clip",)

# Name what is added to an output's base name for each of the mask's records,
# and for the two count reports that a track and its records sit beside.
EXT_SIDECAR = ".mask.tsv"
EXT_TALLY = ".mask_frg.tsv"
EXT_ZONE = ".mask_zone.bed"
EXTS_REPORT = (".n_frg.txt", ".n_ovlp.txt")

HEADER_SIDECAR = ("sha256", "mode")
HEADER_TALLY = ("chrom", "start", "end", "n_removed", "n_clipped")

# Match a coordinate: ASCII digits only, and too few to overflow 64 bits.
RE_COORD = re.compile(r"[0-9]{1,18}")

# A piece is a contig, start, end, the whole fragment's length, and the end of
# the same fragment's piece before it, or None for its first or only piece.
Piece = tuple[str, int, int, int, int | None]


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


def _parse_row(
    line: str,
    where: str,
    siz_chr: Mapping[str, int],
) -> tuple[str, int, int]:
    """
    Parse one data row of a mask and check it against the contigs.

    Parameters
    ----------
    line : str
        Data line without its newline.
    where : str
        The line's number and file, which begin an error.
    siz_chr : Mapping[str, int]
        Length of each contig that the run uses.

    Returns
    -------
    chrom, start, end : tuple[str, int, int]
        The row's interval.

    Raises
    ------
    InputError
        If the row has fewer than three fields, a coordinate that is not a
        whole number of 0 or more, an empty or reversed interval, a contig that
        the run does not use, or an end past its contig's.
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

    if chrom not in siz_chr:
        message = f"{where} is on contig '{chrom}', which the run does not use"

        for name in (chrom.removeprefix("chr"), f"chr{chrom}"):
            if name in siz_chr:
                raise InputError(f"{message}; it uses '{name}'.")

        raise InputError(f"{message}.")

    if end > siz_chr[chrom]:
        raise InputError(
            f"{where} ends at {end}, past the end of '{chrom}' "
            f"({siz_chr[chrom]} bp).",
        )

    return chrom, start, end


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


def read_mask(path: str, siz_chr: Mapping[str, int]) -> Mask:
    """
    Read a BED file of excluded regions as the union of its rows.

    Parameters
    ----------
    path : str
        BED path, read through 'open_in', so a '.gz' suffix is detected. Its
        coordinates are 0-based and half-open, and columns past the third are
        not read. Each line goes through 'check_data_line', which skips a '#',
        'track', or 'browser' line.
    siz_chr : Mapping[str, int]
        Length of each contig that the run uses.

    Returns
    -------
    mask : Mask
        Sorted, merged intervals. A file without rows gives an empty mask.

    Raises
    ------
    InputError
        If any line is refused by 'check_data_line' or is not a valid interval
        on a contig in 'siz_chr'. The message names every such line. Also if
        the file is not UTF-8 text.
    OSError
        If the file cannot be opened or read.
    """

    rows = []
    problems = []

    with open_in(path) as handle:
        for number, line in enumerate(handle, start=1):
            try:
                if check_data_line(line, number, path):
                    where = f"line {number} in '{path}'"
                    rows.append(_parse_row(line.rstrip("\n"), where, siz_chr))
            except InputError as error:
                problems.append(str(error))

    if problems:
        raise InputError(" ".join(problems))

    return Mask(_merge_intervals(rows))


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


def write_zone(
    path: str,
    mask: Mask,
    siz_chr: Mapping[str, int],
    siz_bin: int | None,
) -> None:
    """
    Write the rows of 'list_zone' as a four-column BED file.
    """

    with open_out(path) as handle:
        for chrom, start, end, name in list_zone(mask, siz_chr, siz_bin):
            handle.write(f"{chrom}\t{start}\t{end}\t{name}\n")


def write_tally(path: str, mask: Mask, tally: MaskTally) -> None:
    """
    Write the fragments removed and clipped, per interval and in all, as TSV.
    """

    write_tsv(path, HEADER_TALLY, tally.list_rows(mask))


def compute_sha256(path: str) -> str:
    """
    Return the SHA-256 digest of a file's bytes in hexadecimal.
    """

    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write_sidecar(path: str, sha256: str, mode: str) -> None:
    """
    Write the digest and mode of the mask that an output was made under.
    """

    write_tsv(path, HEADER_SIDECAR, [(sha256, mode)])


def read_sidecar(path: str) -> tuple[str, str]:
    """
    Read the digest and mode of the mask that an output was made under.

    Parameters
    ----------
    path : str
        Sidecar path.

    Returns
    -------
    sha256, mode : tuple[str, str]
        The mask file's digest and how the mask was applied.

    Raises
    ------
    InputError
        If the file is not a table with the sidecar's columns and one row.
    OSError
        If the file cannot be opened or read.
    """

    try:
        header, rows = load_tsv(path)
    except InputError as error:
        raise InputError(f"'{path}' is not a mask sidecar: {error}") from error

    if tuple(header) != HEADER_SIDECAR or len(rows) != 1:
        raise InputError(
            f"'{path}' is not a mask sidecar: it needs the columns "
            f"{' and '.join(HEADER_SIDECAR)}, and one row.",
        )

    return rows[0]["sha256"], rows[0]["mode"]


def derive_base(path: str) -> str:
    """
    Return the base name that a track, its reports, and its records share.

    Parameters
    ----------
    path : str
        Path of a track, BED output, or count report.

    Returns
    -------
    base : str
        The path without '.n_frg.txt' or '.n_ovlp.txt', or else without one
        '.gz' and then one extension.
    """

    for ext in EXTS_REPORT:
        if path.endswith(ext):
            return path.removesuffix(ext)

    stem = path[:-3] if path.lower().endswith(".gz") else path

    return os.path.splitext(stem)[0]


def check_outputs_spare_mask(
    path_mask: str,
    outputs: Mapping[str, str | None],
    records: Iterable[str],
) -> None:
    """
    Refuse an output that would replace the mask or one of its records.

    Parameters
    ----------
    path_mask : str
        Path of the mask, which must exist.
    outputs : Mapping[str, str | None]
        Each output option's spelling and its path, or None if not in use.
    records : Iterable[str]
        Paths of the records that the masked run writes.

    Raises
    ------
    InputError
        If an output or a record is the mask, by any path or link, or if an
        output has the path of a record.
    """

    records = list(records)
    named = [(f"'{flag}'", path) for flag, path in outputs.items() if path]
    derived = [(f"the mask record '{path}'", path) for path in records]

    for label, path in (*named, *derived):
        if os.path.exists(path) and os.path.samefile(path, path_mask):
            raise InputError(
                f"{label} names the mask itself, '{path_mask}', which the run "
                "would replace; choose another path.",
            )

    paths_real = {os.path.realpath(path) for path in records}

    for label, path in named:
        if os.path.realpath(path) in paths_real:
            raise InputError(
                f"{label} names a file that the mask's records use: "
                f"'{path}'; choose another path.",
            )


def check_reports_match(
    reports: Iterable[str],
    sha256: str,
    mode: str,
) -> None:
    """
    Refuse to add a masked output to reports made under anything else.

    Parameters
    ----------
    reports : Iterable[str]
        Paths where a count report may already exist.
    sha256 : str
        Digest of this run's mask.
    mode : str
        How this run applies the mask.

    Raises
    ------
    InputError
        If a report exists and has no sidecar with this digest and mode.
    """

    for path in reports:
        if not os.path.exists(path):
            continue

        path_sidecar = f"{derive_base(path)}{EXT_SIDECAR}"
        made_under = None

        if os.path.exists(path_sidecar):
            made_under = read_sidecar(path_sidecar)

        if made_under == (sha256, mode):
            continue

        raise InputError(
            f"'{path}' exists and was not made under this mask and mode, so "
            "it may count other fragments; move it, or choose another output "
            "path.",
        )
