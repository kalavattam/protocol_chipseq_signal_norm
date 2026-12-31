#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: utils_frg.py
#
# Copyright 2024-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-4- and GPT-5-series models; most recent:
#   GPT-5.6);
# - Anthropic Claude Code (Opus 5, Fable 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


"""
Read sequenced fragments from BAM and CRAM files, and count them.

Every track, count, and length of fragments comes from the iterators here, so
that all of them describe the same fragments.

Notes
-----
Run as a module, this file prints the number of fragments in one file and their
mean length, or checks that a mask fits several files.
'calculate_scaling_factor.sh' uses it so, and it is no command of its own.
"""

from __future__ import annotations

import os
import sys
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from functools import partial

import pysam

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_cli import run_cli
from protocol_chipseq_signal_norm.utilities.utils_format import format_value
from protocol_chipseq_signal_norm.utilities.utils_mask import (
    Mask,
    MaskStatus,
    MaskTally,
    Piece,
    clip_fragment,
    load_mask,
)

assert sys.version_info >= (3, 11), "Python >= 3.11 required."

# Split a file into this many windows per worker, so that no worker waits long
# for another, and into none shorter than this, which would only cost time.
N_WIN_WORKER = 4
MIN_SIZ_WIN = 100_000


@dataclass
class FrgCounts:
    """
    Hold what one pass over the alignments counts besides making its output.

    Parameters
    ----------
    n_frg : int
        Fragments ('N').
    n_ovlp : int
        Bins that the fragments touch in total ('L').
    tally : MaskTally
        Fragments that a mask removes or clips, which stays empty without one.
    """

    n_frg: int = 0
    n_ovlp: int = 0
    tally: MaskTally = field(default_factory=MaskTally)

    def add_counts(self, other: FrgCounts) -> None:
        """
        Add the counts of another task, which read other fragments.
        """

        self.n_frg += other.n_frg
        self.n_ovlp += other.n_ovlp
        self.tally.add_tally(other.tally)


def _read_siz_chr(alignment_file: pysam.AlignmentFile) -> dict[str, int]:
    """
    Read the usable chromosome sizes from the header of an open file.
    """

    return {
        chrom: size
        for chrom, size in zip(
            alignment_file.references,
            alignment_file.lengths,
            strict=True,
        )
        if size is not None and size > 0
    }


def get_siz_chr(
    fil_aln: str,
    ref_fa: str | None = None,
) -> dict[str, int]:
    """
    Read chromosome sizes from a BAM or CRAM header.
    """

    kwargs = {}

    if ref_fa is not None:
        kwargs["reference_filename"] = ref_fa

    # The names are decoded when they are read, not when the file is opened.
    try:
        with pysam.AlignmentFile(fil_aln, "rb", **kwargs) as alignment_file:
            return _read_siz_chr(alignment_file)
    except ValueError as error:
        raise InputError(str(error)) from error


def resolve_siz_chr(siz_chr_hdr: dict[str, int]) -> dict[str, int]:
    """
    Return chromosome sizes from a BAM/CRAM header, rejecting an empty set.
    """

    if not siz_chr_hdr:
        raise InputError(
            "Chromosome sizes are required to trim bedGraph bins. Provide a "
            "BAM/CRAM whose header carries usable sequence lengths ('LN' "
            "tags).",
        )

    return dict(siz_chr_hdr)


def check_idx_aln(
    fil_aln: str,
    ref_fa: str | None,
) -> None:
    """
    Validate prerequisites for indexed signal engines.

    Parameters
    ----------
    fil_aln : str
        BAM or CRAM path that must have a corresponding index.
    ref_fa : str | None
        Reference FASTA required for indexed CRAM access.

    Raises
    ------
    InputError
        If the index or required CRAM reference is absent.
    ValueError
        If the path is '-'.
    """

    if fil_aln == "-":
        raise ValueError(
            "Indexed signal engines require a named BAM or CRAM path.",
        )

    if fil_aln.lower().endswith(".cram") and ref_fa is None:
        raise InputError(
            "Indexed CRAM signal engines require '--ref_fa' so every worker "
            "can open the CRAM deterministically.",
        )

    kwargs = {}

    if ref_fa is not None:
        kwargs["reference_filename"] = ref_fa

    with pysam.AlignmentFile(fil_aln, "rb", **kwargs) as alignment_file:
        if not alignment_file.has_index():
            raise InputError(
                "Indexed signal engines require an alignment index (.bai for "
                "BAM or .crai for CRAM).",
            )


def has_idx_aln(
    fil_aln: str,
    ref_fa: str | None = None,
) -> bool:
    """
    Return True when an alignment can be accessed through coordinate indexes.
    """

    kwargs = {}

    if ref_fa is not None:
        kwargs["reference_filename"] = ref_fa

    try:
        with pysam.AlignmentFile(
            fil_aln,
            "rb",
            **kwargs,
        ) as alignment_file:
            return bool(alignment_file.has_index())
    except (OSError, ValueError):
        return False


def select_flags(
    allow_sec: bool,
    allow_supp: bool,
    allow_dup: bool,
    allow_qcfail: bool,
    aln_typ: str | None,
) -> tuple[int, int]:
    """
    Turn the choice of alignment classes into one test of a read's FLAG.

    Parameters
    ----------
    allow_sec, allow_supp, allow_dup, allow_qcfail : bool
        Whether to retain secondary, supplementary, duplicate, and QC-fail
        records.
    aln_typ : str | None
        'pe' to retain only paired-end records, 'se' to retain only single-end
        records, or None to retain both.

    Returns
    -------
    bits, wanted : tuple[int, int]
        The FLAG bits to look at and the value they must have, so that a read
        is retained when 'flag & bits == wanted'. An unaligned read never is.

    Raises
    ------
    ValueError
        If the layout is not 'pe', 'se', or None.
    """

    if aln_typ not in ("pe", "se", None):
        raise ValueError(f"Layout must be 'pe', 'se', or None: {aln_typ!r}.")

    bits = pysam.FUNMAP

    for allowed, bit in (
        (allow_sec, pysam.FSECONDARY),
        (allow_supp, pysam.FSUPPLEMENTARY),
        (allow_dup, pysam.FDUP),
        (allow_qcfail, pysam.FQCFAIL),
        (aln_typ is None, pysam.FPAIRED),
    ):
        if not allowed:
            bits |= bit

    # Pysam's FLAG names are enum members, which are slow to compare per read.
    return int(bits), int(pysam.FPAIRED) if aln_typ == "pe" else 0


def read_to_frg(
    read: pysam.AlignedSegment,
    get_reference_name: Callable[[int], str],
    siz_chr: dict[str, int],
    usr_frg: int | None = None,
) -> tuple[str, int, int, int] | None:
    """
    Convert one accepted alignment record to a processed fragment interval.

    Parameters
    ----------
    read : pysam.AlignedSegment
        Accepted alignment record.
    get_reference_name : Callable[[int], str]
        Resolver for numeric reference identifiers.
    siz_chr : dict[str, int]
        Maximum coordinate for each accepted chromosome.
    usr_frg : int | None
        Optional fragment length used to extend alignments.

    Returns
    -------
    fragment : tuple[str, int, int, int] | None
        Chromosome, clipped start, clipped end, and fragment length, or 'None'
        when the alignment does not produce an interval.

    Raises
    ------
    InputError
        If the header has no usable length for the read's chromosome.
    ValueError
        If the extension length is not positive.
    """

    chrom = get_reference_name(read.reference_id)
    chrom_len = siz_chr.get(chrom)
    if chrom_len is None:
        raise InputError(
            f"Chromosome {chrom!r} is missing from the alignment header's "
            "usable sequence lengths; fix the header before rerunning.",
        )

    if read.is_paired:
        # One fragment is emitted per proper pair, from its leftmost mate. Half
        # of the paired-end records are the other mate, which TLEN tells.
        frg_len = read.template_length

        if (
            frg_len <= 0
            or not read.is_proper_pair
            or read.reference_id != read.next_reference_id
        ):
            return None

        if usr_frg is not None:
            if usr_frg <= 0:
                raise ValueError(
                    "usr_frg must be > 0 for paired-end extension.",
                )

            frg_len = usr_frg

        frg_start = read.reference_start
        frg_end = frg_start + frg_len
    else:
        frg_len = (
            usr_frg if usr_frg is not None else read.query_alignment_length
        )

        if usr_frg is not None and frg_len <= 0:
            raise ValueError("usr_frg must be > 0 for single-end extension.")

        if usr_frg is None and frg_len <= 0:
            return None

        if read.is_reverse:
            frg_end = (
                read.reference_end
                if read.reference_end is not None
                else read.reference_start
            )
            frg_start = frg_end - frg_len
        else:
            frg_start = read.reference_start
            frg_end = frg_start + frg_len

    if frg_start < 0:
        frg_start = 0

    if frg_end > chrom_len:
        frg_end = chrom_len

    if frg_end <= frg_start:
        return None

    return chrom, frg_start, frg_end, frg_len


def _iter_pieces(
    alignment_file: pysam.AlignmentFile,
    reads: Iterable[pysam.AlignedSegment],
    flags: tuple[int, int],
    siz_chr: dict[str, int],
    usr_frg: int | None,
    span: tuple[int, int] | None,
    mask: Mask | None,
    tally: MaskTally | None,
) -> Iterator[Piece]:
    """
    Turn reads into fragments, or into the pieces of them outside a mask.

    Parameters
    ----------
    alignment_file : pysam.AlignmentFile
        Open file that the reads come from.
    reads : Iterable[pysam.AlignedSegment]
        Reads to convert.
    flags : tuple[int, int]
        FLAG test from 'select_flags'.
    siz_chr : dict[str, int]
        Maximum coordinate for each accepted chromosome.
    usr_frg : int | None
        Optional fragment length used to extend alignments.
    span : tuple[int, int] | None
        Half-open bounds that a read must start in, or None for no bounds.
    mask : Mask | None
        Optional regions to clip each fragment to the outside of.
    tally : MaskTally | None
        Optional counts of the fragments that the mask removes or clips.

    Yields
    ------
    piece : Piece
        Chromosome, start, end, fragment length, and the end of the fragment's
        piece before this one. Without a mask, each fragment is one piece.
    """

    bits, wanted = flags
    get_reference_name = alignment_file.references.__getitem__

    for read in reads:
        if read.flag & bits != wanted or read.reference_id < 0:
            continue

        # Partition by read anchor, not computed fragment start. This prevents
        # double-counting while preserving reverse-strand single-end fragments
        # that extend left of a window.
        if span is not None and not (
            span[0] <= read.reference_start < span[1]
        ):
            continue

        fragment = read_to_frg(read, get_reference_name, siz_chr, usr_frg)

        if fragment is None:
            continue

        if mask is None:
            yield (*fragment, None)
        else:
            yield from clip_fragment(fragment, mask, tally)


def iter_aln_frg(
    fil_aln: str,
    siz_chr: dict[str, int] | None = None,
    usr_frg: int | None = None,
    ref_fa: str | None = None,
    allow_sec: bool = True,
    allow_supp: bool = False,
    allow_dup: bool = True,
    allow_qcfail: bool = True,
    aln_typ: str | None = None,
    mask: Mask | None = None,
    tally: MaskTally | None = None,
) -> Iterator[Piece]:
    """
    Stream processed fragment intervals from a BAM or CRAM file.

    Parameters
    ----------
    fil_aln : str
        BAM or CRAM input path, or '-' for standard input.
    siz_chr : dict[str, int] | None
        Maximum coordinate for each accepted chromosome. None takes them from
        the header of the file, which opens it only once.
    usr_frg : int | None
        Optional fragment length used to extend alignments.
    ref_fa : str | None
        Reference FASTA used for CRAM decoding.
    allow_sec, allow_supp, allow_dup, allow_qcfail : bool
        Whether to retain secondary, supplementary, duplicate, and QC-fail
        records.
    aln_typ : str | None
        'pe' or 'se' to retain one layout, or None to retain both.
    mask : Mask | None
        Optional regions to clip each fragment to the outside of.
    tally : MaskTally | None
        Optional counts of the fragments that the mask removes or clips.

    Yields
    ------
    piece : Piece
        Chromosome, start, end, fragment length, and the end of the fragment's
        piece before this one. Without a mask, each fragment is one piece.

    Raises
    ------
    InputError
        If the sizes are taken from a header that has none.
    """

    flags = select_flags(
        allow_sec,
        allow_supp,
        allow_dup,
        allow_qcfail,
        aln_typ,
    )
    kwargs = {}

    if ref_fa is not None:
        kwargs["reference_filename"] = ref_fa

    with pysam.AlignmentFile(fil_aln, "rb", **kwargs) as alignment_file:
        if siz_chr is None:
            siz_chr = resolve_siz_chr(_read_siz_chr(alignment_file))

        yield from _iter_pieces(
            alignment_file,
            alignment_file.fetch(until_eof=True),
            flags,
            siz_chr,
            usr_frg,
            None,
            mask,
            tally,
        )


def iter_idx_frg(
    fil_aln: str,
    chrom: str,
    siz_chr: dict[str, int],
    usr_frg: int | None = None,
    ref_fa: str | None = None,
    start: int | None = None,
    end: int | None = None,
    allow_sec: bool = True,
    allow_supp: bool = False,
    allow_dup: bool = True,
    allow_qcfail: bool = True,
    aln_typ: str | None = None,
    mask: Mask | None = None,
    tally: MaskTally | None = None,
) -> Iterator[Piece]:
    """
    Stream processed fragments from one indexed chromosome or window fetch.

    Parameters
    ----------
    fil_aln : str
        Indexed BAM or CRAM input path.
    chrom : str
        Chromosome to fetch.
    siz_chr : dict[str, int]
        Maximum coordinate for each accepted chromosome.
    usr_frg : int | None
        Optional fragment length used to extend alignments.
    ref_fa : str | None
        Reference FASTA used for CRAM decoding.
    start, end : int | None
        Optional half-open fetch bounds.
    allow_sec, allow_supp, allow_dup, allow_qcfail : bool
        Whether to retain secondary, supplementary, duplicate, and QC-fail
        records.
    aln_typ : str | None
        'pe' or 'se' to retain one layout, or None to retain both.
    mask : Mask | None
        Optional regions to clip each fragment to the outside of. All of a
        fragment's pieces come from the fetch that holds its read anchor.
    tally : MaskTally | None
        Optional counts of the fragments that the mask removes or clips.

    Yields
    ------
    piece : Piece
        Chromosome, start, end, fragment length, and the end of the fragment's
        piece before this one. Without a mask, each fragment is one piece.
    """

    flags = select_flags(
        allow_sec,
        allow_supp,
        allow_dup,
        allow_qcfail,
        aln_typ,
    )
    kwargs = {}

    if ref_fa is not None:
        kwargs["reference_filename"] = ref_fa

    with pysam.AlignmentFile(fil_aln, "rb", **kwargs) as alignment_file:
        yield from _iter_pieces(
            alignment_file,
            alignment_file.fetch(chrom, start, end),
            flags,
            siz_chr,
            usr_frg,
            None if start is None or end is None else (start, end),
            mask,
            tally,
        )


def count_pieces(
    pieces: Iterable[Piece],
    siz_bin: int,
    counts: FrgCounts,
) -> Iterator[Piece]:
    """
    Count fragments ('N') and the bins they span in total ('L') on the way by.

    Parameters
    ----------
    pieces : Iterable[Piece]
        Processed fragments, or their pieces under a mask, as '(chrom, start,
        end, length, end_prev)', from 'iter_aln_frg' or 'iter_idx_frg'.
    siz_bin : int
        Bin size in base pairs.
    counts : FrgCounts
        Counts that gain 'N' and 'L' once the last piece has been taken.

    Yields
    ------
    piece : Piece
        Each piece, unchanged.

    Notes
    -----
    - 'L' counts a fragment once per bin it touches.
      + That is deliberately not what the signal accumulation does: the
        accumulators add base-pair overlap, so an unadjusted track sums to
        total base pairs rather than to total fragment-bin overlaps, while a
        fragment-length-normalized track sums to 'N'.
      + Both are measures of span, but only the bin count makes 'k = L / N'
        come out in bins, which is the unit 'compute_pseudo' needs for a
        pseudocount added to per-bin coverage.
    - The output is made from the pieces that pass through here, so 'N' is the
      denominator a '--method norm' run divides by, and both numbers describe
      the same population of read alignments.
    - Fragments with a nonpositive span raise neither count.
    - The carried length field is ignored; both counts come from the start and
      end coordinates, and from which pieces belong to one fragment.
    - Under a mask, a fragment cut into pieces is still one fragment in 'N' and
      touches a bin once in 'L', even when two of its pieces share that bin.
    - A half-open fragment '[start, end)' touches bins
      'start // siz_bin' through '(end - 1) // siz_bin' inclusive.
    """

    n_frg = 0
    n_ovlp = 0

    for piece in pieces:
        _chrom, start, end, _length, end_prev = piece

        if end > start:
            bin_first = start // siz_bin
            n_ovlp += (end - 1) // siz_bin - bin_first + 1

            if end_prev is None:
                n_frg += 1
            elif (end_prev - 1) // siz_bin == bin_first:
                # The piece before this one has counted the bin they share.
                n_ovlp -= 1

        yield piece

    counts.n_frg += n_frg
    counts.n_ovlp += n_ovlp


def count_frgs_and_ovlps(
    fragments: Iterable[Piece],
    siz_bin: int,
) -> tuple[int, int]:
    """
    Return the 'N' and 'L' of fragments that no output is made from.

    Parameters
    ----------
    fragments : Iterable[Piece]
        Processed fragments, or their pieces under a mask.
    siz_bin : int
        Bin size in base pairs.

    Returns
    -------
    n_frg, n_ovlp : tuple[int, int]
        The number of fragments ('N') and the summed count of bins the
        fragments touch ('L'), as 'count_pieces' defines them.
    """

    counts = FrgCounts()

    for _piece in count_pieces(fragments, siz_bin, counts):
        pass

    return counts.n_frg, counts.n_ovlp


def _sum_frgs(pieces: Iterable[Piece]) -> tuple[int, int]:
    """
    Return the number of fragments and their summed length.
    """

    n_frg = 0
    len_sum = 0

    for _chrom, _start, _end, length, end_prev in pieces:
        if end_prev is None:
            n_frg += 1
            len_sum += length

    return n_frg, len_sum


def _sum_window(
    window: tuple[str, int, int],
    fil_aln: str,
    siz_chr: dict[str, int],
    ref_fa: str | None,
    aln_typ: str | None,
    mask: Mask | None,
) -> tuple[int, int]:
    """
    Return the number and summed length of the fragments of one window.
    """

    chrom, start, end = window

    return _sum_frgs(
        iter_idx_frg(
            fil_aln,
            chrom,
            siz_chr,
            ref_fa=ref_fa,
            start=start,
            end=end,
            allow_sec=False,
            allow_qcfail=False,
            aln_typ=aln_typ,
            mask=mask,
        ),
    )


def sum_frgs(
    fil_aln: str,
    ref_fa: str | None = None,
    aln_typ: str | None = None,
    threads: int = 1,
    mask: Mask | None = None,
) -> tuple[int, int]:
    """
    Read a file once for its number of fragments and their summed length.

    A fragment is an aligned single-end read, or a proper pair with a length
    above 0. A pair whose forward read starts exactly where its reverse read
    ends has a TLEN of 0 and is no fragment, although BWA-MEM can call it
    proper. Secondary, supplementary, and QC-fail records are left out.
    'compute_signal' leaves out only the supplementary ones; #79 decides
    whether both should make one choice.

    Under a mask, a fragment with any base outside it counts once and with its
    whole length, and a fragment wholly inside it is left out.

    Parameters
    ----------
    fil_aln : str
        BAM or CRAM input path, or '-' for standard input.
    ref_fa : str | None
        Reference FASTA used for CRAM decoding.
    aln_typ : str | None
        'pe' or 'se' to count one layout, or None to count both.
    threads : int
        Maximum number of worker processes. More than one needs a named file
        with an alignment index; otherwise, one process reads the input.
    mask : Mask | None
        Regions to leave out, on the contigs of this file.

    Returns
    -------
    n_frg, len_sum : tuple[int, int]
        The number of fragments and the sum of their lengths, which are the
        same for every number of threads.
    """

    # Standard input can be opened only once, so its index is not looked for.
    if threads > 1 and fil_aln != "-" and has_idx_aln(fil_aln, ref_fa):
        siz_chr = resolve_siz_chr(get_siz_chr(fil_aln, ref_fa))
        workers = min(threads, os.cpu_count() or 1)
        siz_win = max(
            sum(siz_chr.values()) // (workers * N_WIN_WORKER),
            MIN_SIZ_WIN,
        )
        windows = [
            (chrom, start, min(start + siz_win, size))
            for chrom, size in siz_chr.items()
            for start in range(0, size, siz_win)
        ]
        sum_window = partial(
            _sum_window,
            fil_aln=fil_aln,
            siz_chr=siz_chr,
            ref_fa=ref_fa,
            aln_typ=aln_typ,
            mask=mask,
        )

        with ProcessPoolExecutor(min(workers, len(windows))) as executor:
            parts = list(executor.map(sum_window, windows))

        return sum(n for n, _ in parts), sum(total for _, total in parts)

    return _sum_frgs(
        iter_aln_frg(
            fil_aln,
            ref_fa=ref_fa,
            allow_sec=False,
            allow_qcfail=False,
            aln_typ=aln_typ,
            mask=mask,
        ),
    )


def _load_mask_aln(
    fil_aln: str,
    ref_fa: str,
    fil_mask: str = "",
    mode_mask: str = "",
    chr_siz: str = "",
) -> tuple[Mask | None, MaskStatus | None]:
    """
    Read a mask for one alignment file, and name the file if it does not fit.

    Parameters
    ----------
    fil_aln : str
        BAM or CRAM input path.
    ref_fa, fil_mask, mode_mask, chr_siz : str
        Values of the options of these names, or '' for one that is not given.

    Returns
    -------
    mask, status : tuple[Mask | None, MaskStatus | None]
        As 'load_mask' returns them, or None for both without a mask.

    Raises
    ------
    InputError
        If the alignment file or the mask cannot be read, or if they do not fit
        each other.
    """

    if not fil_mask:
        return None, None

    try:
        return load_mask(
            fil_mask,
            mode_mask,
            get_siz_chr(fil_aln, ref_fa or None),
            chr_siz or None,
        )
    except (OSError, ValueError) as error:
        raise InputError(f"For '{fil_aln}': {error}") from error


@run_cli
def main(argv: list[str] | None = None) -> int:
    """
    Print the number of fragments in a file and their mean length.

    Parameters
    ----------
    argv : list[str] | None
        The alignment file, its layout ('pe' or 'se'), the number of threads,
        and then as many of these as are needed: the reference FASTA for CRAM
        input, the mask, its mode, and the chromosome sizes file, with an empty
        string for one that is not given. The process arguments are used by
        default.

        With '--check_mask' first, the reference FASTA, the mask, its mode, the
        chromosome sizes file, and one or more alignment files. Only their
        headers are read.

    Returns
    -------
    status : int
        Zero after printing both values with a tab between them, followed by
        the digest and the mode under a mask that has rows. Without fragments,
        the mean length is 'NA'. '--check_mask' prints nothing. The status is
        2, through '@run_cli', if a file cannot be read or if the mask does not
        fit an alignment file.
    """

    args = sys.argv[1:] if argv is None else argv

    if args[0] == "--check_mask":
        settings, files = args[1:5], args[5:]

        for fil_aln in files:
            _load_mask_aln(fil_aln, *settings)

        return 0

    fil_aln, aln_typ, threads, *settings = args
    n_threads = int(threads)
    ref_fa = settings[0] if settings else ""

    mask, status = _load_mask_aln(fil_aln, ref_fa, *settings[1:])

    # Pysam raises a plain 'ValueError' for a file that holds no alignments.
    try:
        n_frg, len_sum = sum_frgs(
            fil_aln,
            ref_fa=ref_fa or None,
            aln_typ=aln_typ,
            threads=n_threads,
            mask=mask,
        )
    except (OSError, ValueError) as error:
        raise InputError(f"Cannot read '{fil_aln}': {error}") from error

    len_avg = format_value(len_sum / n_frg) if n_frg else "NA"
    print(n_frg, len_avg, *(status or ()), sep="\t")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
