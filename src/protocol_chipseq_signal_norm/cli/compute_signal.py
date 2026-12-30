#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: compute_signal.py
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
Calculate binned signal or fragment-coordinate output from BAM/CRAM input.

The CLI accepts input, reference, mask, and output paths, threading, the signal
method, bin and window sizes, the processing engine, fragment length, scaling,
reporting, and value formatting.

It writes bedGraph-like signal tracks, BED-like fragment-coordinate records, or
fragment ('--report_n_frg') and overlap ('--report_n_ovlp') counts with or
without a track.

When writing bedGraph output, each value is written in full, or to '--dp'
significant digits, spelled out and stripped of trailing zeros.

Examples
--------
python -m protocol_chipseq_signal_norm.cli.compute_signal \\
    --fil_in <file> --fil_out <file> [options]
python -m protocol_chipseq_signal_norm.cli.compute_signal \\
    --fil_in <file> --fil_out <file> --report_n_frg --report_n_ovlp [options]
python -m protocol_chipseq_signal_norm.cli.compute_signal \\
    --fil_in <file> --report_n_frg <file> --report_n_ovlp <file> [options]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import signal
import sys
import time
from collections import defaultdict
from collections.abc import Callable, Iterable, Iterator, Mapping
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout, suppress
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pysam

from protocol_chipseq_signal_norm.utilities.utils_check import (
    ALLOWED_OUTPUT_FORMATS,
    InputError,
    check_exists,
    check_writable,
    validate_comparison,
    validate_output_path,
)
from protocol_chipseq_signal_norm.utilities.utils_chrom import sort_chrom
from protocol_chipseq_signal_norm.utilities.utils_cli import (
    CapArgumentParser,
    add_help_cap,
    check_opts_apply,
    find_supplied,
    run_cli,
    warn_as_note,
)
from protocol_chipseq_signal_norm.utilities.utils_format import format_value
from protocol_chipseq_signal_norm.utilities.utils_io import open_out
from protocol_chipseq_signal_norm.utilities.utils_mask import (
    MODE_MASK_CHOICES,
    Mask,
    MaskStatus,
    MaskTally,
    Piece,
    check_outputs_spare_mask,
    clip_fragment,
    digest_mask,
    list_byproducts,
    read_mask,
    remove_byproducts,
    trim_shared_bins,
    write_byproducts,
)

with suppress(AttributeError, ValueError):
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)

assert sys.version_info >= (3, 11), "Python >= 3.11 required."

# TODO: In the performance pass, reassess a compiled core. Separately, assert
# emitted terminal-bin end coordinates never exceed chromosome size, which is a
# key property required by downstream bigWig converters.

# Map accepted '--method' values to canonical internal names.
# fmt: off
METHOD_CANON = {
    # Deposit base-pair overlap, in which a partly covered bin takes a share
    # proportional to that overlap. The column sums to total fragment length;
    # 'frag' and 'norm' below rescale this same deposition.
    "unadj": "unadj",

    # Normalize signal by fragment length.
    "frag": "frag",

    # Normalize signal by fragment length and depth. The canonical name
    # precedes its alias.
    "norm": "norm",
    "nc": "norm",

    # Deposit one whole count in every bin a fragment touches.
    "count": "count",

    # Close the whole count to counts per million.
    "cpm": "cpm",
}
# fmt: on
METHOD_CHOICES = tuple(METHOD_CANON.keys())

# Map each canonical method to how one fragment deposits into the bins it
# spans. Fractional methods add base-pair overlap, optionally divided by
# fragment length; whole-count methods add one per touched bin.
#
# The map is total over the canonical methods; a method added without a
# deposition rule rule raises here.
METHOD_DEPOSIT = {
    "unadj": "fractional",
    "frag": "fractional",
    "norm": "fractional",
    "count": "whole",
    "cpm": "whole",
}

ENGINE_CHOICES = ("chrom", "window")
ENGINE_STRAT = {
    "chrom": "idx_chrom",
    "window": "idx_win",
}
MODE_EXEC_CHOICES = ("map", "as_completed")
STRAT_BED_CHOICES = (
    "auto",
    "serial",
    "idx_chrom",
    "idx_win",
)
STRAT_WRITER_CHOICES = ("serial", "parallel_ordered")

# Stand in for a report path the user did not spell out, which is what a bare
# '--report_n_frg' or '--report_n_ovlp' supplies. A NUL byte cannot occur in a
# path, so the sentinel can never collide with one a user typed.
REPORT_DERIVE = "\x00derive"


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
            chroms = alignment_file.references
            sizes = alignment_file.lengths
    except ValueError as error:
        raise InputError(str(error)) from error

    return {
        chrom: size
        for chrom, size in zip(chroms, sizes, strict=True)
        if size is not None and size > 0
    }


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


def resolve_report_path(
    value: str | None,
    fil_out: str | None,
    label: str,
    flag: str,
) -> str | None:
    """
    Resolve a report path, deriving it from the output path when unspelled.

    Parameters
    ----------
    value : str | None
        Report path as parsed, 'REPORT_DERIVE' for a bare flag, or None.
    fil_out : str | None
        Validated output path or None in report-only mode.
    label : str
        Count label placed before '.txt', either 'n_frg' or 'n_ovlp'.
    flag : str
        Option spelling named in the error, e.g., '--report_n_frg'.

    Returns
    -------
    path_report : str | None
        Path to write, unchanged unless it was derived.

    Raises
    ------
    InputError
        If a bare flag is given without an output path to derive from.
    """

    if value != REPORT_DERIVE:
        return value

    if fil_out is None:
        raise InputError(
            f"'{flag}' was given without a path, so the report path is "
            f"derived from '--fil_out', but no '--fil_out' was given. Supply "
            f"a path to '{flag}' or an output path to '--fil_out'.",
        )

    # Strip one '.gz' and then one extension, matching how the wrappers derive
    # the same name, so a sample's counts sit beside its track either way.
    base = fil_out[:-3] if fil_out.lower().endswith(".gz") else fil_out

    return f"{os.path.splitext(base)[0]}.{label}.txt"


def start_profile(
    args: argparse.Namespace,
    fil_out: str,
    fmt_out: str,
) -> dict | None:
    """
    Initialize optional timing metadata for internal profiling.
    """

    if args.profile_json is None:
        return None

    return {
        "version": 1,
        "script": "compute_signal.py",
        "engine": args.engine,
        "mode_exec": args.mode_exec,
        "strat_bed": args.strat_bed,
        "strat_writer": args.strat_writer,
        "wrk_writer": args.wrk_writer,
        "threads": args.threads,
        "fil_in": args.fil_in,
        "ref_fa": args.ref_fa,
        "fil_out": fil_out,
        "fmt_out": fmt_out,
        "method": args.method,
        "siz_bin": args.siz_bin,
        "siz_win": args.siz_win,
        "phases_s": {},
        "tasks": [],
    }


def record_phase(profile: dict | None, name: str, start: float) -> None:
    """
    Record elapsed seconds for one named phase when profiling is active.
    """

    if profile is not None:
        profile["phases_s"][name] = time.perf_counter() - start


def write_profile(path: str | None, profile: dict | None) -> None:
    """
    Write optional profiling metadata as JSON.
    """

    if path is None or profile is None:
        return

    with open_out(path) as handle:
        json.dump(profile, handle, indent=2, sort_keys=True)
        handle.write("\n")


def count_result_bins(result: Any) -> int:
    """
    Count signal bins in worker results and merged sparse containers.

    Parameters
    ----------
    result : Any
        Tagged sparse signal result, optionally paired with the 'FrgCounts' of
        its task.

    Returns
    -------
    count : int
        Number of represented signal bins.
    """

    if isinstance(result, tuple) and result:
        if len(result) == 2 and isinstance(result[1], FrgCounts):
            return count_result_bins(result[0])

        tag = result[0]
        if tag in ("direct_sparse_np", "sparse_merged"):
            return sum(int(starts.size) for _, starts, _ in result[1])

    return len(result)


def est_result_bytes(result: Any) -> int:
    """
    Estimate NumPy-array payload bytes for a tagged sparse signal result.

    Parameters
    ----------
    result : Any
        Tagged sparse signal result.

    Returns
    -------
    byte_count : int
        Sum of owned NumPy array payload bytes.
    """

    if isinstance(result, tuple) and result:
        tag = result[0]
        if tag in ("direct_sparse_np", "sparse_merged"):
            return sum(
                int(starts.nbytes + values.nbytes)
                for _, starts, values in result[1]
            )

    return 0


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


def keep_read(
    read: pysam.AlignedSegment,
    allow_sec: bool = True,
    allow_supp: bool = False,
    allow_dup: bool = True,
) -> bool:
    """
    Return whether a read passes the shared alignment-filter policy.
    """

    if read.is_unmapped or read.reference_id < 0:
        return False

    if not allow_sec and read.is_secondary:
        return False

    if not allow_supp and read.is_supplementary:
        return False

    return not (not allow_dup and read.is_duplicate)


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

    # Handle paired-end alignments: one fragment is emitted per leftmost anchor
    # in a proper pair.
    is_leftmost_pe = (
        read.is_paired
        and read.is_proper_pair
        and read.reference_id == read.next_reference_id
        and read.template_length > 0
    )

    if is_leftmost_pe:
        start = read.reference_start
        tlen = read.template_length
        frg_len = usr_frg if usr_frg is not None else tlen

        if usr_frg is not None and frg_len <= 0:
            raise ValueError("usr_frg must be > 0 for paired-end extension.")

        frg_start = start
        frg_end = start + frg_len

    elif not read.is_paired:
        frg_len = (
            usr_frg if usr_frg is not None else read.query_alignment_length
        )

        if usr_frg is not None and frg_len <= 0:
            raise ValueError("usr_frg must be > 0 for single-end extension.")

        if usr_frg is None and frg_len <= 0:
            return None

        if read.is_reverse:
            ref_end = (
                read.reference_end
                if read.reference_end is not None
                else read.reference_start
            )
            frg_end = ref_end
            frg_start = frg_end - frg_len
        else:
            frg_start = read.reference_start
            frg_end = frg_start + frg_len
    else:
        return None

    if frg_start < 0:
        frg_start = 0

    if frg_end > chrom_len:
        frg_end = chrom_len

    if frg_end <= frg_start:
        return None

    return chrom, frg_start, frg_end, frg_len


def iter_aln_frg(
    fil_aln: str,
    siz_chr: dict[str, int],
    usr_frg: int | None = None,
    ref_fa: str | None = None,
    allow_sec: bool = True,
    allow_supp: bool = False,
    allow_dup: bool = True,
    mask: Mask | None = None,
    tally: MaskTally | None = None,
) -> Iterator[Piece]:
    """
    Stream processed fragment intervals from a BAM or CRAM file.

    Parameters
    ----------
    fil_aln : str
        BAM or CRAM input path.
    siz_chr : dict[str, int]
        Maximum coordinate for each accepted chromosome.
    usr_frg : int | None
        Optional fragment length used to extend alignments.
    ref_fa : str | None
        Reference FASTA used for CRAM decoding.
    allow_sec, allow_supp, allow_dup : bool
        Whether to retain secondary, supplementary, and duplicate records.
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

    kwargs = {}

    if ref_fa is not None:
        kwargs["reference_filename"] = ref_fa

    with pysam.AlignmentFile(fil_aln, "rb", **kwargs) as alignment_file:
        for read in alignment_file.fetch(until_eof=True):
            if not keep_read(
                read,
                allow_sec,
                allow_supp,
                allow_dup,
            ):
                continue

            fragment = read_to_frg(
                read,
                alignment_file.get_reference_name,
                siz_chr,
                usr_frg,
            )
            if fragment is None:
                continue

            if mask is None:
                yield (*fragment, None)
            else:
                yield from clip_fragment(fragment, mask, tally)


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
    allow_sec, allow_supp, allow_dup : bool
        Whether to retain secondary, supplementary, and duplicate records.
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

    kwargs = {}

    if ref_fa is not None:
        kwargs["reference_filename"] = ref_fa

    with pysam.AlignmentFile(fil_aln, "rb", **kwargs) as alignment_file:
        if start is None and end is None:
            reads = alignment_file.fetch(chrom)
        else:
            reads = alignment_file.fetch(chrom, start, end)

        for read in reads:
            if not keep_read(
                read,
                allow_sec,
                allow_supp,
                allow_dup,
            ):
                continue

            if (
                start is not None
                and end is not None
                and (
                    read.reference_start < start or read.reference_start >= end
                )
            ):
                # Partition by read anchor, not computed fragment start. This
                # prevents double-counting while preserving reverse-strand
                # single-end fragments that extend left of a window.
                continue

            fragment = read_to_frg(
                read,
                alignment_file.get_reference_name,
                siz_chr,
                usr_frg,
            )
            if fragment is None:
                continue

            if mask is None:
                yield (*fragment, None)
            else:
                yield from clip_fragment(fragment, mask, tally)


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


def collect_frg_arr(
    fragments: Iterator[Piece],
) -> tuple[dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]], int]:
    """
    Collect processed fragments into per-chromosome NumPy arrays.

    Each piece of a fragment is one array element, and the returned total
    counts each fragment once.
    """

    starts: dict[str, list[int]] = defaultdict(list)
    ends: dict[str, list[int]] = defaultdict(list)
    lengths: dict[str, list[int]] = defaultdict(list)
    n_frg = 0

    for chrom, frg_start, frg_end, frg_len, end_prev in fragments:
        starts[chrom].append(frg_start)
        ends[chrom].append(frg_end)
        lengths[chrom].append(frg_len)
        n_frg += end_prev is None

    arrays: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

    for chrom in starts:
        arrays[chrom] = (
            np.asarray(starts[chrom], dtype=np.int64),
            np.asarray(ends[chrom], dtype=np.int64),
            np.asarray(lengths[chrom], dtype=np.float64),
        )

    return arrays, n_frg


def collect_bed_arr(
    fragments: Iterator[Piece],
) -> tuple[str, list[tuple[str, np.ndarray, np.ndarray, np.ndarray]]]:
    """
    Collect processed fragments into per-chromosome BED output arrays.

    Each piece of a fragment is one row.
    """

    starts: dict[str, list[int]] = defaultdict(list)
    ends: dict[str, list[int]] = defaultdict(list)
    lengths: dict[str, list[int]] = defaultdict(list)

    for chrom, frg_start, frg_end, frg_len, _end_prev in fragments:
        starts[chrom].append(frg_start)
        ends[chrom].append(frg_end)
        lengths[chrom].append(frg_len)

    arrays = [
        (
            chrom,
            np.asarray(starts[chrom], dtype=np.int64),
            np.asarray(ends[chrom], dtype=np.int64),
            np.asarray(lengths[chrom], dtype=np.int64),
        )
        for chrom in starts
    ]

    return "bed_np", arrays


def parse_bam(
    fil_aln: str,
    siz_bin: int,
    usr_frg: int | None = None,
    ref_fa: str | None = None,
    siz_chr: dict[str, int] | None = None,
    allow_sec: bool = True,
    allow_supp: bool = False,
    allow_dup: bool = True,
    mask: Mask | None = None,
) -> tuple[dict[str, list[tuple[int, int, int]]], FrgCounts]:
    """
    Parse a BAM or CRAM into chromosome-grouped fragment intervals.

    Parameters
    ----------
    fil_aln : str
        Input BAM or CRAM path.
    siz_bin : int
        Bin size in base pairs that 'L' is counted in.
    usr_frg : int | None
        Optional fixed fragment length override. If provided:
            - paired-end read alignments: overrides TLEN for leftmost anchors.
            - single-end read alignments: used for both strands from 5’ end.
    ref_fa : str | None
        Reference FASTA file for CRAM decoding.
    siz_chr : dict[str, int] | None
        Optional chromosome sizes used to filter and clamp fragments.
    allow_sec : bool
        Include secondary (multi-mapping) alignments. Default True.
    allow_supp : bool
        Include supplementary alignments. Default False.
    allow_dup : bool
        Include duplicate-marked alignments. Default True.
    mask : Mask | None
        Optional regions to clip each fragment to the outside of.

    Returns
    -------
    frg_tup, counts : tuple[
        dict[str, list[tuple[int, int, int]]], FrgCounts
    ]
        Chromosome-keyed lists of start, end, and fragment-length tuples, and
        what was counted on the way. Every interval is half-open and uses
        zero-based coordinates. Under a mask, each piece of a fragment is one
        tuple with the fragment's length.

    Raises
    ------
    FileNotFoundError
        If 'fil_aln' does not exist.
    ValueError
        If '--usr_frg' is nonpositive for paired-end or single-end extension.

    Notes
    -----
        The output uses half-open intervals; downstream binning iterates
        positions in [start, end) (i.e., range(start, end)).

    Policies, semantics:
        - One fragment per proper paired-end alignment pair, anchored on the
          leftmost mate:
            + A read alignment is treated as a leftmost paired-end anchor iff
              all of the following are true:
              '''
                  read.is_paired
              and read.is_proper_pair
              and read.reference_id == read.next_reference_id
              and read.template_length > 0
              '''
            + For such reads, the fragment starts at 'read.reference_start',
              and the fragment length is TLEN unless overridden by '--usr_frg'.
            + In the current implementation, only leftmost proper-pair anchors
              with 'TLEN > 0' are treated as paired-end fragment anchors.

            NOTE: This intentionally differs from deepTools, where proper pairs
                  always use the observed TLEN (also, deepTools applies a
                  distance guard). Here, the user may override TLEN with
                  '--usr_frg' by design (also, no distance guard is in place).

        - Single-end read alignments ('read.is_paired == False') are extended
          strand-aware from the 5’ end to the selected fragment length. This is
          '--usr_frg' when provided and 'read.query_alignment_length'
          otherwise.
            + Forward strand (not 'read.is_reverse'):
                  [start, end) = [reference_start, reference_start + length)
            + Reverse strand ('read.is_reverse'):
                  [start, end) = [reference_end - length, reference_end)

            NOTE: A fixed fragment length ('--usr_frg') is preferred, mirroring
                  deepTools’ '--extendReads', as it produces aligner- and
                  read-length–independent coverage. We do not enforce this;
                  when '--usr_frg' is not provided, we fall back to
                  'read.query_alignment_length' (aligned span excluding soft
                  clips) and extend from the 5’ end.

        - Filtering toggles:
            + 'allow_sec': Include or exclude secondary alignments.
            + 'allow_supp': Include or exclude supplementary alignments.
            + 'allow_dup': Include or exclude duplicate-marked alignments.

            These toggles apply uniformly to both paired-end and single-end
            alignments. Keeping 'allow_dup=True' retains duplicate-marked
            proper-pair alignments (e.g., FLAGs 1123 and 1187, which correspond
            to duplicate-marked versions of 99 and 163). If the current data
            lack secondary alignments (which is expected in alignment output
            from the Tsukiyama Lab Bio-protocol workflow), setting
            'allow_sec=True' does nothing.

        - Coordinate handling:
            Intervals are clamped to chromosome bounds '[0, chrom_len]'; zero-
            or negative-length intervals after clamping are skipped.

    Intentional differences from deepTools:
        1. Proper pairs: the user may override TLEN with '--usr_frg'; deepTools
           does not allow this.
        2. No distance guard is applied here, whereas deepTools can fall back
           to single-end-style extension for far or discordant pairs.
        3. Default length for single-end alignments: use
           'read.query_alignment_length' unless '--usr_frg' is provided;
           deepTools’ “extend mode” requires a fixed length.
    """

    frg_tup = defaultdict(list)
    counts = FrgCounts()

    try:
        if siz_chr is None:
            siz_chr_hdr = get_siz_chr(fil_aln, ref_fa)
            siz_chr = resolve_siz_chr(siz_chr_hdr)

        for (
            chrom,
            frg_start,
            frg_end,
            frg_len,
            _end_prev,
        ) in count_pieces(
            iter_aln_frg(
                fil_aln=fil_aln,
                siz_chr=siz_chr,
                usr_frg=usr_frg,
                ref_fa=ref_fa,
                allow_sec=allow_sec,
                allow_supp=allow_supp,
                allow_dup=allow_dup,
                mask=mask,
                tally=counts.tally,
            ),
            siz_bin,
            counts,
        ):
            frg_tup[chrom].append(
                (frg_start, frg_end, frg_len),
            )

    except FileNotFoundError:
        print(
            f"Error: BAM or CRAM file '{fil_aln}' not found.",
            file=sys.stderr,
        )

        raise
    except ValueError:
        raise
    except Exception as error:
        print(
            f"Unexpected error with BAM or CRAM file '{fil_aln}': {error}",
            file=sys.stderr,
        )

        raise

    return frg_tup, counts


def emit_sig_sparse_np(
    chrom: str,
    sig: np.ndarray,
    siz_bin: int,
) -> object:
    """
    Emit one dense per-bin signal array as the tagged sparse result payload.

    Parameters
    ----------
    chrom : str
        Chromosome identifier carried on each emitted part.
    sig : np.ndarray
        Dense per-bin signal for the whole chromosome.
    siz_bin : int
        Positive signal-bin width in base pairs.

    Returns
    -------
    result : object
        Strategy tag and sparse chromosome result payload.

    Notes
    -----
    - Only bins holding an exactly nonzero value are emitted, so an uncovered
      bin produces no row rather than a near-zero one. Every accumulator
      feeding this helper owes it exact zeros in uncovered bins.
    """

    idx = np.flatnonzero(sig != 0.0)

    if idx.size == 0:
        return "direct_sparse_np", []

    return (
        "direct_sparse_np",
        [
            (
                chrom,
                (idx * siz_bin).astype(np.int64, copy=False),
                sig[idx].astype(np.float64, copy=False),
            ),
        ],
    )


def calc_sig_whole_np(
    starts: np.ndarray,
    ends: np.ndarray,
    n_bins: int,
    siz_bin: int,
) -> np.ndarray:
    """
    Deposit one whole count in every bin each fragment touches.

    This is the whole-count family's accumulation, and it is deliberately not
    the fractional accumulator under a different weight. A fractional deposit
    is the base-pair overlap, optionally divided by fragment length, so it
    differs from one at every partial overlap; here a touched bin takes one
    whether the fragment covers all of it or a single base.

    Parameters
    ----------
    starts : np.ndarray
        Zero-based interval start coordinates, already filtered to positive
        spans.
    ends : np.ndarray
        Zero-based, exclusive interval end coordinates aligned with 'starts'.
    n_bins : int
        Number of bins spanning the chromosome.
    siz_bin : int
        Positive signal-bin width in base pairs.

    Returns
    -------
    sig : np.ndarray
        Dense per-bin counts as 'float64', summing to the number of fragment
        touches that 'count_pieces' counts as 'L'.

    Notes
    -----
    - A half-open fragment '[start, end)' touches bins 'start // siz_bin'
      through '(end - 1) // siz_bin' inclusive, which is the span rule that
      'count_pieces' applies to the same fragments.
    - Accumulation runs over an 'int64' difference array, so every per-bin
      total is an exact integer before the single cast to 'float64'. That
      leaves no rounding residue for the caller's nonzero mask to mistake for
      coverage.
    - Ends are clipped to the chromosome upstream, so the largest touched bin
      is 'n_bins - 1' and the difference array's closing index stays in range.
    """

    start_bins = starts // siz_bin
    end_bins = (ends - 1) // siz_bin

    diff = np.zeros(n_bins + 1, dtype=np.int64)
    np.add.at(diff, start_bins, 1)
    np.add.at(diff, end_bins + 1, -1)

    return np.cumsum(diff[:-1]).astype(np.float64, copy=False)


def calc_sig_chrom_direct_sparse_np(
    chrom: str,
    starts: np.ndarray,
    ends: np.ndarray,
    lengths: np.ndarray,
    chrom_size: int,
    siz_bin: int,
    is_len: bool,
    is_whole: bool = False,
) -> object:
    """
    Compute binned signal and return sparse NumPy arrays without a dict.

    Parameters
    ----------
    chrom : str
        Chromosome identifier for the selected signal calculation.
    starts : np.ndarray
        Zero-based interval start coordinates.
    ends : np.ndarray
        Zero-based interval end coordinates.
    lengths : np.ndarray
        Fragment lengths aligned with the interval coordinates.
    chrom_size : int
        Chromosome length in base pairs.
    siz_bin : int
        Positive signal-bin width in base pairs.
    is_len : bool
        Whether signal weights are normalized by fragment length.
    is_whole : bool
        Whether a fragment deposits one whole count per touched bin rather than
        base-pair overlap.

    Returns
    -------
    result : object
        Strategy tag and sparse chromosome result payload.

    Raises
    ------
    ValueError
        If a supplied value violates the validated contract, or if whole-count
        deposition is combined with fragment-length weighting.

    Notes
    -----
    The two flags name different things and do not combine: 'is_whole' selects
    the deposition family, and 'is_len' selects the weight within the
    fractional family. Setting both describes no method, so it raises rather
    than resolving to whichever flag this implementation happens to read first.
    """

    validate_comparison(siz_bin, "gt", 0, "siz_bin", allow_none=False)

    if is_whole and is_len:
        raise ValueError(
            "Whole-count deposition takes no fragment-length weighting.",
        )

    if chrom_size <= 0:
        raise ValueError(f"Chromosome size must be > 0 for {chrom!r}.")

    n_bins = math.ceil(chrom_size / siz_bin)
    if starts.size == 0:
        return "direct_sparse_np", []

    valid = ends > starts

    if not np.all(valid):
        starts = starts[valid]
        ends = ends[valid]
        lengths = lengths[valid]

    if starts.size == 0:
        return "direct_sparse_np", []

    if is_whole:
        return emit_sig_sparse_np(
            chrom,
            calc_sig_whole_np(starts, ends, n_bins, siz_bin),
            siz_bin,
        )

    if is_len:
        if np.any(lengths <= 0):
            raise ValueError(
                "Fragment length must be > 0 when dividing by it.",
            )

        weights = 1.0 / lengths
    else:
        weights = np.ones(starts.shape, dtype=np.float64)

    sig = np.zeros(n_bins, dtype=np.float64)
    start_bins = starts // siz_bin
    end_bins = (ends - 1) // siz_bin

    same = start_bins == end_bins

    if np.any(same):
        same_values = (ends[same] - starts[same]) * weights[same]

        np.add.at(sig, start_bins[same], same_values)

    multi = ~same

    if np.any(multi):
        starts_subset = starts[multi]
        ends_subset = ends[multi]
        start_bins_subset = start_bins[multi]
        end_bins_subset = end_bins[multi]
        weights_subset = weights[multi]

        left_overlap = (
            (start_bins_subset + 1) * siz_bin - starts_subset
        ) * weights_subset
        right_overlap = (
            ends_subset - end_bins_subset * siz_bin
        ) * weights_subset

        np.add.at(sig, start_bins_subset, left_overlap)
        np.add.at(sig, end_bins_subset, right_overlap)

        has_interior = end_bins_subset > start_bins_subset + 1

        if np.any(has_interior):
            first = start_bins_subset[has_interior] + 1
            last_exclusive = end_bins_subset[has_interior]
            value = siz_bin * weights_subset[has_interior]

            diff = np.zeros(n_bins + 1, dtype=np.float64)
            np.add.at(diff, first, value)
            np.add.at(diff, last_exclusive, -value)

            # The 'int64' interior sum is exact; 'float64' rounding can leave
            # ~1e-20 residue in true-zero bins that 'sig != 0.0' would emit.
            # Masking by the integer sum restores exact zero, tolerance-free.
            interior_diff = np.zeros(n_bins + 1, dtype=np.int64)
            np.add.at(interior_diff, first, 1)
            np.add.at(interior_diff, last_exclusive, -1)
            interior = np.cumsum(interior_diff[:-1]) > 0

            sig += np.where(interior, np.cumsum(diff[:-1]), 0.0)

    return emit_sig_sparse_np(chrom, sig, siz_bin)


def calc_sig_idx_fetch_task(
    data: tuple[object, ...],
) -> tuple[object, FrgCounts]:
    """
    Fetch one indexed region, parse fragments, and compute unscaled signal.

    Parameters
    ----------
    data : tuple[object, ...]
        Serialized indexed-fetch task arguments.

    Returns
    -------
    sig, counts : tuple[object, FrgCounts]
        Tagged sparse chromosome result and the counts of its fragments.
    """

    (
        fil_aln,
        chrom,
        siz_chr,
        usr_frg,
        ref_fa,
        start,
        end,
        siz_bin,
        is_len,
        is_whole,
        mask,
    ) = data

    counts = FrgCounts()
    pieces = count_pieces(
        iter_idx_frg(
            fil_aln=fil_aln,
            chrom=chrom,
            siz_chr=siz_chr,
            usr_frg=usr_frg,
            ref_fa=ref_fa,
            start=start,
            end=end,
            mask=mask,
            tally=counts.tally,
        ),
        siz_bin,
        counts,
    )

    # A whole count goes to a bin once per fragment, not once per piece. The
    # fractional methods add base-pair overlap, which pieces never repeat.
    if is_whole:
        pieces = trim_shared_bins(pieces, siz_bin)

    frg_arr, _n_frg = collect_frg_arr(pieces)

    arrays = frg_arr.get(chrom)

    if arrays is None:
        sig = ("direct_sparse_np", [])
    else:
        sig = calc_sig_chrom_direct_sparse_np(
            chrom=chrom,
            starts=arrays[0],
            ends=arrays[1],
            lengths=arrays[2],
            chrom_size=siz_chr[chrom],
            siz_bin=siz_bin,
            is_len=is_len,
            is_whole=is_whole,
        )

    return sig, counts


def collect_bed_idx_task(data: tuple[object, ...]) -> object:
    """
    Fetch one indexed region, and return BED row arrays and their counts.
    """

    (
        fil_aln,
        chrom,
        siz_chr,
        usr_frg,
        ref_fa,
        start,
        end,
        siz_bin,
        mask,
    ) = data

    counts = FrgCounts()
    tag, arrays = collect_bed_arr(
        count_pieces(
            iter_idx_frg(
                fil_aln=fil_aln,
                chrom=chrom,
                siz_chr=siz_chr,
                usr_frg=usr_frg,
                ref_fa=ref_fa,
                start=start,
                end=end,
                mask=mask,
                tally=counts.tally,
            ),
            siz_bin,
            counts,
        ),
    )

    return tag, arrays, counts


def count_bed_array_rows(result: Any) -> int:
    """
    Count rows in one compact BED array result.
    """

    if not isinstance(result, tuple) or len(result) < 2:
        return 0

    return sum(
        int(starts.size) for _chrom, starts, _ends, _lengths in result[1]
    )


def est_bed_bytes(result: Any) -> int:
    """
    Estimate NumPy payload bytes in one compact BED array result.
    """

    if not isinstance(result, tuple) or len(result) < 2:
        return 0

    return sum(
        int(starts.nbytes + ends.nbytes + lengths.nbytes)
        for _chrom, starts, ends, lengths in result[1]
    )


# TODO: Revisit in the post-M8-c performance pass. This wrapper, the
# '--profile_json' layer, and the four hidden operator knobs ('--mode_exec',
# '--strat_bed', '--strat_writer', '--wrk_writer') exist for that pass; its
# exit decision is to adopt them as supported surface or to move them to
# 'dev/algorithm_testing/' (decided 2026-09-12).
def calc_sig_profile_task(data: tuple[object, ...]) -> object:
    """
    Compute one profiled worker task and return timing metadata.

    Parameters
    ----------
    data : tuple[object, ...]
        Task kind, payload, and profiling metadata.

    Returns
    -------
    result : object
        Worker result paired with timing and process metadata.

    Raises
    ------
    ValueError
        If the task kind is unknown.
    """

    kind, task_id, payload = data
    start = time.perf_counter()

    if kind in ("idx_chrom", "idx_win"):
        result = calc_sig_idx_fetch_task(payload)
    elif kind == "indexed_bed":
        result = collect_bed_idx_task(payload)
    else:
        raise ValueError(f"Unknown profiled task kind: {kind!r}.")

    end = time.perf_counter()
    result_count = (
        count_bed_array_rows(result)
        if kind == "indexed_bed"
        else count_result_bins(result)
    )

    return (
        task_id,
        {
            "worker_start_s": start,
            "worker_end_s": end,
            "worker_s": end - start,
            "result_bins": result_count,
        },
        result,
    )


def iter_task_results(
    kind: str,
    task_func: Callable[[object], object],
    task_data: Iterable[object],
    threads: int,
    mode_exec: str,
    task_profiles: list[dict] | None = None,
) -> Iterator[object]:
    """
    Yield task results, optionally recording per-task worker timings.

    Parameters
    ----------
    kind : str
        Worker task kind.
    task_func : Callable[[object], object]
        Callable executed for each task payload.
    task_data : Iterable[object]
        Ordered task payloads.
    threads : int
        Maximum worker count.
    mode_exec : str
        Ordered-map or completion-order execution mode.
    task_profiles : list[dict] | None
        Optional collection receiving worker timing records.

    Yields
    ------
    result : object
        Task results in the order defined by 'mode_exec'.
    """

    if threads == 1:
        for task_id, payload in enumerate(task_data):
            if task_profiles is None:
                yield task_func(payload)
            else:
                start = time.perf_counter()
                result = task_func(payload)
                end = time.perf_counter()
                received = time.perf_counter()
                task_profiles[task_id].update(
                    {
                        "worker_start_s": start,
                        "worker_end_s": end,
                        "worker_s": end - start,
                        "recv_s": received,
                        "recv_lag_s": received - end,
                        "result_bins": (
                            count_bed_array_rows(result)
                            if kind == "indexed_bed"
                            else count_result_bins(result)
                        ),
                    },
                )

                yield result

        return

    max_workers = min(threads, os.cpu_count() or 1)

    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        if task_profiles is None:
            if mode_exec == "map":
                yield from executor.map(task_func, task_data)
            else:
                future_to_id = {
                    executor.submit(task_func, payload): task_id
                    for task_id, payload in enumerate(task_data)
                }

                for future in as_completed(future_to_id):
                    yield future.result()

            return

        profiled_data = [
            (kind, task_id, payload)
            for task_id, payload in enumerate(task_data)
        ]

        if mode_exec == "map":
            for task_id, timing, result in executor.map(
                calc_sig_profile_task,
                profiled_data,
            ):
                received = time.perf_counter()
                timing["recv_s"] = received
                timing["recv_lag_s"] = received - timing["worker_end_s"]
                task_profiles[task_id].update(timing)

                yield result
        else:
            future_to_id = {
                executor.submit(calc_sig_profile_task, payload): payload[1]
                for payload in profiled_data
            }

            for order, future in enumerate(as_completed(future_to_id)):
                task_id, timing, result = future.result()
                received = time.perf_counter()
                timing["completion_order"] = order
                timing["recv_s"] = received
                timing["recv_lag_s"] = received - timing["worker_end_s"]
                task_profiles[task_id].update(timing)

                yield result


def summarize_profiles(profile: dict | None) -> None:
    """
    Add derived worker timing summaries to an active profile.
    """

    if profile is None:
        return

    worker_s = [
        task["worker_s"]
        for task in profile.get("tasks", [])
        if "worker_s" in task
    ]
    recv_lag_s = [
        task["recv_lag_s"]
        for task in profile.get("tasks", [])
        if "recv_lag_s" in task
    ]

    if worker_s:
        profile["worker_sum_s"] = sum(worker_s)
        profile["worker_max_s"] = max(worker_s)

    if recv_lag_s:
        profile["recv_lag_sum_s"] = sum(recv_lag_s)
        profile["recv_lag_max_s"] = max(recv_lag_s)


def apply_sig_adj(
    sig_bin: Any,
    frg_tot: int,
    is_norm: bool,
    scl_fct: float | None = None,
    is_cpm: bool = False,
) -> None:
    """
    Apply global depth normalization and scaling to already merged signal.

    Parameters
    ----------
    sig_bin : Any
        Mutable merged sparse signal container.
    frg_tot : int
        Total accepted fragments used for normalization.
    is_norm : bool
        Whether to apply depth normalization.
    scl_fct : float | None
        Optional multiplicative scale factor.
    is_cpm : bool
        Whether to close a whole-count track to counts per million.

    Raises
    ------
    InputError
        If normalization is requested with no accepted fragments, or if the
        counts-per-million closure is requested on an empty track.

    Notes
    -----
    - The counts-per-million closure divides by the track's own column total
      'L', which a whole-count track carries exactly: every bin holds an
      integer touch count, so their sum is the same 'L' that '--report_n_ovlp'
      reports on the same fragment population. Reading it off the track rather
      than re-walking the alignment costs nothing and cannot disagree with the
      values being scaled.
    - Division by 'L / 1e6' rather than multiplication by '1e6 / L' is edgeR's
      own 'cpm' construction, kept so the arithmetic matches the source the
      measured identity was taken from.
    - Any '--scl_fct' multiplier applies last, on top of either closure, so a
      scale factor means the same thing for every method.
    """

    if is_norm:
        if frg_tot <= 0:
            raise InputError(
                "Normalization requires non-zero total fragments.",
            )

        for values in iter_sig_arr(sig_bin):
            values /= frg_tot

    if is_cpm:
        bin_tot = sum(float(values.sum()) for values in iter_sig_arr(sig_bin))

        if bin_tot <= 0:
            raise InputError(
                "Counts per million requires non-zero total bin counts.",
            )

        siz_lib = bin_tot / 1e6

        for values in iter_sig_arr(sig_bin):
            values /= siz_lib

    if scl_fct is not None:
        validate_comparison(scl_fct, "gt", 0, "scl_fct")

        for values in iter_sig_arr(sig_bin):
            values *= scl_fct


def is_sparse_sig(sig_bin: object) -> bool:
    """
    Return True for the merged sparse-array signal container.
    """

    return (
        isinstance(sig_bin, tuple)
        and len(sig_bin) == 2
        and sig_bin[0] == "sparse_merged"
    )


def iter_sig_arr(sig_bin: Any) -> Iterator[np.ndarray]:
    """
    Yield mutable value arrays from the merged sparse signal container.
    """

    if is_sparse_sig(sig_bin):
        for _, _, values in sig_bin[1]:
            yield values


def n_sig_rows(sig_bin: Any) -> int:
    """
    Count output bedGraph rows in the merged sparse signal container.
    """

    return sum(int(starts.size) for _, starts, _ in sig_bin[1])


def is_parts_ordered(starts_parts: list[np.ndarray]) -> bool:
    """
    Return True when sparse parts are individually and collectively ordered.
    """

    last_seen = None

    for starts in starts_parts:
        if starts.size == 0:
            continue

        if starts.size > 1 and np.any(starts[1:] < starts[:-1]):
            return False

        first = int(starts[0])
        last = int(starts[-1])
        if last_seen is not None and first < last_seen:
            return False

        last_seen = last

    return True


def coalesce_sparse(
    starts: np.ndarray,
    values: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Sum adjacent duplicate starts in already ordered sparse arrays.
    """

    if starts.size == 0:
        return starts, values

    boundaries = np.empty(starts.size, dtype=bool)
    boundaries[0] = True
    boundaries[1:] = starts[1:] != starts[:-1]
    first_idx = np.flatnonzero(boundaries)
    summed = np.add.reduceat(values, first_idx)
    unique_starts = starts[first_idx]
    keep = summed != 0.0

    return (
        unique_starts[keep].astype(np.int64, copy=False),
        summed[keep].astype(np.float64, copy=False),
    )


def coalesce_parts(
    parts_chr: dict[str, list[tuple[np.ndarray, np.ndarray]]],
    optimize: bool = True,
    stats: dict[str, int] | None = None,
) -> object:
    """
    Sort and sum sparse signal arrays by chromosome without building a dict.

    Parameters
    ----------
    parts_chr : dict[str, list[tuple[np.ndarray, np.ndarray]]]
        Sparse index/value array parts grouped by chromosome.
    optimize : bool
        Whether to compact the final array representation.
    stats : dict[str, int] | None
        Optional collection receiving coalescing metrics.

    Returns
    -------
    signal : object
        Ordered compact signal arrays grouped by chromosome.
    """

    if stats is not None:
        stats.setdefault("single_chroms", 0)
        stats.setdefault("ordered_chroms", 0)
        stats.setdefault("sorted_chroms", 0)
        stats.setdefault("parts", 0)
        stats.setdefault("rows_before", 0)
        stats.setdefault("rows_after", 0)

    merged = []

    for chrom in sorted(parts_chr, key=sort_chrom):
        starts_parts = []
        values_parts = []

        for starts, values in parts_chr[chrom]:
            if starts.size == 0:
                continue

            starts_parts.append(starts.astype(np.int64, copy=False))
            values_parts.append(values.astype(np.float64, copy=False))

        if not starts_parts:
            continue

        if stats is not None:
            stats["parts"] += len(starts_parts)
            stats["rows_before"] += sum(
                int(starts.size) for starts in starts_parts
            )

        if optimize and len(starts_parts) == 1:
            starts = starts_parts[0]
            values = values_parts[0]
            keep = values != 0.0

            if np.any(keep):
                out_starts = starts[keep].astype(np.int64, copy=False)
                out_values = values[keep].astype(np.float64, copy=False)
                merged.append((chrom, out_starts, out_values))

                if stats is not None:
                    stats["single_chroms"] += 1
                    stats["rows_after"] += int(out_starts.size)

            continue

        is_ordered = optimize and is_parts_ordered(starts_parts)
        starts = np.concatenate(starts_parts)
        values = np.concatenate(values_parts)
        if starts.size == 0:
            continue

        if not is_ordered:
            order = np.argsort(starts, kind="mergesort")
            starts = starts[order]
            values = values[order]

            if stats is not None:
                stats["sorted_chroms"] += 1
        elif stats is not None:
            stats["ordered_chroms"] += 1

        out_starts, out_values = coalesce_sparse(starts, values)

        if out_starts.size > 0:
            merged.append((chrom, out_starts, out_values))

            if stats is not None:
                stats["rows_after"] += int(out_starts.size)

    return "sparse_merged", merged


def merge_sig(
    results: Iterable[Any],
    siz_bin: int,
    profile: dict[str, Any] | None = None,
) -> tuple[Any, FrgCounts, int, int]:
    """
    Merge worker signal results and return signal, counts, bins, and bytes.

    Parameters
    ----------
    results : Iterable[Any]
        Per-task pairs of a tagged sparse signal result and the 'FrgCounts' of
        that task.
    siz_bin : int
        Positive signal-bin width in base pairs.
    profile : dict[str, Any] | None
        Optional mutable timing and merge-statistics payload.

    Returns
    -------
    combined_signal, counts, n_bin, payload_bytes : tuple[
        Any, FrgCounts, int, int
    ]
        Merged sparse signal container and execution statistics.
    """

    sparse_parts: dict[str, list[tuple[np.ndarray, np.ndarray]]] = defaultdict(
        list,
    )

    counts = FrgCounts()
    n_bin = 0
    payload_bytes = 0

    meta_s = 0.0
    accum_s = 0.0

    stats_coal: dict[str, int] = {}

    for result in results:
        time_meta = time.perf_counter()
        signal_result, counts_task = result
        counts.add_counts(counts_task)
        n_bin += count_result_bins(signal_result)
        payload_bytes += est_result_bytes(signal_result)

        if profile is not None:
            meta_s += time.perf_counter() - time_meta

        time_accum = time.perf_counter()

        for chrom, starts, values in signal_result[1]:
            sparse_parts[chrom].append(
                (starts.astype(np.int64, copy=False), values),
            )

        if profile is not None:
            accum_s += time.perf_counter() - time_accum

    time_coal = time.perf_counter()
    combined_signal = coalesce_parts(
        sparse_parts,
        optimize=True,
        stats=stats_coal,
    )

    if profile is not None:
        phases = profile["phases_s"]
        phases["merge_result_metadata"] = meta_s
        phases["merge_accumulate_results"] = accum_s
        phases["merge_array_coalesce"] = time.perf_counter() - time_coal
        profile["stats_coal"] = stats_coal

    return (
        combined_signal,
        counts,
        n_bin,
        payload_bytes,
    )


def iter_bed_rows(
    results: Iterable[object],
) -> Iterator[tuple[str, int, int, int]]:
    """
    Yield deterministic BED rows from compact worker array results.

    Parameters
    ----------
    results : Iterable[object]
        Compact array-backed worker results.

    Yields
    ------
    row : tuple[str, int, int, int]
        Chromosome, start, end, and fragment length in coordinate order.
    """

    rows_chr: dict[str, list[tuple[np.ndarray, np.ndarray, np.ndarray]]] = (
        defaultdict(list)
    )

    for result in results:
        if not isinstance(result, tuple) or len(result) < 2:
            continue

        for chrom, starts, ends, lengths in result[1]:
            if starts.size:
                rows_chr[chrom].append((starts, ends, lengths))

    for chrom in sorted(rows_chr, key=sort_chrom):
        starts = np.concatenate([part[0] for part in rows_chr[chrom]])
        ends = np.concatenate([part[1] for part in rows_chr[chrom]])
        lengths = np.concatenate([part[2] for part in rows_chr[chrom]])
        order = np.lexsort((lengths, ends, starts))

        for idx in order:
            yield (chrom, int(starts[idx]), int(ends[idx]), int(lengths[idx]))


def write_bed_results(
    results: Iterable[object],
    fil_out: str,
    head: str = "",
) -> int:
    """
    Write compact BED worker results and return the emitted row count.

    Under a mask, 'head' is the status line that the file starts with.
    """

    row_count = 0

    with open_out(fil_out) as bed_file:
        bed_file.write(head)

        for chrom, start, end, length in iter_bed_rows(results):
            bed_file.write(f"{chrom}\t{start}\t{end}\t{length}\n")
            row_count += 1

    return row_count


def write_bed_frg(
    frg_tup: dict[str, list[tuple[int, int, int]]],
    fil_out: str,
    head: str = "",
) -> int:
    """
    Write chromosome-grouped fragment tuples in deterministic BED order.

    Parameters
    ----------
    frg_tup : dict[str, list[tuple[int, int, int]]]
        Chromosome-keyed lists of start, end, and fragment-length tuples.
    fil_out : str
        Output BED path.
    head : str
        Status line that the file starts with if a mask cut the fragments, or
        ''. Under a mask, many pieces start where a region ends, so rows are
        ordered by start, end, and length, as 'iter_bed_rows' orders them.
        Otherwise, rows with one start keep their input order.

    Returns
    -------
    row_count : int
        Number of rows written.
    """

    row_count = 0

    with open_out(fil_out) as bed_file:
        bed_file.write(head)

        for chrom in sorted(frg_tup.keys(), key=sort_chrom):
            for start, end, length in sorted(
                frg_tup[chrom],
                key=None if head else lambda t: t[0],
            ):
                bed_file.write(f"{chrom}\t{start}\t{end}\t{length}\n")
                row_count += 1

    return row_count


def format_bdg_rows(
    chrom: str,
    starts: np.ndarray,
    values: np.ndarray,
    siz_bin: int,
    dp: int | None,
    chrom_size: int | None,
) -> str:
    """
    Format one sparse-array bedGraph shard.
    """

    lines = []

    for start, value in zip(starts, values, strict=True):
        bin_start = int(start)
        bin_end = bin_start + siz_bin

        if chrom_size is not None:
            if bin_start < 0 or bin_start >= chrom_size:
                raise ValueError(
                    "bedGraph bin start is outside chromosome bounds: "
                    f"{chrom}:{bin_start} (chromosome size {chrom_size}).",
                )

            bin_end = min(bin_end, chrom_size)

        lines.append(
            f"{chrom}\t{bin_start}\t{bin_end}\t"
            f"{format_value(float(value), dp)}\n",
        )

    return "".join(lines)


def format_bdg_rows_task(data: tuple[object, ...]) -> str:
    """
    ProcessPool-friendly wrapper for sparse-array bedGraph formatting.
    """

    return format_bdg_rows(*data)


def iter_sig_chunks(
    sig_bin: Any,
    n_chunks: int,
) -> Iterator[tuple[str, np.ndarray, np.ndarray]]:
    """
    Yield ordered sparse signal chunks for parallel formatting.

    Parameters
    ----------
    sig_bin : Any
        Merged sparse signal container.
    n_chunks : int
        Approximate number of ordered output chunks.

    Yields
    ------
    chunk : tuple[str, np.ndarray, np.ndarray]
        Chromosome with matching bin-start and value arrays.
    """

    total_rows = max(n_sig_rows(sig_bin), 1)
    chunk_size = max(1, math.ceil(total_rows / max(n_chunks, 1)))

    for chrom, starts, values in sig_bin[1]:
        for i in range(0, starts.size, chunk_size):
            yield (
                chrom,
                starts[i : i + chunk_size],
                values[i : i + chunk_size],
            )


def write_bdg_sparse(
    sig_bin: Any,
    fil_out: str,
    siz_bin: int,
    dp: int | None,
    siz_chr: dict[str, int] | None,
    head: str = "",
) -> None:
    """
    Write a sparse-array signal directly to bedGraph, below any status line.
    """

    with open_out(fil_out) as handle:
        handle.write(head)

        for chrom, starts, values in iter_sig_chunks(sig_bin, 1):
            handle.write(
                format_bdg_rows(
                    chrom,
                    starts,
                    values,
                    siz_bin,
                    dp,
                    siz_chr.get(chrom) if siz_chr is not None else None,
                ),
            )


def write_bdg_par(
    sig_bin: Any,
    fil_out: str,
    siz_bin: int,
    dp: int | None,
    siz_chr: dict[str, int] | None,
    workers: int,
    head: str = "",
) -> None:
    """
    Format sorted bedGraph shards in worker processes and write in order.

    Parameters
    ----------
    sig_bin : Any
        Merged sparse signal container.
    fil_out : str
        Output bedGraph path.
    siz_bin : int
        Signal-bin width.
    dp : int | None
        Significant digits kept in each written value; 'None' writes each value
        in full.
    siz_chr : dict[str, int] | None
        Optional chromosome sizes used to clip final intervals.
    workers : int
        Number of formatting worker processes.
    head : str
        Status line that the file starts with under a mask, or ''.
    """

    validate_comparison(
        workers,
        "ge",
        1,
        "wrk_writer",
        allow_none=False,
    )

    if workers == 1:
        write_bdg_sparse(
            sig_bin,
            fil_out,
            siz_bin,
            dp,
            siz_chr,
            head,
        )

        return

    task_data = [
        (
            chrom,
            starts,
            values,
            siz_bin,
            dp,
            siz_chr.get(chrom) if siz_chr is not None else None,
        )
        for chrom, starts, values in iter_sig_chunks(
            sig_bin,
            workers,
        )
    ]

    try:
        with ProcessPoolExecutor(
            max_workers=min(workers, os.cpu_count() or 1),
        ) as ex:
            formatted = list(ex.map(format_bdg_rows_task, task_data))
    except OSError:
        write_bdg_sparse(
            sig_bin,
            fil_out,
            siz_bin,
            dp,
            siz_chr,
            head,
        )

        return

    with open_out(fil_out) as handle:
        handle.write(head)

        for shard in formatted:
            handle.write(shard)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """
    Parse arguments for BAM or CRAM signal computation.

    Parameters
    ----------
    argv : list[str] | None
        Optional argument vector to parse. If None, use 'sys.argv[1:]'.

    Returns
    -------
    arguments : argparse.Namespace
        Parsed command-line arguments.

    Raises
    ------
    SystemExit
        Raised by argparse when '--help' is shown or when required arguments or
        valid choices are missing.

    Notes
    -----
    Parser option names, defaults, and accepted choices are documented in the
    'add_argument()' definitions below and in rendered '--help' output.
    """

    parser = CapArgumentParser(
        description=(
            "Compute binned signal from a BAM or CRAM file in bedGraph "
            "format, optionally adjusting or rescaling it.\n"
            "\n"
            "Alternatively, extract and output processed fragment coordinates "
            "in a BED-like format, which can be used as input to the original "
            "implementation of siQ-ChIP "
            "(https://github.com/BradleyDickson/siQ-ChIP) or one updated for "
            "use with S. cerevisiae data "
            "(https://github.com/kalavattam/siQ-ChIP/tree/protocol).\n"
            "\n"
            "The fragment count 'N' and the fragment-bin overlap count 'L' "
            "can be written alongside either output or on their own: when "
            "'--fil_out' is omitted, the run counts and writes only the "
            "requested reports. Both are inputs to 'compute_pseudo', where "
            "'k = L / N' puts the pseudocount in bins, the unit per-bin "
            "coverage is added in."
        ),
    )
    add_help_cap(parser)

    parser.add_argument(
        "-v",
        "--verbose",
        dest="verbose",
        action="store_true",
        default=False,
        help="Run script in verbose mode (stderr banner of parsed args).\n\n",
    )
    parser.add_argument(
        "-t",
        "--threads",
        dest="threads",
        type=int,
        default=1,
        help=(
            "Number of threads to use for parallel processing (>= 1; default: "
            "%(default)s).\n"
            "\n"
            "When '--threads > 1', different chromosomes are processed in "
            "parallel.\n"
            "\n"
        ),
    )

    parser.add_argument(
        "-fi",
        "--fil_in",
        dest="fil_in",
        default=None,
        help="Input file path for the BAM or CRAM file.\n\n",
    )
    parser.add_argument(
        "--fil-in",
        dest="fil_in",
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-rf",
        "--ref_fa",
        dest="ref_fa",
        default=None,
        help=(
            "Reference FASTA file for CRAM decoding. Required for CRAM inputs "
            "unless the reference is otherwise available to htslib/pysam. "
            "Ignored with a warning for non-CRAM input.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--ref-fa",
        dest="ref_fa",
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-fm",
        "--fil_mask",
        dest="fil_mask",
        default=None,
        help=(
            "BED file of regions to exclude (default: %(default)s). "
            "'--mode_mask' says how fragments lose them.\n"
            "\n"
            "Coordinates are 0-based and half-open, in the first three "
            "tab-separated columns; later columns are not read. Rows may be "
            "in any order, and rows that overlap or abut are merged. Lines "
            "that start with '#', 'track', or 'browser' are skipped, and "
            "'.gz' files are read.\n"
            "\n"
            "Each row must name a chromosome that the run uses, spelled as in "
            "the BAM or CRAM file, and must end within it. Otherwise, the run "
            "is refused before it writes anything, and the message names "
            "every bad row.\n"
            "\n"
            "A cut fragment still counts once in 'N', and once in 'L' for "
            "each bin that its remaining bases touch. BED output has one row "
            "per piece, not per fragment, and column 4 of each row is the "
            "length of the whole fragment.\n"
            "\n"
            "The output and the reports then start with the line "
            "'# mask sha256=<digest> mode=<mode>'. The digest is of the "
            "merged regions, so a compressed or reordered copy is the same "
            "mask. Commands that combine files refuse those that were not "
            "made under the same mask. A mask without rows is no mask, and a "
            "file that starts with '# mask' is refused as a mask.\n"
            "\n"
            "Two by-products go beside the output, under its full name. "
            "'<output>.mask_zone.bed' starts with the same line and lists the "
            "merged regions and, where the run uses bins, the bins they mask "
            "in part. '<output>.mask_frg.tsv' counts the fragments that each "
            "region removed or clipped, with the digest and mode in every "
            "row. Without '--fil_out', both are named after the "
            "'--report_n_frg' file, or else the '--report_n_ovlp' file. A "
            "later run without a mask removes them with the output it "
            "replaces.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--fil-mask",
        dest="fil_mask",
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-mm",
        "--mode_mask",
        dest="mode_mask",
        choices=MODE_MASK_CHOICES,
        default=MODE_MASK_CHOICES[0],
        help=(
            "How '--fil_mask' excludes its regions (default: %(default)s). "
            "Refused without '--fil_mask'.\n"
            "\n"
            "The only mode, 'clip', cuts each fragment to the pieces outside "
            "the regions. '--method frag' and 'norm' still divide by the "
            "length of the whole fragment. A fragment wholly inside the "
            "regions is removed.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--mode-mask",
        dest="mode_mask",
        choices=MODE_MASK_CHOICES,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-fo",
        "--fil_out",
        dest="fil_out",
        required=False,
        default=None,
        help=(
            "Output file path. Required unless '--report_n_frg' or "
            "'--report_n_ovlp' is given, in which case it may be omitted to "
            "count without writing a track.\n"
            "\n"
            "Supported output types are bedGraph ('.bedGraph') and BED "
            "('.bed').\n"
            "\n"
            "Append '.gz' for gzip compression: e.g., 'output.bedGraph.gz'.\n"
            "\n"
            "Note: requesting BED output causes the script to write processed "
            "fragment coordinates in a BED-like format. Both BED output and a "
            "run without '--fil_out' refuse '--method' and '--scl_fct'; "
            "'--siz_bin' is also refused unless '--report_n_ovlp' is given; "
            "'--dp', '--engine', and '--siz_win' are ignored with a warning.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--fil-out",
        dest="fil_out",
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-me",
        "--method",
        dest="method",
        choices=METHOD_CHOICES,
        default="norm",
        help=(
            "Specify signal calculation type (default: '%(default)s').\n"
            "\n"
            "Fractional methods deposit each fragment's base-pair overlap "
            "with a bin, so a bin the fragment only partly covers takes a "
            "partial value.\n"
            "  - Unadjusted method: 'unadj'. Each bin takes its overlap in "
            "base pairs with no further adjustment, so the track sums to the "
            "combined length of all fragments.\n"
            "  - Fragment-length-normalized method: 'frag'. Each overlap is "
            "divided by fragment length, so every fragment contributes 1 in "
            "total and the track sums to the fragment count '--report_n_frg' "
            "reports.\n"
            "  - Normalized-coverage method: 'norm' (alias 'nc'). Each "
            "overlap is divided by fragment length and by total fragments, so "
            "the genome-wide summed signal is approximately 1.\n"
            "\n"
            "Under '--fil_mask', masked bases add nothing to these sums.\n"
            "\n"
            "Whole-count methods deposit 1 in every bin a fragment touches, "
            "whether the fragment covers the whole bin or just a single "
            "base.\n"
            "  - Whole-count method: 'count'. Each touched bin takes 1, so "
            "the track sums to the overlap total '--report_n_ovlp' reports.\n"
            "  - Counts-per-million method: 'cpm'. The whole counts are "
            "rescaled so the track values sum to one million before '--dp' "
            "rounding.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "-sb",
        "--siz_bin",
        dest="siz_bin",
        type=int,
        default=10,
        help=(
            "Bin size in base pairs for signal calculation (default: "
            "%(default)s).\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--siz-bin",
        dest="siz_bin",
        type=int,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-eg",
        "--engine",
        dest="engine",
        choices=ENGINE_CHOICES,
        default="chrom",
        help=(
            "Processing engine for bedGraph output (default: %(default)s).\n"
            "  - 'chrom' parallelizes indexed chromosome fetching and "
            "array-backed signal calculation.\n"
            "  - 'window' parallelizes indexed coordinate-window fetching for "
            "finer load balance on, e.g., large BAM inputs.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "-sw",
        "--siz_win",
        dest="siz_win",
        type=int,
        default=100000,
        help=(
            "Window size in base pairs for '--engine window' indexed fetch "
            "tasks (default: %(default)s). Ignored with a warning by "
            "'--engine chrom'.\n"
            "\n"
            "Each chromosome is split into windows of this size, and one "
            "worker task fetches and bins each window. Smaller windows give "
            "finer load balance across threads at the cost of more fetch "
            "overhead.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--siz-win",
        dest="siz_win",
        type=int,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-sf",
        "--scl_fct",
        dest="scl_fct",
        type=float,
        default=None,
        help=(
            "Scaling factor to apply to the signal (default: %(default)s).\n"
            "\n"
            "A factor multiplies the finished track verbatim, whatever "
            "'--method' produced it.\n"
            "\n"
            "A siQ-ChIP alpha is derived against a ratio of signal types: "
            "equations 5 and 6 for 'frag', 5nd and 6nd for 'norm'.\n"
            "\n"
            "A spike-in alpha is likewise derived against a ratio of signal "
            "types: either 'count' or 'unadj', since the per-bin deposition "
            "difference largely cancels in the division. Earlier spike-in "
            "work used 'count', so prefer it where continuity with those "
            "results matters.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--scl-fct",
        dest="scl_fct",
        type=float,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-uf",
        "--usr_frg",
        dest="usr_frg",
        type=int,
        default=None,
        help=(
            "Fixed fragment length to use instead of read lengths (single-end "
            "alignments) or template lengths (paired-end alignments; default: "
            "%(default)s).\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--usr-frg",
        dest="usr_frg",
        type=int,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-rnf",
        "--report_n_frg",
        dest="report_n_frg",
        nargs="?",
        default=None,
        const=REPORT_DERIVE,
        help=(
            "Write the fragment count 'N' to this file as a single integer on "
            "one line (default: %(default)s). Under '--fil_mask', the line "
            "that names the mask comes first.\n"
            "\n"
            "Given without a path, the file is written beside '--fil_out', "
            "with its extension (and any '.gz') replaced by '.n_frg.txt'. If "
            "'--fil_out' is not used, then an output path must be given.\n"
            "\n"
            "The count covers the fragments the signal path uses, taken from "
            "the same iterator under the same '--usr_frg' and filter "
            "settings, so 'N' is identical for every '--method' as well as in "
            '"report-only mode".\n'
            "\n"
            "For '--method norm', 'N' is the denominator the signal is "
            "divided by, and a '--method frag' track's value column sums to "
            "'N', or to less where '--fil_mask' cuts fragments. Other tracks "
            "do not, and 'N' is counted from the fragments rather than summed "
            "off any track.\n"
            "\n"
            "Without '--fil_out', only the reports are written: '--method' "
            "and '--scl_fct' are then refused, as is '--siz_bin' unless "
            "'--report_n_ovlp' is also given, and '--dp', '--engine', and "
            "'--siz_win' are ignored with a warning.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--report-n-frg",
        dest="report_n_frg",
        nargs="?",
        const=REPORT_DERIVE,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-rno",
        "--report_n_ovlp",
        dest="report_n_ovlp",
        nargs="?",
        default=None,
        const=REPORT_DERIVE,
        help=(
            "Write the fragment-bin overlap count 'L' to this file as a "
            "single integer on one line (default: %(default)s). Under "
            "'--fil_mask', the line that names the mask comes first.\n"
            "\n"
            "Given without a path, the file is written beside '--fil_out', "
            "with its extension (and any '.gz') replaced by '.n_ovlp.txt'. If "
            "'--fil_out' is not used, then an output path must be given.\n"
            "\n"
            "Depends on '--siz_bin' and '--usr_frg', which set how each "
            "fragment is divided and how far it reaches, respectively.\n"
            "\n"
            "Bins are counted once per fragment that touches them, so 'L' "
            "totals the overlaps made by the same fragments counted by 'N' "
            "(see '--report_n_frg' above).\n"
            "\n"
            "A '--method count' track's value column sums to 'L', since every "
            "touched bin holds a whole count. Other tracks do not, and 'L' is "
            "counted from the fragments rather than summed off any track.\n"
            "\n"
            "Without '--fil_out', only the reports are written: '--method' "
            "and '--scl_fct' are then refused, and '--dp', '--engine', and "
            "'--siz_win' are ignored with a warning.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--report-n-ovlp",
        dest="report_n_ovlp",
        nargs="?",
        const=REPORT_DERIVE,
        help=argparse.SUPPRESS,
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
        "-pj",
        "--profile_json",
        "--profile-json",
        dest="profile_json",
        default=None,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-mx",
        "--mode_exec",
        "--mode-exec",
        dest="mode_exec",
        choices=MODE_EXEC_CHOICES,
        default="map",
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-bs",
        "--strat_bed",
        "--strat-bed",
        dest="strat_bed",
        choices=STRAT_BED_CHOICES,
        default="auto",
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-ws",
        "--strat_writer",
        "--strat-writer",
        dest="strat_writer",
        choices=STRAT_WRITER_CHOICES,
        default=None,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-ww",
        "--wrk_writer",
        "--wrk-writer",
        dest="wrk_writer",
        type=int,
        default=None,
        help=argparse.SUPPRESS,
    )

    argv_parse = sys.argv[1:] if argv is None else argv

    if not argv_parse:
        parser.print_help(sys.stderr)
        raise SystemExit(0)

    args = parser.parse_args(argv_parse)
    args.supplied = find_supplied(parser, argv_parse, args)

    return args


def split_mask(
    mask: Mask | None,
    chroms: Iterable[str],
) -> dict[str, Mask | None]:
    """
    Give each chromosome's tasks only that chromosome's part of a mask.
    """

    return {
        chrom: None if mask is None else mask.select_contig(chrom)
        for chrom in chroms
    }


def _is_same_folder(folder_a: str, folder_b: str) -> bool:
    """
    Tell whether two resolved paths lead to one existing folder.
    """

    if folder_a == folder_b:
        return True

    # Two spellings are one folder where the disk ignores letter case.
    return (
        os.path.isdir(folder_a)
        and os.path.isdir(folder_b)
        and os.path.samefile(folder_a, folder_b)
    )


def _check_paths_differ(paths: Mapping[str, str | None]) -> None:
    """
    Refuse two outputs of one run that would replace each other.

    Two names in one folder that differ only by letter case are refused on
    every system, since a disk that ignores case, as on most Macs, holds only
    one of them.

    Parameters
    ----------
    paths : Mapping[str, str | None]
        What to call each output in an error, and its path, or None if it is
        not in use.

    Raises
    ------
    InputError
        If two paths lead to one file, by any spelling or symbolic link, or to
        two names in one folder that differ only by letter case.
    """

    seen: list[tuple[str, str, str, str]] = []

    for label, path in paths.items():
        if path is None:
            continue

        folder, name = os.path.split(os.path.realpath(path))

        for label_a, path_a, folder_a, name_a in seen:
            is_clash = name.casefold() == name_a.casefold() and (
                _is_same_folder(folder, folder_a)
            )

            if not is_clash:
                continue

            if name == name_a:
                raise InputError(
                    f"{label_a} and {label} name the same file, '{path}', so "
                    "one would replace the other; choose another path.",
                )

            raise InputError(
                f"{label_a} and {label} have names that differ only by letter "
                f"case, '{path_a}' and '{path}', so one would replace the "
                "other on a disk that ignores case; choose another name.",
            )

        seen.append((label, path, folder, name))


def _check_mask_paths(
    fil_mask: str,
    outputs: Mapping[str, str | None],
    byproducts: Iterable[str],
) -> None:
    """
    Check a masked run's files before the alignments are read.

    Parameters
    ----------
    fil_mask : str
        Path from '--fil_mask'.
    outputs : Mapping[str, str | None]
        What to call each output in an error, and its path, or None if it is
        not in use.
    byproducts : Iterable[str]
        Paths of the affected zone and the fragment tally.

    Raises
    ------
    InputError
        If the mask is standard input, a folder, a device, or a pipe, if an
        output or a by-product would replace the mask, or as
        '_check_paths_differ' does for the outputs and by-products together.
    OSError
        If the mask is missing, or a by-product cannot be written.
    """

    if fil_mask == "-":
        raise InputError(
            "'--fil_mask -' is not supported; provide a BED path.",
        )

    # A folder, a device, or a pipe exists, so 'check_exists' would call it
    # missing.
    if os.path.exists(fil_mask) and not os.path.isfile(fil_mask):
        kind = "folder" if os.path.isdir(fil_mask) else "device or a pipe"

        raise InputError(
            f"Mask file is a {kind}, not a file: {fil_mask}; provide a BED "
            "path.",
        )

    check_exists(fil_mask, kind="file", label="Mask file")

    paths = {
        **outputs,
        **{f"the by-product '{path}'": path for path in byproducts},
    }

    check_outputs_spare_mask(fil_mask, paths)
    _check_paths_differ(paths)

    for path in byproducts:
        check_writable(path, "file")


def _write_bed(
    args: argparse.Namespace,
    fil_out: str,
    siz_chr_hdr: dict[str, int],
    siz_chr: dict[str, int],
    mask: Mask | None,
    head: str,
    profile: dict | None,
) -> FrgCounts:
    """
    Compute and write fragment-coordinate BED output.

    Parameters
    ----------
    args : argparse.Namespace
        Validated command-line arguments.
    fil_out : str
        Writable BED output path.
    siz_chr_hdr : dict[str, int]
        Alignment-header chromosome lengths in source order.
    siz_chr : dict[str, int]
        Resolved chromosome lengths selected for output.
    mask : Mask | None
        Regions that clip each fragment, or None.
    head : str
        Status line that the file starts with under a mask, or ''.
    profile : dict | None
        Optional mutable execution profile.

    Returns
    -------
    counts : FrgCounts
        Counts of the fragments that the output was made from.

    Raises
    ------
    OSError
        If an explicitly requested indexed strategy cannot read the alignment.
    """

    strat_bed = args.strat_bed

    if strat_bed == "auto":
        if args.threads > 1 and has_idx_aln(
            args.fil_in,
            args.ref_fa,
        ):
            strat_bed = "idx_chrom"
        else:
            strat_bed = "serial"

    if profile is not None:
        profile["strat_bed_resolved"] = strat_bed

    if strat_bed == "serial":
        time_phase = time.perf_counter()
        fragments, counts = parse_bam(
            args.fil_in,
            args.siz_bin,
            args.usr_frg,
            args.ref_fa,
            siz_chr=siz_chr,
            mask=mask,
        )
        record_phase(profile, "parse_bed_fragments", time_phase)

        time_phase = time.perf_counter()
        row_count = write_bed_frg(fragments, fil_out, head)
        record_phase(profile, "write_bed", time_phase)

        if profile is not None:
            profile["n_rows_out"] = row_count
    else:
        time_phase = time.perf_counter()
        check_idx_aln(args.fil_in, args.ref_fa)
        record_phase(
            profile,
            "validate_indexed_bed_alignment",
            time_phase,
        )

        time_phase = time.perf_counter()
        task_chr = [chrom for chrom in siz_chr_hdr if chrom in siz_chr]
        masks = split_mask(mask, task_chr)

        if strat_bed == "idx_chrom":
            tasks = [
                (
                    args.fil_in,
                    chrom,
                    siz_chr,
                    args.usr_frg,
                    args.ref_fa,
                    None,
                    None,
                    args.siz_bin,
                    masks[chrom],
                )
                for chrom in task_chr
            ]
        else:
            tasks = [
                (
                    args.fil_in,
                    chrom,
                    siz_chr,
                    args.usr_frg,
                    args.ref_fa,
                    start,
                    min(
                        start + args.siz_win,
                        siz_chr[chrom],
                    ),
                    args.siz_bin,
                    masks[chrom],
                )
                for chrom in task_chr
                for start in range(
                    0,
                    siz_chr[chrom],
                    args.siz_win,
                )
            ]

        if profile is not None:
            profile["tasks"] = [
                {
                    "task_id": task_id,
                    "kind": "indexed_bed",
                    "strat_bed": strat_bed,
                    "chrom": task[1],
                    "start": task[5],
                    "end": task[6],
                    "chrom_size": int(siz_chr[task[1]]),
                }
                for task_id, task in enumerate(tasks)
            ]
            profile["n_tasks"] = len(tasks)

        record_phase(profile, "build_indexed_bed_tasks", time_phase)
        time_phase = time.perf_counter()

        try:
            results = list(
                iter_task_results(
                    "indexed_bed",
                    collect_bed_idx_task,
                    tasks,
                    args.threads,
                    args.mode_exec,
                    profile["tasks"] if profile is not None else None,
                ),
            )
        except OSError:
            if args.strat_bed != "auto":
                raise

            if profile is not None:
                profile["strat_bed_resolved"] = "serial_fallback"

            fragments, counts = parse_bam(
                args.fil_in,
                args.siz_bin,
                args.usr_frg,
                args.ref_fa,
                siz_chr=siz_chr,
                mask=mask,
            )
            record_phase(profile, "parse_bed_fragments", time_phase)

            time_phase = time.perf_counter()
            row_count = write_bed_frg(fragments, fil_out, head)
            record_phase(profile, "write_bed", time_phase)

            if profile is not None:
                profile["n_rows_out"] = row_count

            return counts

        record_phase(
            profile,
            "receive_indexed_bed_results",
            time_phase,
        )
        summarize_profiles(profile)

        if profile is not None:
            profile["result_payload_bytes"] = sum(
                est_bed_bytes(result) for result in results
            )

        counts = FrgCounts()

        for *_rows, counts_task in results:
            counts.add_counts(counts_task)

        time_phase = time.perf_counter()
        row_count = write_bed_results(results, fil_out, head)
        record_phase(
            profile,
            "merge_sort_write_indexed_bed",
            time_phase,
        )

        if profile is not None:
            profile["n_rows_out"] = row_count

    return counts


def _write_bdg(
    args: argparse.Namespace,
    sig_bin: Any,
    fil_out: str,
    siz_chr: dict[str, int],
    head: str,
    profile: dict | None,
) -> None:
    """
    Write the merged bedGraph signal.

    Parameters
    ----------
    args : argparse.Namespace
        Validated command-line arguments and output strategy.
    sig_bin : Any
        Merged sparse signal container.
    fil_out : str
        Writable bedGraph output path.
    siz_chr : dict[str, int]
        Resolved chromosome lengths keyed by chromosome.
    head : str
        Status line that the file starts with under a mask, or ''.
    profile : dict | None
        Optional mutable execution profile.
    """

    time_phase = time.perf_counter()

    if args.strat_writer == "parallel_ordered":
        write_bdg_par(
            sig_bin,
            fil_out,
            args.siz_bin,
            args.dp,
            siz_chr,
            args.wrk_writer,
            head,
        )
    else:
        write_bdg_sparse(
            sig_bin,
            fil_out,
            args.siz_bin,
            args.dp,
            siz_chr,
            head,
        )

    if profile is not None:
        profile["output_written"] = True
        profile["n_rows_out"] = n_sig_rows(sig_bin)

    record_phase(profile, "write_bedgraph", time_phase)


def _sig_results(
    args: argparse.Namespace,
    siz_chr_hdr: dict[str, int],
    siz_chr: dict[str, int],
    is_len: bool,
    is_norm: bool,
    is_whole: bool,
    mask: Mask | None,
    profile: dict | None,
) -> Iterable[Any]:
    """
    Build indexed worker tasks for a public signal engine.

    Parameters
    ----------
    args : argparse.Namespace
        Validated command-line arguments and public engine selection.
    siz_chr_hdr : dict[str, int]
        Alignment-header chromosome lengths in source order.
    siz_chr : dict[str, int]
        Resolved chromosome lengths selected for signal computation.
    is_len : bool
        Whether signal weights use fragment length.
    is_norm : bool
        Whether signal is normalized by total fragments.
    is_whole : bool
        Whether a fragment deposits one whole count per touched bin.
    mask : Mask | None
        Regions that clip each fragment, or None.
    profile : dict | None
        Optional mutable task and timing profile.

    Returns
    -------
    results : Iterable[Any]
        Ordered worker pairs of a tagged sparse signal result and the
        'FrgCounts' of that task.

    Raises
    ------
    InputError
        If the alignment lacks the index the engines require.
    """

    strategy = ENGINE_STRAT[args.engine]

    time_phase = time.perf_counter()
    check_idx_aln(args.fil_in, args.ref_fa)
    record_phase(profile, "validate_indexed_alignment", time_phase)

    time_phase = time.perf_counter()
    task_chr = [chrom for chrom in siz_chr_hdr if chrom in siz_chr]
    masks = split_mask(mask, task_chr)

    if strategy == "idx_chrom":
        tasks = [
            (
                args.fil_in,
                chrom,
                siz_chr,
                args.usr_frg,
                args.ref_fa,
                None,
                None,
                args.siz_bin,
                is_len or is_norm,
                is_whole,
                masks[chrom],
            )
            for chrom in task_chr
        ]
    else:
        tasks = [
            (
                args.fil_in,
                chrom,
                siz_chr,
                args.usr_frg,
                args.ref_fa,
                start,
                min(
                    start + args.siz_win,
                    siz_chr[chrom],
                ),
                args.siz_bin,
                is_len or is_norm,
                is_whole,
                masks[chrom],
            )
            for chrom in task_chr
            for start in range(
                0,
                siz_chr[chrom],
                args.siz_win,
            )
        ]

    if profile is not None:
        profile["fragments_total"] = None
        profile["tasks"] = [
            {
                "task_id": task_id,
                "kind": strategy,
                "chrom": task[1],
                "start": task[5],
                "end": task[6],
                "chrom_size": int(siz_chr[task[1]]),
                "n_bins": math.ceil(siz_chr[task[1]] / args.siz_bin),
            }
            for task_id, task in enumerate(tasks)
        ]
        profile["n_tasks"] = len(tasks)

    record_phase(profile, "build_tasks", time_phase)

    return iter_task_results(
        strategy,
        calc_sig_idx_fetch_task,
        tasks,
        args.threads,
        args.mode_exec,
        profile["tasks"] if profile is not None else None,
    )


def _check_applicability(
    args: argparse.Namespace,
    fmt_out: str | None,
) -> None:
    """
    Refuse or warn about options that have no effect on this output.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed arguments, with 'supplied' from 'find_supplied()'.
    fmt_out : str | None
        Output format, or None for a report-only run.

    Raises
    ------
    InputError
        For an option that would change the result if it applied, per
        'HELP.PARAMETER.APPLICABILITY'.

    Notes
    -----
    BED output writes fragment coordinates and a report-only run writes only
    counts, so the signal settings do nothing in either; '--siz_bin' still
    sizes the overlap report when that is asked for.
    """

    sup = args.supplied

    if args.fil_mask is None:
        check_opts_apply(
            sup,
            "refuse",
            {"mode_mask": "--mode_mask"},
            "'--fil_mask'",
            "no mask",
        )

    if fmt_out in ("bed", None):
        now = "BED output" if fmt_out == "bed" else "a report-only run"
        opts = {"method": "--method", "scl_fct": "--scl_fct"}
        check_opts_apply(sup, "refuse", opts, "bedGraph output", now)

        if args.report_n_ovlp is None:
            check_opts_apply(
                sup,
                "refuse",
                {"siz_bin": "--siz_bin"},
                "bedGraph output or '--report_n_ovlp'",
                now,
            )

        check_opts_apply(
            sup,
            "warn",
            {"dp": "--dp", "engine": "--engine", "siz_win": "--siz_win"},
            "bedGraph output",
            now,
        )
    elif fmt_out is not None and args.engine == "chrom":
        check_opts_apply(
            sup,
            "warn",
            {"siz_win": "--siz_win"},
            "'--engine window'",
            "'--engine chrom'",
        )

    if args.ref_fa is not None and not args.fil_in.lower().endswith(".cram"):
        check_opts_apply(
            sup,
            "warn",
            {"ref_fa": "--ref_fa"},
            "CRAM input",
            "non-CRAM input",
        )


def _run_bdg(
    args: argparse.Namespace,
    fil_out: str,
    siz_chr_hdr: dict[str, int],
    siz_chr: dict[str, int],
    mask: Mask | None,
    head: str,
    profile: dict | None,
) -> FrgCounts:
    """
    Compute and write bedGraph signal.

    Parameters
    ----------
    args : argparse.Namespace
        Validated command-line arguments, with a canonical method.
    fil_out : str
        Writable bedGraph output path.
    siz_chr_hdr : dict[str, int]
        Alignment-header chromosome lengths in source order.
    siz_chr : dict[str, int]
        Resolved chromosome lengths selected for output.
    mask : Mask | None
        Regions that clip each fragment, or None.
    head : str
        Status line that the file starts with under a mask, or ''.
    profile : dict | None
        Optional mutable execution profile.

    Returns
    -------
    counts : FrgCounts
        Counts of the fragments that the track was made from.
    """

    is_norm = args.method == "norm"

    # The two public engines, 'chrom' and 'window', both map to indexed fetch
    # tasks.
    results = _sig_results(
        args,
        siz_chr_hdr,
        siz_chr,
        args.method == "frag",
        is_norm,
        METHOD_DEPOSIT[args.method] == "whole",
        mask,
        profile,
    )

    # Receive worker results, then merge in the parent process.
    time_collect_merge = time.perf_counter()
    time_phase = time.perf_counter()
    result_list = list(results)
    record_phase(profile, "receive_worker_results", time_phase)
    summarize_profiles(profile)

    time_phase = time.perf_counter()
    (
        combined_signal,
        counts,
        n_bin_pre,
        payload_bytes,
    ) = merge_sig(
        results=result_list,
        siz_bin=args.siz_bin,
        profile=profile,
    )

    record_phase(profile, "parent_merge_results", time_phase)

    time_phase = time.perf_counter()
    apply_sig_adj(
        combined_signal,
        counts.n_frg,
        is_norm,
        args.scl_fct,
        args.method == "cpm",
    )
    record_phase(profile, "apply_sig_adj", time_phase)

    record_phase(profile, "collect_and_merge_results", time_collect_merge)

    if profile is not None:
        profile["fragments_total"] = counts.n_frg
        profile["result_bins_before_merge"] = n_bin_pre
        profile["result_bins_after_merge"] = n_sig_rows(
            combined_signal,
        )
        profile["result_payload_bytes"] = payload_bytes

    _write_bdg(
        args,
        combined_signal,
        fil_out,
        siz_chr,
        head,
        profile,
    )

    return counts


@run_cli
def main(argv: list[str] | None = None) -> int:
    """
    Execute the primary control flow for the script.

    Parameters
    ----------
    argv : list[str] | None
        Optional list of command-line arguments. When None (the default),
        'sys.argv[1:]' is used.

    Returns
    -------
    status : int
        Zero on success after writing binned bedGraph signal or processed
        fragment coordinates to '--fil_out', or 2, through '@run_cli', for
        invalid dimensions, invalid scaling, unsupported output paths, an empty
        column where depth normalization or the counts-per-million closure
        needs a nonzero total, or BAM/CRAM read failures.

    Raises
    ------
    SystemExit
        For help or a parser rejection, which '@run_cli' passes through.

    Notes
    -----
    Verbose argument banners and human-readable failure diagnostics are written
    to stderr.
    """

    time_tot = time.perf_counter()

    args = parse_args(argv)

    if args.fil_in == "-":
        raise SystemExit(
            "'--fil_in -' is not supported; provide a BAM or CRAM path.",
        )

    for flag, path in (
        ("--fil_out", args.fil_out),
        ("--report_n_frg", args.report_n_frg),
        ("--report_n_ovlp", args.report_n_ovlp),
        ("--profile_json", args.profile_json),
    ):
        if path == "-":
            raise SystemExit(
                f"'{flag} -' is not supported; provide an output path.",
            )

    # Neither rule fits argparse: '--fil_out' is optional only in report-only
    # mode, and a hidden hyphen spelling is a separate action that argparse's
    # own 'required' check cannot see. Check the parsed values here instead.
    if args.fil_in is None:
        raise SystemExit(
            "'--fil_in' is required. Supply the BAM or CRAM input path.",
        )

    report_only = args.fil_out is None

    if (
        report_only
        and args.report_n_frg is None
        and args.report_n_ovlp is None
    ):
        raise SystemExit(
            "'--fil_out' is required unless '--report_n_frg' or "
            "'--report_n_ovlp' is given. Supply an output path to write a "
            "track, or a report path to count without writing one.",
        )

    check_exists(args.fil_in, kind="file", label="Alignment file")

    # Only CRAM decoding reads the reference, so an ignored one is not checked.
    if args.ref_fa is not None and args.fil_in.lower().endswith(".cram"):
        check_exists(args.ref_fa, kind="file", label="Reference FASTA")

    if report_only:
        fil_out, fmt_out = None, None
    else:
        with warn_as_note():
            fil_out, fmt_out, _ = validate_output_path(
                args.fil_out,
                ALLOWED_OUTPUT_FORMATS,
            )

        check_writable(fil_out, "file")

    if args.profile_json is not None:
        check_writable(args.profile_json, "file")

    # Resolve before the writability check below, so a path the user left to
    # derivation is validated exactly like one they spelled out.
    args.report_n_frg = resolve_report_path(
        args.report_n_frg,
        fil_out,
        "n_frg",
        "--report_n_frg",
    )
    args.report_n_ovlp = resolve_report_path(
        args.report_n_ovlp,
        fil_out,
        "n_ovlp",
        "--report_n_ovlp",
    )

    for path_report in (args.report_n_frg, args.report_n_ovlp):
        if path_report is not None:
            check_writable(path_report, "file")

    named = {
        "'--fil_out'": fil_out,
        "'--report_n_frg'": args.report_n_frg,
        "'--report_n_ovlp'": args.report_n_ovlp,
        "'--profile_json'": args.profile_json,
    }
    _check_paths_differ(named)

    # The first of these names the by-products of a mask.
    outputs = [
        path
        for path in (fil_out, args.report_n_frg, args.report_n_ovlp)
        if path is not None
    ]

    if fmt_out != "bed":
        if args.strat_writer is None:
            args.strat_writer = "parallel_ordered"

        if args.wrk_writer is None:
            args.wrk_writer = (
                1
                if args.strat_writer == "serial"
                else min(4, os.cpu_count() or 1)
            )
    else:
        if args.strat_writer is None:
            args.strat_writer = "serial"

        if args.wrk_writer is None:
            args.wrk_writer = 1

    _check_applicability(args, fmt_out)

    validate_comparison(args.threads, "ge", 1, "threads", allow_none=False)

    if fmt_out != "bed":
        validate_comparison(
            args.siz_bin,
            "gt",
            0,
            "siz_bin",
            allow_none=False,
        )

        # A track uses '--siz_win' only with the 'window' engine, and always
        # uses '--dp'; a report-only run uses neither.
        if fmt_out is not None and args.engine == "window":
            validate_comparison(
                args.siz_win,
                "gt",
                0,
                "siz_win",
                allow_none=False,
            )

        validate_comparison(
            args.wrk_writer,
            "ge",
            1,
            "wrk_writer",
            allow_none=False,
        )
        validate_comparison(
            args.wrk_writer,
            "le",
            4,
            "wrk_writer",
            allow_none=False,
        )

        if fmt_out is not None:
            validate_comparison(args.dp, "ge", 1, "dp", allow_none=True)

        if args.strat_writer == "serial" and args.wrk_writer != 1:
            raise InputError(
                "'--wrk_writer' must be 1 when '--strat_writer serial'.",
            )
    elif args.strat_bed == "idx_win":
        # Only the hidden windowed BED strategy uses '--siz_win'.
        validate_comparison(
            args.siz_win,
            "gt",
            0,
            "siz_win",
            allow_none=False,
        )

    validate_comparison(args.scl_fct, "gt", 0, "scl_fct", allow_none=True)
    validate_comparison(
        args.usr_frg,
        "gt",
        0,
        "usr_frg",
        allow_none=True,
    )

    if args.fil_mask is not None:
        _check_mask_paths(args.fil_mask, named, list_byproducts(outputs[0]))

    mthd_in = args.method
    args.method = METHOD_CANON[args.method]

    profile = start_profile(args, fil_out, fmt_out)

    if args.verbose:
        with redirect_stdout(sys.stderr):
            print("")
            print("####################################")
            print("## Arguments for 'compute_signal' ##")
            print("####################################")
            print("")
            print("--verbose")
            print(f"--threads  {args.threads}")
            print(f"--fil_in   {args.fil_in}")
            print(f"--ref_fa   {args.ref_fa}")
            print(f"--fil_mask {args.fil_mask}")
            print(f"--mode_mask {args.mode_mask}")
            print(f"--fil_out  {fil_out}")

            if fmt_out == "bed":
                print(f"--usr_frg  {args.usr_frg}")
                print(f"--report_n_frg {args.report_n_frg}")
                print(f"--report_n_ovlp {args.report_n_ovlp}")
                print(
                    "\n\n(BED output mode: signal computation arguments "
                    "ignored)\n",
                )
            else:
                if mthd_in != args.method:
                    mthd_msg = (
                        f"{mthd_in}  (standardized internally to "
                        f"{args.method})"
                    )

                    print(f"--method   {mthd_msg}")
                else:
                    print(f"--method   {args.method}")

                print(f"--siz_bin  {args.siz_bin}")
                print(f"--engine   {args.engine}")
                print(f"--siz_win  {args.siz_win}")
                print(f"--scl_fct  {args.scl_fct}")
                print(f"--usr_frg  {args.usr_frg}")
                print(f"--report_n_frg {args.report_n_frg}")
                print(f"--report_n_ovlp {args.report_n_ovlp}")
                print(f"--dp       {'unset' if args.dp is None else args.dp}")

            print("")
            print("")

    time_phase = time.perf_counter()
    siz_chr_hdr = get_siz_chr(args.fil_in, args.ref_fa)
    siz_chr = resolve_siz_chr(siz_chr_hdr)
    record_phase(profile, "resolve_siz_chr", time_phase)

    if profile is not None:
        profile["n_chrom_sizes"] = len(siz_chr)

    mask = None
    status = None
    head = ""

    if args.fil_mask is not None:
        time_phase = time.perf_counter()
        mask_read = read_mask(args.fil_mask, siz_chr)
        record_phase(profile, "read_mask", time_phase)

        # A mask without rows is no mask.
        if mask_read.intervals:
            mask = mask_read
            status = MaskStatus(digest_mask(mask), args.mode_mask)
            head = status.format_line()

    if report_only:
        time_phase = time.perf_counter()
        counts = FrgCounts()

        # No output needs these alignments, so they are read for the counts.
        counts.n_frg, counts.n_ovlp = count_frgs_and_ovlps(
            iter_aln_frg(
                fil_aln=args.fil_in,
                siz_chr=siz_chr,
                usr_frg=args.usr_frg,
                ref_fa=args.ref_fa,
                mask=mask,
                tally=counts.tally,
            ),
            args.siz_bin,
        )
        record_phase(profile, "count_frgs_and_ovlps", time_phase)
    elif fmt_out == "bed":
        counts = _write_bed(
            args,
            fil_out,
            siz_chr_hdr,
            siz_chr,
            mask,
            head,
            profile,
        )
    else:
        counts = _run_bdg(
            args,
            fil_out,
            siz_chr_hdr,
            siz_chr,
            mask,
            head,
            profile,
        )

    # The reports follow the output that they describe, so a failed run leaves
    # no new report beside an old output.
    for path_report, value, label in (
        (args.report_n_frg, counts.n_frg, "N"),
        (args.report_n_ovlp, counts.n_ovlp, "L"),
    ):
        if path_report is None:
            continue

        with open_out(path_report) as handle:
            handle.write(f"{head}{value}\n")

        if args.verbose:
            print(f"{label} {value} -> {path_report}", file=sys.stderr)

    if profile is not None:
        profile["report_n_frg"] = counts.n_frg
        profile["report_n_ovlp"] = counts.n_ovlp
        profile["phases_s"]["total"] = time.perf_counter() - time_tot
        write_profile(args.profile_json, profile)

    # What lies beside an output is settled once every output is written. Each
    # file is replaced on its own, so a failure from the reports on can leave a
    # new output beside older files, until the run is repeated.
    written = [path for path in named.values() if path is not None]

    if status is not None:
        has_bins = fmt_out == "bedGraph" or args.report_n_ovlp is not None
        write_byproducts(
            outputs[0],
            mask,
            status,
            counts.tally,
            siz_chr,
            args.siz_bin if has_bins else None,
        )
        written.extend(list_byproducts(outputs[0]))

    for path in outputs:
        remove_byproducts(path, status, written)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
