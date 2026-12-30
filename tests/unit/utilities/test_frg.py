#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_frg.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Test which records become fragments, and with which bounds and length.

Each template of the record-class libraries is named for its class, and the
README of the 'compute_signal' fixtures lists what each class counts as.
"""

from pathlib import Path

import pysam
import pytest

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_frg import (
    get_siz_chr,
    iter_aln_frg,
    iter_idx_frg,
    read_to_frg,
    select_flags,
)

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "compute_signal"
REF = str(FIXTURES / "reference" / "classes.fa")
SIZES = {"I": 1000, "II": 200}

# The fragments of each class, as contig, start, end, and length.
FRAGMENTS = {
    "pe": {
        "normal_first": ("I", 100, 200, 100),
        "normal_second": ("I", 300, 450, 150),
        "normal_other": ("II", 20, 90, 70),
        "length_one": ("I", 610, 611, 1),
        "orphan_forward": ("I", 700, 760, 60),
        "negative_length": ("I", 830, 850, 20),
        "same_strand": ("I", 910, 970, 60),
        "duplicate_first": ("I", 101, 200, 99),
        "duplicate_second": ("I", 302, 450, 148),
        "secondary": ("I", 110, 200, 90),
        "supplementary": ("I", 120, 200, 80),
        "qc_fail": ("I", 130, 200, 70),
    },
    "se": {
        "forward": ("I", 100, 110, 10),
        "reverse": ("I", 200, 210, 10),
        "forward_other": ("II", 20, 30, 10),
        "duplicate_forward": ("I", 300, 310, 10),
        "duplicate_reverse": ("I", 400, 410, 10),
        "secondary": ("I", 500, 510, 10),
        "supplementary": ("I", 600, 610, 10),
        "qc_fail": ("I", 700, 710, 10),
    },
}

# Each setting and the classes that it lets through or keeps out.
CLASSES = {
    "allow_sec": ("secondary",),
    "allow_supp": ("supplementary",),
    "allow_qcfail": ("qc_fail",),
    "allow_dup": (
        "duplicate_first",
        "duplicate_second",
        "duplicate_forward",
        "duplicate_reverse",
    ),
}


def list_expected(layout: str, allowed: dict[str, bool]) -> list[tuple]:
    """
    List the fragments of a library that the settings let through.
    """

    dropped = {
        name
        for setting, names in CLASSES.items()
        if not allowed[setting]
        for name in names
    }

    return sorted(
        fragment
        for name, fragment in FRAGMENTS[layout].items()
        if name not in dropped
    )


@pytest.mark.parametrize("dropped", [None, *CLASSES])
@pytest.mark.parametrize("suffix", ["bam", "cram"])
@pytest.mark.parametrize("layout", ["pe", "se"])
def test_each_class_follows_its_setting(
    layout: str,
    suffix: str,
    dropped: str | None,
) -> None:
    path = str(FIXTURES / suffix / layout / f"classes.{suffix}")
    allowed = {setting: setting != dropped for setting in CLASSES}
    settings = {"ref_fa": REF, "aln_typ": layout, **allowed}

    whole = [piece[:4] for piece in iter_aln_frg(path, **settings)]
    by_contig = [
        piece[:4]
        for chrom in SIZES
        for piece in iter_idx_frg(path, chrom, SIZES, **settings)
    ]

    assert sorted(whole) == list_expected(layout, allowed)
    assert by_contig == whole


def test_defaults_leave_out_only_supplementary_records() -> None:
    allowed = {setting: setting != "allow_supp" for setting in CLASSES}
    path = str(FIXTURES / "bam" / "pe" / "classes.bam")

    fragments = [piece[:4] for piece in iter_aln_frg(path)]

    assert sorted(fragments) == list_expected("pe", allowed)


@pytest.mark.parametrize(
    ("layout", "n_expected"), [("pe", 11), ("se", 1), (None, 12)]
)
def test_layout_keeps_only_its_records(
    layout: str | None,
    n_expected: int,
) -> None:
    path = str(FIXTURES / "bam" / "pe" / "mask.bam")

    pieces = list(iter_aln_frg(path, aln_typ=layout))

    assert len(pieces) == n_expected


@pytest.mark.parametrize("layout", ["paired", ""])
def test_unknown_layout_is_refused(layout: str) -> None:
    with pytest.raises(ValueError, match="'pe', 'se', or None"):
        select_flags(True, False, True, True, layout)


def test_every_flag_is_judged_by_its_bits() -> None:
    bits, wanted = select_flags(False, False, True, False, "pe")

    for flag in range(4096):
        kept = bool(flag & 1) and not flag & (4 | 256 | 512 | 2048)

        assert (flag & bits == wanted) is kept


@pytest.mark.parametrize(
    ("length", "expected"),
    [
        (-1, None),
        (0, None),
        (1, ("I", 600, 601, 1)),
        (100, ("I", 600, 700, 100)),
    ],
)
def test_pair_needs_a_positive_length(
    length: int,
    expected: tuple[str, int, int, int] | None,
) -> None:
    read = pysam.AlignedSegment()
    read.flag = 99
    read.reference_id = 0
    read.next_reference_id = 0
    read.reference_start = 600
    read.template_length = length

    assert read_to_frg(read, lambda _: "I", SIZES) == expected


def test_sizes_come_from_the_open_file_by_default() -> None:
    path = str(FIXTURES / "bam" / "pe" / "classes.bam")

    assert get_siz_chr(path) == SIZES
    assert list(iter_aln_frg(path)) == list(iter_aln_frg(path, SIZES))


def test_contig_without_a_size_is_refused() -> None:
    path = str(FIXTURES / "bam" / "pe" / "classes.bam")

    with pytest.raises(InputError, match="Chromosome 'II' is missing"):
        list(iter_aln_frg(path, {"I": 1000}))
