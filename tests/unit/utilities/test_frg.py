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
Test which records become fragments, and how fragments are counted.

Each template of the record-class libraries is named for its class, and the
README of the 'compute_signal' fixtures lists what each class counts as.
"""

from pathlib import Path

import pysam
import pytest

from protocol_chipseq_signal_norm.utilities import utils_frg
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_frg import (
    get_siz_chr,
    iter_aln_frg,
    iter_idx_frg,
    main,
    read_to_frg,
    select_flags,
    sum_frgs,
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


# The settings that a count of fragments uses.
COUNTED = {
    "allow_sec": False,
    "allow_supp": False,
    "allow_qcfail": False,
    "allow_dup": True,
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


@pytest.mark.parametrize("threads", [1, 2, 8])
@pytest.mark.parametrize("suffix", ["bam", "cram"])
@pytest.mark.parametrize("layout", ["pe", "se"])
def test_count_and_length_are_the_same_for_every_thread_count(
    layout: str,
    suffix: str,
    threads: int,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Eight threads then use windows of 101 bp, so that one pair starts on the
    # last base of a window and another on the first base of the next.
    monkeypatch.setattr(utils_frg, "MIN_SIZ_WIN", 101)
    path = str(FIXTURES / suffix / layout / f"classes.{suffix}")
    lengths = [fragment[3] for fragment in list_expected(layout, COUNTED)]

    counted = sum_frgs(path, REF, layout, threads)

    assert counted == (len(lengths), sum(lengths))


@pytest.mark.parametrize(
    ("path", "threads", "n_cpu", "expected"),
    [
        ("bam/pe/classes.bam", 1, 8, []),
        ("bam/pe/classes.bam", 2, 8, [2]),
        ("bam/pe/classes.bam", 16, 1, [1]),
        ("bam/pe/classes.bam", 16, 8, [2]),
        ("bam/no_index/tiny_se.bam", 4, 8, []),
    ],
)
def test_workers_stay_within_what_is_given_and_of_use(
    path: str,
    threads: int,
    n_cpu: int,
    expected: list[int],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    n_worker = []

    class Pool:
        def __init__(self, max_workers: int) -> None:
            n_worker.append(max_workers)

        def __enter__(self) -> "Pool":
            return self

        def __exit__(self, *_: object) -> None:
            return None

        map = staticmethod(map)

    monkeypatch.setattr(utils_frg, "ProcessPoolExecutor", Pool)
    monkeypatch.setattr(utils_frg.os, "cpu_count", lambda: n_cpu)

    n_frg, _ = sum_frgs(str(FIXTURES / path), threads=threads)

    assert n_worker == expected
    assert n_frg == (2 if "tiny" in path else 9)


@pytest.mark.parametrize(
    ("layout", "suffix", "expected"),
    [
        ("pe", "bam", "9\t78.66666666666667\n"),
        ("pe", "cram", "9\t78.66666666666667\n"),
        ("se", "bam", "5\t10\n"),
    ],
)
def test_main_prints_count_and_mean_length(
    layout: str,
    suffix: str,
    expected: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    path = str(FIXTURES / suffix / layout / f"classes.{suffix}")

    assert main([path, layout, "2", REF]) == 0
    assert capsys.readouterr().out == expected


def test_main_prints_no_mean_without_fragments(
    capsys: pytest.CaptureFixture[str],
) -> None:
    path = str(FIXTURES / "bam" / "pe" / "classes.bam")

    assert main([path, "se", "1"]) == 0
    assert capsys.readouterr().out == "0\tNA\n"


@pytest.mark.parametrize("threads", ["1", "2"])
@pytest.mark.parametrize(
    "path", ["bam/pe/none.bam", "bedgraph/ratio_A.bedGraph"]
)
def test_main_refuses_a_file_it_cannot_read(
    path: str,
    threads: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    fil_aln = str(FIXTURES / path)

    assert main([fil_aln, "pe", threads]) == 2

    captured = capsys.readouterr()

    assert captured.out == ""
    assert f"Cannot read '{fil_aln}'" in captured.err
