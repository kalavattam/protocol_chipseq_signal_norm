#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_mask.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Test the mask reader, the clipping of one fragment, and the mask's records.
"""

from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_mask import (
    Mask,
    MaskTally,
    clip_fragment,
    derive_base,
    list_zone,
    read_mask,
    read_sidecar,
    trim_shared_bins,
    write_sidecar,
)

ROOT = Path(__file__).resolve().parents[3]
MASKS = ROOT / "tests" / "fixtures" / "compute_signal" / "mask"
SIZES = {"I": 1005, "II": 200}

ACCEPTED = {
    "abutting": [("I", 100, 400)],
    "comments": [("I", 100, 200)],
    "crlf": [("I", 100, 200), ("I", 300, 400)],
    "empty": [],
    "overlapping": [("I", 100, 400)],
    "unsorted": [("I", 100, 200), ("I", 500, 600), ("II", 50, 60)],
}

# What each refused mask's message must say, after the line it names.
REFUSED = {
    "beyond_end": (1, "ends at 1006, past the end of 'I' (1005 bp)."),
    "blank": (2, "is blank; blank lines are not allowed."),
    "chr_prefix": (1, "which the run does not use; it uses 'I'."),
    "few_fields": (1, "has 2 tab-separated fields; a mask row needs at"),
    "filtered_contig": (1, "contig 'Mito', which the run does not use."),
    "indented_header": (1, "starts with whitespace before '#'"),
    "negative": (1, "has coordinates '-5' and '100'"),
    "non_integer": (1, "has coordinates '100.5' and '200'"),
    "other_digit": (1, "has coordinates '١00' and '200'"),
    "reversed": (1, "is empty or reversed: start 200, end 100."),
    "superscript_digit": (1, "has coordinates '1²' and '200'"),
    "unknown_contig": (1, "contig 'III', which the run does not use."),
    "whitespace": (2, "is blank; blank lines are not allowed."),
    "zero_length": (1, "is empty or reversed: start 100, end 100."),
}


def make_mask(*intervals: tuple[int, int]) -> Mask:
    """
    Build a mask on 'I' from sorted, disjoint intervals.
    """

    starts = [start for start, _end in intervals]
    ends = [end for _start, end in intervals]

    return Mask({"I": (starts, ends)})


@pytest.mark.parametrize("name", ACCEPTED)
def test_read_mask_returns_the_union_of_its_rows(name: str) -> None:
    mask = read_mask(str(MASKS / "accepted" / f"{name}.bed"), SIZES)

    assert list(mask.iter_intervals()) == ACCEPTED[name]


def test_read_mask_reads_gzip_as_plain() -> None:
    plain = MASKS / "accepted" / "regions.bed"

    assert read_mask(f"{plain}.gz", SIZES) == read_mask(str(plain), SIZES)


@pytest.mark.parametrize("name", REFUSED)
def test_read_mask_refuses_a_bad_row(name: str) -> None:
    path = MASKS / "refused" / f"{name}.bed"
    number, text = REFUSED[name]

    with pytest.raises(InputError) as caught:
        read_mask(str(path), SIZES)

    message = str(caught.value)

    assert message.startswith(f"line {number} in '{path}' ")
    assert text in message


def test_read_mask_names_every_bad_row_on_one_line() -> None:
    path = MASKS / "refused" / "many.bed"

    with pytest.raises(InputError) as caught:
        read_mask(str(path), SIZES)

    message = str(caught.value)

    assert "\n" not in message
    assert [n for n in range(1, 6) if f"line {n} in " in message] == [
        1,
        3,
        4,
        5,
    ]


def test_read_mask_chains_a_decoding_error() -> None:
    with pytest.raises(InputError) as caught:
        read_mask(str(MASKS / "refused" / "not_utf8.bed"), SIZES)

    assert isinstance(caught.value.__cause__, UnicodeDecodeError)


def test_read_mask_lets_a_missing_file_propagate(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        read_mask(str(tmp_path / "missing.bed"), SIZES)


@pytest.mark.parametrize(
    "intervals",
    [
        pytest.param([(30, 40), (10, 20)], id="unsorted"),
        pytest.param([(10, 20), (15, 30)], id="overlapping"),
        pytest.param([(10, 20), (20, 30)], id="abutting"),
        pytest.param([(20, 20)], id="empty-interval"),
    ],
)
def test_mask_keeps_a_broken_invariant_apart_from_bad_input(
    intervals: list[tuple[int, int]],
) -> None:
    with pytest.raises(ValueError, match="sorted") as caught:
        make_mask(*intervals)

    assert not isinstance(caught.value, InputError)


@pytest.mark.parametrize(
    ("intervals", "pieces"),
    [
        pytest.param([(0, 40)], [(50, 150, None)], id="clear"),
        pytest.param([(40, 50)], [(50, 150, None)], id="abuts-start"),
        pytest.param([(150, 160)], [(50, 150, None)], id="abuts-end"),
        pytest.param([(40, 60)], [(60, 150, None)], id="clipped-start"),
        pytest.param([(140, 160)], [(50, 140, None)], id="clipped-end"),
        pytest.param([(50, 150)], [], id="removed"),
        pytest.param([(40, 160)], [], id="inside"),
        pytest.param(
            [(100, 110)],
            [(50, 100, None), (110, 150, 100)],
            id="cut-in-two",
        ),
        pytest.param(
            [(40, 60), (80, 90), (100, 110), (145, 200)],
            [(60, 80, None), (90, 100, 80), (110, 145, 100)],
            id="cut-in-three-and-clipped",
        ),
    ],
)
def test_clip_fragment_keeps_the_bases_outside(
    intervals: list[tuple[int, int]],
    pieces: list[tuple[int, int, int | None]],
) -> None:
    observed = clip_fragment(("I", 50, 150, 170), make_mask(*intervals))

    assert observed == [
        ("I", start, end, 170, end_prev) for start, end, end_prev in pieces
    ]


def test_clip_fragment_ignores_another_contig() -> None:
    observed = clip_fragment(("II", 50, 150, 100), make_mask((0, 200)))

    assert observed == [("II", 50, 150, 100, None)]


def test_tally_counts_a_fragment_once_per_interval_and_once_in_all() -> None:
    mask = make_mask((60, 70), (80, 90), (200, 300))
    tally = MaskTally()

    # The fragment at 70-80 abuts two regions and touches neither.
    for start, end in ((50, 100), (70, 80), (85, 120), (210, 220)):
        clip_fragment(("I", start, end, end - start), mask, tally)

    assert tally.list_rows(mask) == [
        ("I", 60, 70, 0, 1),
        ("I", 80, 90, 0, 2),
        ("I", 200, 300, 1, 0),
        ("total", None, None, 1, 2),
    ]


@pytest.mark.parametrize(
    ("pieces", "trimmed"),
    [
        pytest.param(
            [(50, 103, None), (107, 150, 103)],
            [(50, 103), (110, 150)],
            id="region-inside-one-bin",
        ),
        pytest.param(
            [(50, 103, None), (105, 106, 103), (108, 150, 106)],
            [(50, 103), (110, 150)],
            id="middle-piece-inside-the-bin",
        ),
        pytest.param(
            [(50, 108, None), (112, 150, 108)],
            [(50, 108), (112, 150)],
            id="region-across-a-bin-edge",
        ),
        pytest.param(
            [(50, 100, None), (105, 150, 100)],
            [(50, 100), (105, 150)],
            id="piece-ends-at-a-bin-edge",
        ),
        pytest.param(
            [(50, 103, None), (107, 150, None)],
            [(50, 103), (107, 150)],
            id="two-fragments",
        ),
    ],
)
def test_trim_shared_bins_leaves_each_bin_to_one_piece(
    pieces: list[tuple[int, int, int | None]],
    trimmed: list[tuple[int, int]],
) -> None:
    stream = [("I", start, end, 100, prev) for start, end, prev in pieces]

    observed = [
        (start, end)
        for _chrom, start, end, _length, _prev in trim_shared_bins(stream, 10)
    ]

    assert observed == trimmed


def test_list_zone_names_regions_and_partly_masked_bins() -> None:
    mask = make_mask((103, 105), (106, 108), (400, 420), (1001, 1005))

    # Bin 100-110 holds two regions and is listed once; 400-420 fills its bins;
    # the last bin, 1000-1005, is 5 bp wide.
    assert list_zone(mask, SIZES, 10) == [
        ("I", 100, 110, "partial"),
        ("I", 103, 105, "masked"),
        ("I", 106, 108, "masked"),
        ("I", 400, 420, "masked"),
        ("I", 1000, 1005, "partial"),
        ("I", 1001, 1005, "masked"),
    ]


def test_list_zone_without_bins_lists_only_regions() -> None:
    assert list_zone(make_mask((103, 107)), SIZES, None) == [
        ("I", 103, 107, "masked"),
    ]


@pytest.mark.parametrize(
    ("path", "base"),
    [
        ("d/a.bedGraph", "d/a"),
        ("d/a.b.bedGraph.gz", "d/a.b"),
        ("d/a.bed.GZ", "d/a"),
        ("d/a.n_frg.txt", "d/a"),
        ("d/a.n_ovlp.txt", "d/a"),
        ("d/counts.txt", "d/counts"),
    ],
)
def test_derive_base_is_shared_by_a_track_and_its_reports(
    path: str,
    base: str,
) -> None:
    assert derive_base(path) == base


def test_sidecar_reads_back_as_written(tmp_path: Path) -> None:
    path = str(tmp_path / "a.mask.tsv")
    write_sidecar(path, "ab12", "clip")

    assert read_sidecar(path) == ("ab12", "clip")


def test_read_sidecar_refuses_another_table() -> None:
    # Any table without the sidecar's two columns will do.
    path = MASKS / "accepted" / "regions.bed"

    with pytest.raises(InputError, match="not a mask sidecar"):
        read_sidecar(str(path))
