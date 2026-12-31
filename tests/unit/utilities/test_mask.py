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
Test the mask reader, the clipping of one fragment, and the mask status.
"""

import hashlib
import io
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_io import open_in
from protocol_chipseq_signal_norm.utilities.utils_mask import (
    Mask,
    MaskStatus,
    MaskTally,
    check_same_mask,
    clip_fragment,
    digest_mask,
    list_zone,
    load_mask,
    parse_status,
    read_mask,
    read_status,
    skip_status,
    trim_shared_bins,
)

ROOT = Path(__file__).resolve().parents[3]
MASKS = ROOT / "tests" / "fixtures" / "compute_signal" / "mask"
SIZES = {"I": 1005, "II": 200}

ACCEPTED = {
    "abutting": [("I", 100, 400)],
    "comments": [("I", 100, 200)],
    "crlf": [("I", 100, 200), ("I", 300, 400)],
    "empty": [],
    "other": [("I", 600, 700)],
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


@pytest.mark.parametrize(
    ("name", "has_hint"),
    [("many", True), ("unknown_contig", True), ("reversed", False)],
)
def test_read_mask_names_the_sizes_option_once_for_unknown_contigs(
    name: str,
    has_hint: bool,
) -> None:
    with pytest.raises(InputError) as caught:
        read_mask(str(MASKS / "refused" / f"{name}.bed"), SIZES)

    assert str(caught.value).count("'--chr_siz'") == int(has_hint)


def test_load_mask_keeps_the_rows_of_the_file_and_the_whole_status() -> None:
    path = str(MASKS / "species" / "both.bed")
    path_siz = str(MASKS / "species" / "both.sizes")
    whole = read_mask(path, {**SIZES, "SP_I": 500, "SP_II": 300})

    mask, status = load_mask(path, "clip", SIZES, path_siz)

    assert mask == read_mask(str(MASKS / "accepted" / "regions.bed"), SIZES)
    assert status == MaskStatus(digest_mask(whole), "clip")


def test_load_mask_gives_the_files_of_two_species_one_status() -> None:
    path = str(MASKS / "species" / "both.bed")
    path_siz = str(MASKS / "species" / "both.sizes")

    main, status_main = load_mask(path, "clip", SIZES, path_siz)
    spike, status_spike = load_mask(
        path,
        "clip",
        {"SP_I": 500, "SP_II": 300},
        path_siz,
    )

    assert status_main == status_spike
    assert main is not None
    assert spike is not None
    assert list(spike.iter_intervals()) == [
        ("SP_I", 10, 50),
        ("SP_II", 100, 200),
    ]
    assert not set(main.intervals) & set(spike.intervals)


def test_load_mask_takes_a_mask_without_rows_as_none() -> None:
    path = str(MASKS / "accepted" / "empty.bed")

    assert load_mask(path, "clip", SIZES) == (None, None)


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


def test_digest_is_of_the_merged_regions() -> None:
    want = hashlib.sha256(b"I\t100\t400\n").hexdigest()

    for name in ("abutting", "overlapping"):
        path = MASKS / "accepted" / f"{name}.bed"

        assert digest_mask(read_mask(str(path), SIZES)) == want


def test_status_line_reads_back_as_written() -> None:
    status = MaskStatus("0" * 64, "clip")
    line = status.format_line()

    assert line == f"# mask sha256={'0' * 64} mode=clip\n"
    assert parse_status(line, "a.bed") == status


@pytest.mark.parametrize(
    "line",
    ["", "I\t0\t10\t1\n", "# comment\n", "#mask\n", "track name=mask\n"],
)
def test_a_line_that_is_no_status_means_unmasked(line: str) -> None:
    assert parse_status(line, "a.bed") is None


@pytest.mark.parametrize(
    "rest",
    [
        "",
        "ed regions",
        f" sha256={'0' * 63} mode=clip",
        f" sha256={'A' * 64} mode=clip",
        f" sha256={'0' * 64} mode=other",
        f" sha256={'0' * 64}",
        f" sha256={'0' * 64} mode=clip extra",
        f" mode=clip sha256={'0' * 64}",
    ],
)
def test_a_malformed_status_is_refused(rest: str) -> None:
    with pytest.raises(InputError) as caught:
        parse_status(f"# mask{rest}\n", "a.bed")

    assert str(caught.value).startswith("line 1 in 'a.bed' starts with")


def test_status_of_standard_input_leaves_every_line(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    status = MaskStatus("0" * 64, "clip")
    text = f"{status.format_line()}I\t0\t10\t1\n"
    monkeypatch.setattr("sys.stdin", io.StringIO(text))

    assert read_status("-") == status
    assert read_status("-") == status

    with open_in("-") as handle:
        assert "".join(handle) == text


def test_status_of_empty_standard_input(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr("sys.stdin", io.StringIO(""))

    assert read_status("-") is None

    with open_in("-") as handle:
        assert list(handle) == []


def test_check_same_mask_returns_the_shared_status() -> None:
    paths = [str(MASKS / "accepted" / f"{name}.bed") for name in ACCEPTED]

    assert check_same_mask(paths) is None
    assert check_same_mask([]) is None


@pytest.mark.parametrize(
    ("skp_pfx", "want"),
    [
        (("#", "track"), ("#", "track")),
        (("track",), ("track", "# mask")),
        ((), ("# mask",)),
    ],
)
def test_skip_status_adds_only_a_prefix_that_is_missing(
    skp_pfx: tuple[str, ...],
    want: tuple[str, ...],
) -> None:
    assert skip_status(skp_pfx, MaskStatus("0" * 64, "clip")) == want
    assert skip_status(skp_pfx, None) == skp_pfx
