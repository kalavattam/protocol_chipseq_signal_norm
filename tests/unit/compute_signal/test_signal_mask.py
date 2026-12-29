#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_signal_mask.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Test 'compute_signal' under a clipping mask, through the command's 'main'.

Expected values are worked out one base at a time from the fragments and
regions below, which restate the 'mask' library and 'regions.bed' of the
fixture recipe, so they share no code with the package.
"""

import hashlib
import os
import shutil
from collections import Counter
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.cli import compute_signal
from protocol_chipseq_signal_norm.cli.compute_signal import main
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_mask import Piece

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "compute_signal"
FIL_BAM = FIXTURES / "bam" / "pe" / "mask.bam"
MASKS = FIXTURES / "mask"
REGIONS = MASKS / "accepted" / "regions.bed"
EMPTY = MASKS / "accepted" / "empty.bed"

SIZES = {"I": 1005, "II": 200}
FRAGMENTS = [
    ("I", 50, 150),
    ("I", 60, 120),
    ("I", 180, 260),
    ("I", 290, 330),
    ("I", 390, 480),
    ("I", 402, 418),
    ("I", 410, 435),
    ("I", 600, 700),
    ("I", 800, 810),
    ("I", 960, 1005),
    ("II", 20, 90),
    ("II", 20, 60),
]
INTERVALS = [
    ("I", 103, 107),
    ("I", 208, 212),
    ("I", 303, 305),
    ("I", 306, 308),
    ("I", 400, 420),
    ("I", 440, 460),
    ("I", 795, 812),
    ("I", 1001, 1003),
    ("II", 150, 160),
]
MASKED = {
    (chrom, base)
    for chrom, start, end in INTERVALS
    for base in range(start, end)
}

METHODS = ("unadj", "frag", "norm", "count", "cpm")
LAYOUTS = {
    "chrom": ["--engine", "chrom"],
    "window": ["--engine", "window", "--siz_win", "35"],
    "chrom-threads": ["--engine", "chrom", "--threads", "2"],
    "window-threads": [
        "--engine",
        "window",
        "--siz_win",
        "35",
        "--threads",
        "2",
    ],
}
BED_LAYOUTS = {
    "serial": ["--strat_bed", "serial"],
    "idx-chrom": ["--strat_bed", "idx_chrom"],
    "idx-win": ["--strat_bed", "idx_win", "--siz_win", "35"],
    "threads": ["--threads", "2"],
}
RECORDS = ("mask.tsv", "mask_frg.tsv", "mask_zone.bed")


def list_kept() -> list[tuple[str, int, list[int]]]:
    """
    List each fragment's contig, full length, and bases outside the mask.
    """

    kept = [
        (
            chrom,
            end - start,
            [
                base
                for base in range(start, end)
                if (chrom, base) not in MASKED
            ],
        )
        for chrom, start, end in FRAGMENTS
    ]

    return [fragment for fragment in kept if fragment[2]]


def count_expected(siz_bin: int) -> tuple[int, int]:
    """
    Count the kept fragments, and the bins that each one touches.
    """

    kept = list_kept()
    n_ovlp = sum(len({base // siz_bin for base in row[2]}) for row in kept)

    return len(kept), n_ovlp


def build_track(method: str, siz_bin: int) -> dict[tuple[str, int], float]:
    """
    Build the expected track of one method, keyed by contig and bin start.
    """

    track: Counter[tuple[str, int]] = Counter()
    n_frg, n_ovlp = count_expected(siz_bin)

    for chrom, length, bases in list_kept():
        if method in ("count", "cpm"):
            bins = sorted({base // siz_bin for base in bases})
            weight = 1.0 if method == "count" else 1e6 / n_ovlp
        else:
            bins = [base // siz_bin for base in bases]
            weight = {
                "unadj": 1.0,
                "frag": 1.0 / length,
                "norm": 1.0 / length / n_frg,
            }[method]

        for idx in bins:
            track[chrom, idx * siz_bin] += weight

    return dict(track)


def read_track(path: Path) -> dict[tuple[str, int], float]:
    """
    Read a bedGraph track, keyed by contig and bin start.
    """

    rows = [line.split("\t") for line in path.read_text().splitlines()]

    return {(row[0], int(row[1])): float(row[3]) for row in rows}


def run_signal(*arguments: object, fil_in: Path = FIL_BAM) -> None:
    """
    Run the command on the 'mask' library, which must succeed.
    """

    argv = ["--fil_in", str(fil_in), *(str(value) for value in arguments)]

    assert main(argv) == 0


def list_names(folder: Path) -> list[str]:
    """
    List the files in a folder.
    """

    return sorted(entry.name for entry in folder.iterdir())


@pytest.mark.parametrize("siz_bin", [1, 10, 25, 30])
@pytest.mark.parametrize("layout", ["chrom", "window"])
@pytest.mark.parametrize("method", METHODS)
def test_masked_track_holds_the_unmasked_bases(
    tmp_path: Path,
    method: str,
    layout: str,
    siz_bin: int,
) -> None:
    fil_out = tmp_path / "track.bedGraph"

    run_signal(
        "--fil_out",
        fil_out,
        "--fil_mask",
        REGIONS,
        "--method",
        method,
        "--siz_bin",
        siz_bin,
        *LAYOUTS[layout],
    )

    assert read_track(fil_out) == pytest.approx(
        build_track(method, siz_bin),
        rel=1e-12,
    )


@pytest.mark.parametrize("method", METHODS)
def test_masked_track_is_the_same_on_several_threads(
    tmp_path: Path,
    method: str,
) -> None:
    for layout, options in LAYOUTS.items():
        run_signal(
            "--fil_out",
            tmp_path / f"{layout}.bedGraph",
            "--fil_mask",
            REGIONS,
            "--method",
            method,
            "--dp",
            "12",
            *options,
        )

    want = (tmp_path / "chrom.bedGraph").read_bytes()

    assert want

    for layout in LAYOUTS:
        assert (tmp_path / f"{layout}.bedGraph").read_bytes() == want


@pytest.mark.parametrize("siz_bin", [1, 10, 25, 30])
def test_masked_reports_count_a_fragment_once(
    tmp_path: Path,
    siz_bin: int,
) -> None:
    run_signal(
        "--report_n_frg",
        tmp_path / "a.n_frg.txt",
        "--report_n_ovlp",
        tmp_path / "a.n_ovlp.txt",
        "--fil_mask",
        REGIONS,
        "--siz_bin",
        siz_bin,
    )
    n_frg, n_ovlp = count_expected(siz_bin)

    assert (tmp_path / "a.n_frg.txt").read_text() == f"{n_frg}\n"
    assert (tmp_path / "a.n_ovlp.txt").read_text() == f"{n_ovlp}\n"


def test_masked_bed_has_one_row_per_piece_in_every_layout(
    tmp_path: Path,
) -> None:
    rows = []

    for chrom, length, bases in list_kept():
        edges = [i for i, base in enumerate(bases) if base - 1 not in bases]

        for first, last in zip(edges, [*edges[1:], len(bases)], strict=True):
            rows.append((chrom, bases[first], bases[last - 1] + 1, length))

    want = "".join(
        f"{chrom}\t{start}\t{end}\t{length}\n"
        for chrom, start, end, length in sorted(rows)
    )

    for layout, options in BED_LAYOUTS.items():
        fil_out = tmp_path / f"{layout}.bed"
        run_signal("--fil_out", fil_out, "--fil_mask", REGIONS, *options)

        assert fil_out.read_text() == want, layout


def test_masked_extended_fragments_agree_across_layouts(
    tmp_path: Path,
) -> None:
    # With '--usr_frg 60', the reverse single-end read at 800-810 covers
    # 750-810, so its window owns bases to its left, some of them masked.
    for layout in ("chrom", "window"):
        run_signal(
            "--fil_out",
            tmp_path / f"{layout}.bedGraph",
            "--fil_mask",
            REGIONS,
            "--usr_frg",
            "60",
            "--method",
            "count",
            "--report_n_ovlp",
            *LAYOUTS[layout],
        )

    track = read_track(tmp_path / "chrom.bedGraph")

    assert track == read_track(tmp_path / "window.bedGraph")
    assert track["I", 750] == 1.0
    assert ("I", 800) not in track
    assert sum(track.values()) == int(
        (tmp_path / "chrom.n_ovlp.txt").read_text(),
    )


def test_masked_frag_track_closes_on_the_masked_deposit(
    tmp_path: Path,
) -> None:
    fil_out = tmp_path / "track.bedGraph"
    run_signal("--fil_out", fil_out, "--fil_mask", REGIONS, "--method", "frag")

    # The deposit lost inside the mask, over the fragments that are kept.
    lost = sum(1.0 - len(bases) / length for _, length, bases in list_kept())
    n_frg, _n_ovlp = count_expected(10)

    assert sum(read_track(fil_out).values()) == pytest.approx(
        n_frg - lost,
        rel=1e-12,
    )


def test_masked_fragment_past_the_contig_closes_on_its_bases(
    tmp_path: Path,
) -> None:
    fil_out = tmp_path / "track.bedGraph"
    run_signal(
        "--fil_out",
        fil_out,
        "--fil_mask",
        REGIONS,
        "--method",
        "frag",
        "--usr_frg",
        "60",
        "--siz_bin",
        "5",
    )
    track = read_track(fil_out)
    deposit = sum(
        value
        for (chrom, start), value in track.items()
        if chrom == "I" and start >= 960
    )

    # The fragment starts at 960 and is taken as 60 bp long, of which 45 lie in
    # the contig and 2 of those in the mask.
    assert deposit == pytest.approx(43 / 60, rel=1e-12)


@pytest.mark.parametrize("siz_bin", [1, 10, 30])
@pytest.mark.parametrize("threads", [1, 2])
@pytest.mark.parametrize("method", METHODS)
def test_empty_mask_changes_no_other_file(
    tmp_path: Path,
    method: str,
    threads: int,
    siz_bin: int,
) -> None:
    for name, options in (("plain", []), ("empty", ["--fil_mask", EMPTY])):
        folder = tmp_path / name
        folder.mkdir()
        run_signal(
            "--fil_out",
            folder / "a.bedGraph.gz",
            "--method",
            method,
            "--siz_bin",
            siz_bin,
            "--threads",
            threads,
            "--report_n_frg",
            "--report_n_ovlp",
            *options,
        )

    names = ["a.bedGraph.gz", "a.n_frg.txt", "a.n_ovlp.txt"]

    assert list_names(tmp_path / "plain") == names
    assert list_names(tmp_path / "empty") == sorted(
        [*names, *(f"a.{record}" for record in RECORDS)],
    )

    for name in names:
        plain = (tmp_path / "plain" / name).read_bytes()

        assert (tmp_path / "empty" / name).read_bytes() == plain


@pytest.mark.parametrize("layout", BED_LAYOUTS)
def test_empty_mask_changes_no_bed_row(tmp_path: Path, layout: str) -> None:
    run_signal("--fil_out", tmp_path / "plain.bed", *BED_LAYOUTS[layout])
    run_signal(
        "--fil_out",
        tmp_path / "empty.bed",
        "--fil_mask",
        EMPTY,
        *BED_LAYOUTS[layout],
    )

    plain = (tmp_path / "plain.bed").read_bytes()

    assert plain
    assert (tmp_path / "empty.bed").read_bytes() == plain


def test_masked_run_records_its_mask(tmp_path: Path) -> None:
    digest = hashlib.sha256(REGIONS.read_bytes()).hexdigest()

    run_signal("--fil_out", tmp_path / "a.bedGraph", "--fil_mask", REGIONS)

    assert (tmp_path / "a.mask.tsv").read_text() == (
        f"sha256\tmode\n{digest}\tclip\n"
    )

    rows = (tmp_path / "a.mask_frg.tsv").read_text().splitlines()

    assert [tuple(row.split("\t")) for row in rows] == [
        ("chrom", "start", "end", "n_removed", "n_clipped"),
        ("I", "103", "107", "0", "2"),
        ("I", "208", "212", "0", "1"),
        ("I", "303", "305", "0", "1"),
        ("I", "306", "308", "0", "1"),
        ("I", "400", "420", "1", "2"),
        ("I", "440", "460", "0", "1"),
        ("I", "795", "812", "1", "0"),
        ("I", "1001", "1003", "0", "1"),
        ("II", "150", "160", "0", "0"),
        ("total", "", "", "2", "7"),
    ]


@pytest.mark.parametrize("siz_bin", [1, 10, 30])
def test_zone_lists_regions_and_partly_masked_bins(
    tmp_path: Path,
    siz_bin: int,
) -> None:
    run_signal(
        "--fil_out",
        tmp_path / "a.bedGraph",
        "--fil_mask",
        REGIONS,
        "--siz_bin",
        siz_bin,
    )
    want = [(*interval, "masked") for interval in INTERVALS]

    for chrom, size in SIZES.items():
        for start in range(0, size, siz_bin):
            end = min(start + siz_bin, size)
            n_masked = sum(
                (chrom, base) in MASKED for base in range(start, end)
            )

            if 0 < n_masked < end - start:
                want.append((chrom, start, end, "partial"))

    rows = (tmp_path / "a.mask_zone.bed").read_text().splitlines()

    assert rows == ["\t".join(map(str, row)) for row in sorted(want)]


@pytest.mark.parametrize(
    ("options", "has_bins"),
    [
        pytest.param([], False, id="bed"),
        pytest.param(["--report_n_ovlp"], True, id="bed-with-overlaps"),
    ],
)
def test_zone_of_bed_output_lists_bins_only_when_it_has_them(
    tmp_path: Path,
    options: list[str],
    has_bins: bool,
) -> None:
    fil_out = tmp_path / "a.bed"
    run_signal("--fil_out", fil_out, "--fil_mask", REGIONS, *options)

    zone = (tmp_path / "a.mask_zone.bed").read_text()

    assert ("partial" in zone) == has_bins


def test_each_report_elsewhere_gets_a_sidecar(tmp_path: Path) -> None:
    run_signal(
        "--fil_out",
        tmp_path / "a.bedGraph",
        "--report_n_frg",
        tmp_path / "b.n_frg.txt",
        "--fil_mask",
        REGIONS,
    )

    assert list_names(tmp_path) == [
        "a.bedGraph",
        "a.mask.tsv",
        "a.mask_frg.tsv",
        "a.mask_zone.bed",
        "b.mask.tsv",
        "b.n_frg.txt",
    ]


@pytest.mark.parametrize(
    ("name", "text"),
    [
        ("beyond_end", "past the end of 'I'"),
        ("blank", "is blank"),
        ("chr_prefix", "it uses 'I'"),
        ("few_fields", "at least 3"),
        ("filtered_contig", "'Mito'"),
        ("indented_header", "whitespace before '#'"),
        ("many", "line 5 in"),
        ("negative", "'-5'"),
        ("non_integer", "'100.5'"),
        ("not_utf8", "utf-8"),
        ("other_digit", "'١00'"),
        ("reversed", "empty or reversed"),
        ("superscript_digit", "'1²'"),
        ("unknown_contig", "'III'"),
        ("whitespace", "is blank"),
        ("zero_length", "empty or reversed"),
        ("missing", "Mask file not found"),
    ],
)
def test_bad_mask_is_refused_before_any_output(
    tmp_path: Path,
    run_refused: Callable[..., str],
    name: str,
    text: str,
) -> None:
    message = run_refused(
        main,
        [
            "--fil_in",
            str(FIL_BAM),
            "--fil_out",
            str(tmp_path / "a.bedGraph"),
            "--report_n_frg",
            "--fil_mask",
            str(MASKS / "refused" / f"{name}.bed"),
        ],
    )

    assert text in message
    assert list_names(tmp_path) == []


def test_mask_from_standard_input_is_refused(
    tmp_path: Path,
    run_refused: Callable[..., str],
) -> None:
    message = run_refused(
        main,
        [
            "--fil_in",
            str(FIL_BAM),
            "--fil_out",
            str(tmp_path / "a.bedGraph"),
            "--fil_mask",
            "-",
        ],
    )

    assert "'--fil_mask -' is not supported" in message


@pytest.mark.parametrize("flag", ["--mode_mask", "--mode-mask", "-mm"])
def test_mode_without_a_mask_is_refused(
    tmp_path: Path,
    run_refused: Callable[..., str],
    flag: str,
) -> None:
    message = run_refused(
        main,
        [
            "--fil_in",
            str(FIL_BAM),
            "--fil_out",
            str(tmp_path / "a.bedGraph"),
            flag,
            "clip",
        ],
    )

    assert message.startswith("'--mode_mask' is for '--fil_mask'")
    assert list_names(tmp_path) == []


@pytest.mark.parametrize("link", ["same", "relative", "symlink", "hardlink"])
@pytest.mark.parametrize(
    "flag",
    ["--fil_out", "--report_n_frg", "--report_n_ovlp", "--profile_json"],
)
def test_output_that_names_the_mask_is_refused(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    run_refused: Callable[..., str],
    flag: str,
    link: str,
) -> None:
    fil_mask = tmp_path / "regions.bed"
    shutil.copyfile(REGIONS, fil_mask)  # fixture-perturbation: outputs name it
    path_out: Path | str = fil_mask

    if link == "relative":
        monkeypatch.chdir(tmp_path)
        path_out = "./regions.bed"
    elif link == "symlink":
        path_out = tmp_path / "link.bed"
        path_out.symlink_to(fil_mask)
    elif link == "hardlink":
        path_out = tmp_path / "link.bed"
        os.link(fil_mask, path_out)

    argv = ["--fil_in", str(FIL_BAM), "--fil_mask", str(fil_mask)]

    if flag != "--fil_out":
        argv.extend(["--fil_out", str(tmp_path / "a.bedGraph")])

    message = run_refused(main, [*argv, flag, str(path_out)])

    assert f"'{flag}' names the mask itself" in message
    assert fil_mask.read_bytes() == REGIONS.read_bytes()
    assert not (tmp_path / "a.bedGraph").exists()


@pytest.mark.parametrize("record", RECORDS)
def test_record_that_would_replace_the_mask_is_refused(
    tmp_path: Path,
    run_refused: Callable[..., str],
    record: str,
) -> None:
    fil_mask = tmp_path / f"a.{record}"
    shutil.copyfile(REGIONS, fil_mask)  # fixture-perturbation: outputs name it

    message = run_refused(
        main,
        [
            "--fil_in",
            str(FIL_BAM),
            "--fil_out",
            str(tmp_path / "a.bedGraph"),
            "--fil_mask",
            str(fil_mask),
        ],
    )

    assert "names the mask itself" in message
    assert fil_mask.read_bytes() == REGIONS.read_bytes()


def test_record_that_a_named_output_would_replace_is_refused(
    tmp_path: Path,
    run_refused: Callable[..., str],
) -> None:
    message = run_refused(
        main,
        [
            "--fil_in",
            str(FIL_BAM),
            "--fil_out",
            str(tmp_path / "a.bedGraph"),
            "--report_n_frg",
            str(tmp_path / "a.mask.tsv"),
            "--fil_mask",
            str(REGIONS),
        ],
    )

    assert "'--report_n_frg' names a file that the mask's records use" in (
        message
    )
    assert list_names(tmp_path) == []


@pytest.mark.parametrize("report", ["--report_n_frg", "--report_n_ovlp"])
@pytest.mark.parametrize("first_mask", [None, EMPTY])
def test_masked_track_is_not_written_beside_other_reports(
    tmp_path: Path,
    run_refused: Callable[..., str],
    report: str,
    first_mask: Path | None,
) -> None:
    fil_out = tmp_path / "a.bedGraph"
    first = [] if first_mask is None else ["--fil_mask", first_mask]
    run_signal("--fil_out", fil_out, report, *first)

    before = {path: path.read_bytes() for path in tmp_path.iterdir()}

    message = run_refused(
        main,
        [
            "--fil_in",
            str(FIL_BAM),
            "--fil_out",
            str(fil_out),
            "--fil_mask",
            str(REGIONS),
        ],
    )

    assert "was not made under this mask and mode" in message
    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before


def test_failed_masked_run_leaves_no_record(
    tmp_path: Path,
    run_refused: Callable[..., str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fail_partway(**_settings: object) -> Iterator[Piece]:
        yield "I", 50, 150, 100, None
        raise InputError("bad read")

    fil_out = tmp_path / "a.bedGraph"
    run_signal("--fil_out", fil_out)
    monkeypatch.setattr(compute_signal, "iter_aln_frg", fail_partway)

    message = run_refused(
        main,
        [
            "--fil_in",
            str(FIL_BAM),
            "--fil_out",
            str(fil_out),
            "--fil_mask",
            str(REGIONS),
        ],
    )

    assert "bad read" in message
    assert list_names(tmp_path) == ["a.bedGraph"]


def test_same_mask_can_run_again_beside_its_reports(tmp_path: Path) -> None:
    arguments = [
        "--fil_out",
        tmp_path / "a.bedGraph",
        "--fil_mask",
        REGIONS,
        "--report_n_frg",
    ]
    run_signal(*arguments)
    before = {path: path.read_bytes() for path in tmp_path.iterdir()}
    run_signal(*arguments)

    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before
