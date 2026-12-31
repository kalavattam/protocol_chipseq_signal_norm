#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_mask_status.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Test the mask status that masked files carry, and the commands that read it.

Each status expected below is worked out from the regions as written here, so
it shares no code with the package.
"""

import errno
import gzip
import hashlib
import io
import os
import subprocess
import sys
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import IO

import pytest

from protocol_chipseq_signal_norm.cli import (
    compute_input_floor,
    compute_pseudo,
    compute_pseudo_deeptools,
    compute_signal,
    compute_signal_ratio,
    merge_bins_bdg,
    sum_bdg,
)
from protocol_chipseq_signal_norm.utilities import utils_io, utils_mask

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "compute_signal"
FIL_BAM = FIXTURES / "bam" / "pe" / "mask.bam"
MASKS = FIXTURES / "mask"
REGIONS = MASKS / "accepted" / "regions.bed"
OTHER = MASKS / "accepted" / "other.bed"
EMPTY = MASKS / "accepted" / "empty.bed"
MALFORMED = MASKS / "status" / "malformed.bedGraph"

ROWS_REGIONS = (
    "I\t103\t107\nI\t208\t212\nI\t303\t305\nI\t306\t308\nI\t400\t420\n"
    "I\t440\t460\nI\t795\t812\nI\t1001\t1003\nII\t150\t160\n"
)
SHA_REGIONS = hashlib.sha256(ROWS_REGIONS.encode()).hexdigest()
SHA_OTHER = hashlib.sha256(b"I\t600\t700\n").hexdigest()
LINE_REGIONS = f"# mask sha256={SHA_REGIONS} mode=clip"
LINE_OTHER = f"# mask sha256={SHA_OTHER} mode=clip"

# Sums of value times width in an 'unadj' track of 'mask.bam', in 10-bp bins,
# and its two counts. 'other.bed' removes one fragment, which fills ten bins.
SUM_UNMASKED = 6735
SUM_REGIONS = 5805
SUM_OTHER = SUM_UNMASKED - 10 * 10 * 10
COUNTS_UNMASKED = ("12", "69")
COUNTS_REGIONS = ("10", "61")

PSEUDO = {
    "protocol": (compute_pseudo.main, ("--method", "edger")),
    "deeptools": (compute_pseudo_deeptools.main, ()),
}

Refuse = Callable[..., str]


def build_argv(*arguments: object) -> list[str]:
    """
    Spell a command's arguments as strings.
    """

    return [str(value) for value in arguments]


def run_signal(*arguments: object) -> None:
    """
    Run 'compute_signal' on the 'mask' library, in its default 10-bp bins.
    """

    argv = build_argv("--fil_in", FIL_BAM, *arguments)

    assert compute_signal.main(argv) == 0


def read_lines(path: Path) -> list[str]:
    """
    Read a plain or gzip file as lines.
    """

    data = path.read_bytes()

    if path.suffix == ".gz":
        data = gzip.decompress(data)

    return data.decode().splitlines()


def sum_track(path: Path) -> float:
    """
    Sum a track's values, each times the width of its row.
    """

    rows = [
        line.split("\t")
        for line in read_lines(path)
        if not line.startswith("#")
    ]

    return sum(float(row[3]) * (int(row[2]) - int(row[1])) for row in rows)


def list_names(folder: Path) -> list[str]:
    """
    List the files in a folder.
    """

    return sorted(entry.name for entry in folder.iterdir())


def list_byproducts(name: str) -> list[str]:
    """
    List the names of the two by-products of an output.
    """

    return [f"{name}.mask_frg.tsv", f"{name}.mask_zone.bed"]


def make_track(path: Path, mask: Path | None, method: str = "count") -> Path:
    """
    Write one track of the 'mask' library, under a mask or none.
    """

    options = [] if mask is None else ["--fil_mask", mask]
    run_signal("--fil_out", path, "--method", method, *options)

    return path


def test_every_masked_file_states_its_mask(tmp_path: Path) -> None:
    run_signal(
        "--fil_out",
        tmp_path / "a.bedGraph.gz",
        "--report_n_frg",
        "--report_n_ovlp",
        "--fil_mask",
        REGIONS,
    )
    run_signal("--fil_out", tmp_path / "a.bed", "--fil_mask", REGIONS)

    for name in (
        "a.bedGraph.gz",
        "a.bedGraph.gz.mask_zone.bed",
        "a.bed",
        "a.bed.mask_zone.bed",
        "a.n_frg.txt",
        "a.n_ovlp.txt",
    ):
        lines = read_lines(tmp_path / name)

        assert lines[0] == LINE_REGIONS, name
        assert not any(line.startswith("#") for line in lines[1:]), name

    assert read_lines(tmp_path / "a.n_frg.txt")[1:] == [COUNTS_REGIONS[0]]
    assert read_lines(tmp_path / "a.n_ovlp.txt")[1:] == [COUNTS_REGIONS[1]]
    assert list_names(tmp_path) == sorted(
        [
            "a.bed",
            "a.bedGraph.gz",
            "a.n_frg.txt",
            "a.n_ovlp.txt",
            *list_byproducts("a.bed"),
            *list_byproducts("a.bedGraph.gz"),
        ],
    )


def test_masked_tally_states_its_mask_in_every_row(tmp_path: Path) -> None:
    make_track(tmp_path / "a.bedGraph", REGIONS)

    lines = read_lines(tmp_path / "a.bedGraph.mask_frg.tsv")
    header, *rows = [line.split("\t") for line in lines]

    assert header == [
        "chrom",
        "start",
        "end",
        "n_removed",
        "n_clipped",
        "mask_sha256",
        "mode",
    ]
    assert len(rows) == 10
    assert rows[-1][:3] == ["total", "", ""]
    assert {tuple(row[5:]) for row in rows} == {(SHA_REGIONS, "clip")}


@pytest.mark.parametrize("layout", [[], ["--strat_writer", "serial"]])
@pytest.mark.parametrize("name", ["a.bedGraph", "a.bedGraph.gz"])
def test_each_track_writer_starts_with_the_line(
    tmp_path: Path,
    name: str,
    layout: list[str],
) -> None:
    path = tmp_path / name
    run_signal(
        "--fil_out",
        path,
        "--fil_mask",
        REGIONS,
        "--method",
        "unadj",
        *layout,
    )

    assert read_lines(path)[0] == LINE_REGIONS
    assert sum_track(path) == SUM_REGIONS


@pytest.mark.parametrize("strat", ["serial", "idx_chrom"])
def test_each_bed_writer_starts_with_the_line(
    tmp_path: Path,
    strat: str,
) -> None:
    path = tmp_path / "a.bed"
    run_signal("--fil_out", path, "--fil_mask", REGIONS, "--strat_bed", strat)

    assert read_lines(path)[0] == LINE_REGIONS


def test_unmasked_rerun_of_a_masked_track(tmp_path: Path) -> None:
    # Case 1 (P4).
    path = make_track(tmp_path / "a.bedGraph", REGIONS, "unadj")
    make_track(path, None, "unadj")

    assert sum_track(path) == SUM_UNMASKED
    assert not read_lines(path)[0].startswith("#")
    assert list_names(tmp_path) == ["a.bedGraph"]


def test_unmasked_reports_are_refused_with_a_masked_track(
    tmp_path: Path,
    run_refused: Refuse,
) -> None:
    # Case 2.
    fil_out = tmp_path / "a.bedGraph"
    reports = ("--report_n_frg", "--report_n_ovlp")
    run_signal("--fil_out", fil_out, *reports, "--fil_mask", REGIONS)
    run_signal("--fil_out", fil_out, *reports)
    run_signal("--fil_out", fil_out, "--fil_mask", REGIONS)

    paths = [fil_out, tmp_path / "a.n_frg.txt", tmp_path / "a.n_ovlp.txt"]

    assert read_lines(paths[0])[0] == LINE_REGIONS
    assert read_lines(paths[1]) == [COUNTS_UNMASKED[0]]
    assert read_lines(paths[2]) == [COUNTS_UNMASKED[1]]

    message = run_refused(utils_mask.main, build_argv(*paths))

    assert f"'{paths[0]}' (sha256={SHA_REGIONS} mode=clip)" in message
    assert f"'{paths[1]}' (no mask)" in message
    assert f"'{paths[2]}' (no mask)" in message


def test_unmasked_track_is_refused_with_masked_reports(
    tmp_path: Path,
    run_refused: Refuse,
) -> None:
    # Case 3.
    fil_out = tmp_path / "a.bedGraph"
    reports = ("--report_n_frg", "--report_n_ovlp")
    run_signal("--fil_out", fil_out, *reports, "--fil_mask", REGIONS)
    run_signal("--fil_out", fil_out)

    path = tmp_path / "a.n_frg.txt"

    assert read_lines(path) == [LINE_REGIONS, COUNTS_REGIONS[0]]
    assert "(no mask)" in run_refused(
        utils_mask.main,
        build_argv(fil_out, path),
    )


def test_reports_alone_beside_a_masked_track(
    tmp_path: Path,
    run_refused: Refuse,
) -> None:
    # Case 4.
    fil_out = make_track(tmp_path / "a.bedGraph", REGIONS)
    path = tmp_path / "a.n_frg.txt"
    run_signal("--report_n_frg", path)

    assert read_lines(path) == [COUNTS_UNMASKED[0]]
    assert list_names(tmp_path) == sorted(
        ["a.bedGraph", "a.n_frg.txt", *list_byproducts("a.bedGraph")],
    )
    assert "(no mask)" in run_refused(
        utils_mask.main,
        build_argv(fil_out, path),
    )


def test_two_tracks_with_one_base_name_state_their_own_mask(
    tmp_path: Path,
) -> None:
    # Cases 5 (P1) and 6 (P2).
    plain = make_track(tmp_path / "a.bedGraph", None)
    packed = make_track(tmp_path / "a.bedGraph.gz", REGIONS)

    assert not read_lines(plain)[0].startswith("#")
    assert read_lines(packed)[0] == LINE_REGIONS

    make_track(plain, OTHER)

    assert read_lines(plain)[0] == LINE_OTHER
    assert read_lines(packed)[0] == LINE_REGIONS

    for path, line in ((plain, LINE_OTHER), (packed, LINE_REGIONS)):
        zone = tmp_path / f"{path.name}.mask_zone.bed"

        assert read_lines(zone)[0] == line


@pytest.mark.parametrize("name", ["regions.bed.gz", "regions_split.bed"])
def test_the_same_regions_are_the_same_mask(tmp_path: Path, name: str) -> None:
    # Case 7.
    fil_out = tmp_path / "a.bedGraph"
    run_signal("--fil_out", fil_out, "--report_n_frg", "--fil_mask", REGIONS)
    before = {path: path.read_bytes() for path in tmp_path.iterdir()}
    run_signal(
        "--fil_out",
        fil_out,
        "--report_n_frg",
        "--fil_mask",
        MASKS / "accepted" / name,
    )

    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before


def test_a_mask_without_rows_is_no_mask(tmp_path: Path) -> None:
    # Case 9.
    fil_out = tmp_path / "a.bedGraph"
    run_signal("--fil_out", fil_out, "--report_n_frg")
    before = {path: path.read_bytes() for path in tmp_path.iterdir()}
    run_signal("--fil_out", fil_out, "--report_n_frg", "--fil_mask", EMPTY)

    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before


def test_a_mask_without_rows_removes_the_byproducts(tmp_path: Path) -> None:
    fil_out = make_track(tmp_path / "a.bedGraph", REGIONS)
    make_track(fil_out, EMPTY)

    assert list_names(tmp_path) == ["a.bedGraph"]


@pytest.mark.parametrize("first", [None, REGIONS])
@pytest.mark.parametrize("second", [None, REGIONS, OTHER])
def test_failed_write_leaves_the_old_files(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    run_refused: Refuse,
    first: Path | None,
    second: Path | None,
) -> None:
    # Case 10 (P3).
    def fail(*_arguments: object, **_options: object) -> None:
        raise OSError("no space left")

    fil_out = make_track(tmp_path / "a.bedGraph", first)
    before = {path: path.read_bytes() for path in tmp_path.iterdir()}
    monkeypatch.setattr(compute_signal, "write_bdg_par", fail)
    options = [] if second is None else ["--fil_mask", second]

    message = run_refused(
        compute_signal.main,
        build_argv("--fil_in", FIL_BAM, "--fil_out", fil_out, *options),
    )

    assert "no space left" in message
    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before


def test_two_runs_at_once_leave_a_track_that_states_its_mask(
    tmp_path: Path,
) -> None:
    # Case 11. Whichever run lands last, the line and the values agree.
    fil_out = tmp_path / "a.bedGraph"
    command = [sys.executable, "-m", compute_signal.__name__]
    environ = {**os.environ, "PYTHONPATH": str(ROOT / "src")}
    sums = {LINE_REGIONS: SUM_REGIONS, LINE_OTHER: SUM_OTHER}

    for _ in range(3):
        runs = [
            subprocess.Popen(
                [
                    *command,
                    *build_argv("--fil_in", FIL_BAM, "--fil_out", fil_out),
                    *build_argv("--method", "unadj", "--fil_mask", mask),
                ],
                env=environ,
            )
            for mask in (REGIONS, OTHER)
        ]

        assert [run.wait() for run in runs] == [0, 0]
        assert sum_track(fil_out) == sums[read_lines(fil_out)[0]]


def test_the_line_goes_with_a_renamed_or_gzipped_track(tmp_path: Path) -> None:
    # Case 12.
    moved = tmp_path / "moved.bedGraph"
    make_track(tmp_path / "a.bedGraph", REGIONS).rename(moved)
    packed = make_track(tmp_path / "b.bedGraph.gz", REGIONS)

    for path in (moved, packed):
        status = utils_mask.read_status(str(path))

        assert status == (SHA_REGIONS, "clip")


def test_masked_track_through_a_link(
    tmp_path: Path,
    run_refused: Refuse,
) -> None:
    # Case 13.
    real, link = tmp_path / "real", tmp_path / "link"
    real.mkdir()
    link.mkdir()
    run_signal("--fil_out", real / "a.bedGraph", "--report_n_frg")
    (link / "a.bedGraph").symlink_to(real / "a.bedGraph")
    make_track(link / "a.bedGraph", REGIONS)

    assert read_lines(real / "a.bedGraph")[0] == LINE_REGIONS
    assert read_lines(real / "a.n_frg.txt") == [COUNTS_UNMASKED[0]]

    run_refused(
        utils_mask.main,
        build_argv(real / "a.bedGraph", real / "a.n_frg.txt"),
    )


@pytest.mark.parametrize("mask_b", [None, OTHER])
@pytest.mark.parametrize("options", [(), ("--skp_pfx", "track")])
def test_ratio_refuses_two_masks(
    tmp_path: Path,
    run_refused: Refuse,
    mask_b: Path | None,
    options: tuple[str, ...],
) -> None:
    # Case 14.
    fil_a = make_track(tmp_path / "ip.bedGraph.gz", REGIONS, "norm")
    fil_b = make_track(tmp_path / "in.bedGraph", mask_b, "norm")
    fil_out = tmp_path / "ratio.bedGraph"

    message = run_refused(
        compute_signal_ratio.main,
        build_argv(
            "--fil_A",
            fil_a,
            "--fil_B",
            fil_b,
            "--fil_out",
            fil_out,
            *options,
        ),
    )
    label_b = f"sha256={SHA_OTHER} mode=clip" if mask_b else "no mask"

    assert f"'{fil_a}' (sha256={SHA_REGIONS} mode=clip)" in message
    assert f"'{fil_b}' ({label_b})" in message
    assert not fil_out.exists()


@pytest.mark.parametrize("options", [(), ("--skp_pfx", "track")])
def test_ratio_of_one_mask_states_it(
    tmp_path: Path,
    options: tuple[str, ...],
) -> None:
    fil_a = make_track(tmp_path / "ip.bedGraph", REGIONS, "norm")
    fil_b = make_track(tmp_path / "in.bedGraph.gz", REGIONS, "norm")
    fil_out = tmp_path / "ratio.bedGraph"

    status = compute_signal_ratio.main(
        build_argv(
            "--fil_A",
            fil_a,
            "--fil_B",
            fil_b,
            "--fil_out",
            fil_out,
            "--track",
            *options,
        ),
    )

    assert status == 0

    for path in (fil_out, tmp_path / "ratio.track.bedGraph"):
        line, *rows = read_lines(path)

        assert line == LINE_REGIONS
        assert {row.split("\t")[3] for row in rows} == {"1"}


@pytest.mark.parametrize("mask", [None, REGIONS])
def test_ratio_notes_a_typed_floor_on_masked_tracks(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    mask: Path | None,
) -> None:
    fil_a = make_track(tmp_path / "ip.bedGraph", mask)
    fil_out = tmp_path / "ratio.bedGraph"
    capsys.readouterr()

    status = compute_signal_ratio.main(
        build_argv(
            "--fil_A",
            fil_a,
            "--fil_B",
            fil_a,
            "--fil_out",
            fil_out,
            "--dep_min",
            2,
        ),
    )
    values = {
        tuple(row.split("\t")[:2]): float(row.split("\t")[3])
        for row in read_lines(fil_a)
        if not row.startswith("#")
    }
    ratios = {
        tuple(row.split("\t")[:2]): float(row.split("\t")[3])
        for row in read_lines(fil_out)
        if not row.startswith("#")
    }

    assert status == 0
    assert ("Note: '--dep_min'" in capsys.readouterr().err) == bool(mask)
    assert ratios == {key: val / max(val, 2) for key, val in values.items()}


@pytest.mark.parametrize("mask", [None, EMPTY, REGIONS])
@pytest.mark.parametrize("factor", [None, 1, 2])
def test_track_notes_the_mask_of_a_typed_factor(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    mask: Path | None,
    factor: int | None,
) -> None:
    opts_mask = () if mask is None else ("--fil_mask", mask)
    opts_factor = () if factor is None else ("--scl_fct", factor)
    fil_out = tmp_path / "a.bedGraph"

    status = compute_signal.main(
        build_argv("--fil_in", FIL_BAM, "--fil_out", fil_out)
        + build_argv("--method", "unadj", "--siz_bin", 10)
        + build_argv(*opts_mask, *opts_factor),
    )
    err = capsys.readouterr().err
    noted = mask == REGIONS and factor is not None
    total = SUM_REGIONS if mask == REGIONS else SUM_UNMASKED

    assert status == 0
    assert ("Note: '--scl_fct'" in err) == noted
    assert (f"sha256={SHA_REGIONS} mode=clip" in err) == noted
    assert sum_track(fil_out) == total * (factor or 1)


@pytest.mark.parametrize("mask", [None, REGIONS])
@pytest.mark.parametrize("factor", [None, "2", "1:2", "1:1"])
def test_ratio_notes_the_mask_of_a_typed_factor(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    mask: Path | None,
    factor: str | None,
) -> None:
    fil_a = make_track(tmp_path / "ip.bedGraph", mask)
    opts_factor = () if factor is None else ("--scl_fct", factor)
    fil_out = tmp_path / "ratio.bedGraph"
    capsys.readouterr()

    status = compute_signal_ratio.main(
        build_argv("--fil_A", fil_a, "--fil_B", fil_a, "--fil_out", fil_out)
        + build_argv("--skip_00", "pre_scale", *opts_factor),
    )
    err = capsys.readouterr().err
    noted = mask is not None and factor in ("2", "1:2")
    ratios = {
        float(row.split("\t")[3])
        for row in read_lines(fil_out)
        if not row.startswith("#")
    }

    assert status == 0
    assert ("Note: '--scl_fct'" in err) == noted
    assert (f"sha256={SHA_REGIONS} mode=clip" in err) == noted
    assert ratios == {{"2": 2.0, "1:2": 0.5}.get(factor, 1.0)}


@pytest.mark.parametrize("options", [(), ("--skp_pfx", "")])
@pytest.mark.parametrize("source", ["path", "stdin"])
def test_merge_copies_the_line_once(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    source: str,
    options: tuple[str, ...],
) -> None:
    # Case 15.
    fil_in = make_track(tmp_path / "a.bedGraph", REGIONS)
    fil_out = tmp_path / "a_merged.bedGraph"

    if source == "stdin":
        monkeypatch.setattr("sys.stdin", io.StringIO(fil_in.read_text()))

    status = merge_bins_bdg.main(
        build_argv(
            "--fil_in",
            "-" if source == "stdin" else fil_in,
            "--fil_out",
            fil_out,
            *options,
        ),
    )
    line, *rows = read_lines(fil_out)

    assert status == 0
    assert line == LINE_REGIONS
    assert rows
    assert not any(row.startswith("#") for row in rows)


@pytest.mark.parametrize("source", ["path", "stdin"])
@pytest.mark.parametrize("options", [(), ("--skp_pfx", "track")])
def test_floor_refuses_to_count_pieces(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    run_refused: Refuse,
    options: tuple[str, ...],
    source: str,
) -> None:
    # Case 16.
    fil_in = tmp_path / "frg.bed"
    run_signal("--fil_out", fil_in, "--fil_mask", REGIONS)
    argv = ["--fil_in", fil_in]

    if source == "stdin":
        monkeypatch.setattr("sys.stdin", io.StringIO(fil_in.read_text()))
        argv = ["--fil_in", "-", "--fmt_in", "bed"]

    message = run_refused(
        compute_input_floor.main,
        build_argv(
            "--mode",
            "frag",
            *argv,
            "--siz_bin",
            10,
            "--siz_gen",
            1205,
            *options,
        ),
    )

    assert f"sha256={SHA_REGIONS} mode=clip" in message
    assert "pieces of fragments" in message


@pytest.mark.parametrize("source", ["path", "stdin"])
def test_floor_counts_an_unmasked_bed(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    source: str,
) -> None:
    fil_in = tmp_path / "frg.bed"
    run_signal("--fil_out", fil_in)
    argv = ["--fil_in", fil_in]

    if source == "stdin":
        monkeypatch.setattr("sys.stdin", io.StringIO(fil_in.read_text()))
        argv = ["--fil_in", "-", "--fmt_in", "bed"]

    capsys.readouterr()
    options = ["--siz_bin", 10, "--siz_gen", 1205]

    status = compute_input_floor.main(
        build_argv("--mode", "frag", *argv, *options),
    )

    assert status == 0
    assert float(capsys.readouterr().out) == pytest.approx(
        12 * 10 / 1205 / (1 - 10 / 1205),
        rel=1e-3,
    )


def test_masked_run_replaces_an_unmasked_set(tmp_path: Path) -> None:
    # Case 20.
    fil_out = tmp_path / "a.bedGraph.gz"
    reports = ("--report_n_frg", "--report_n_ovlp")
    run_signal("--fil_out", fil_out, *reports)
    run_signal("--fil_out", fil_out, *reports, "--fil_mask", REGIONS)

    paths = [fil_out, tmp_path / "a.n_frg.txt", tmp_path / "a.n_ovlp.txt"]

    assert [read_lines(path)[0] for path in paths] == [LINE_REGIONS] * 3
    assert utils_mask.main(build_argv(*paths)) == 0


def test_mask_is_opened_once(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    opened = []
    open_real = open

    def open_counted(
        file: object,
        *arguments: object,
        **options: object,
    ) -> IO:
        opened.append(str(file))

        return open_real(file, *arguments, **options)

    monkeypatch.setattr("builtins.open", open_counted)
    make_track(tmp_path / "a.bedGraph", REGIONS)

    assert opened.count(str(REGIONS)) == 1


@pytest.mark.parametrize("name", ["a.bed", "a.bed.mask_zone.bed"])
def test_a_masked_output_is_not_a_mask(
    tmp_path: Path,
    run_refused: Refuse,
    name: str,
) -> None:
    run_signal("--fil_out", tmp_path / "a.bed", "--fil_mask", REGIONS)
    fil_mask = tmp_path / name

    message = run_refused(
        compute_signal.main,
        build_argv(
            "--fil_in",
            FIL_BAM,
            "--fil_out",
            tmp_path / "b.bedGraph",
            "--fil_mask",
            fil_mask,
        ),
    )

    assert f"'{fil_mask}'" in message
    assert "was itself made under a mask" in message
    assert not (tmp_path / "b.bedGraph").exists()


@pytest.mark.parametrize(
    ("flag_a", "flag_b"),
    [
        ("--fil_out", "--report_n_frg"),
        ("--fil_out", "--report_n_ovlp"),
        ("--fil_out", "--profile_json"),
        ("--report_n_frg", "--report_n_ovlp"),
        ("--report_n_frg", "--profile_json"),
        ("--report_n_ovlp", "--profile_json"),
    ],
)
@pytest.mark.parametrize("link", ["same", "relative", "symlink"])
@pytest.mark.parametrize("mask", [None, REGIONS])
def test_two_outputs_with_one_path_are_refused(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    run_refused: Refuse,
    flag_a: str,
    flag_b: str,
    link: str,
    mask: Path | None,
) -> None:
    path_a = tmp_path / "a.bedGraph"
    path_b: Path | str = path_a

    if link == "relative":
        monkeypatch.chdir(tmp_path)
        path_b = "./a.bedGraph"
    elif link == "symlink":
        path_b = tmp_path / "b.bedGraph"
        path_b.symlink_to(path_a)

    argv = ["--fil_in", FIL_BAM, flag_a, path_a, flag_b, path_b]

    if flag_a != "--fil_out":
        argv.extend(["--fil_out", tmp_path / "c.bedGraph"])

    if mask is not None:
        argv.extend(["--fil_mask", mask])

    message = run_refused(compute_signal.main, build_argv(*argv))

    assert f"'{flag_a}' and '{flag_b}' name the same file" in message
    assert not path_a.exists()
    assert not (tmp_path / "c.bedGraph").exists()


@pytest.mark.parametrize(
    ("flag_a", "name_a", "flag_b", "name_b", "mask"),
    [
        ("--report_n_frg", "r.txt", "--report_n_ovlp", "R.txt", None),
        ("--report_n_frg", "r.txt", "--report_n_ovlp", "R.txt", REGIONS),
        ("--report_n_frg", "r.txt", "--profile_json", "r.TXT", None),
        ("--fil_out", "c.bedGraph", "--report_n_frg", "C.BEDGRAPH", None),
    ],
)
def test_two_outputs_whose_names_differ_only_by_case_are_refused(
    tmp_path: Path,
    run_refused: Refuse,
    flag_a: str,
    name_a: str,
    flag_b: str,
    name_b: str,
    mask: Path | None,
) -> None:
    argv = ["--fil_in", FIL_BAM, "--fil_out", tmp_path / "c.bedGraph"]
    argv.extend([flag_a, tmp_path / name_a, flag_b, tmp_path / name_b])

    if mask is not None:
        argv.extend(["--fil_mask", mask])

    message = run_refused(compute_signal.main, build_argv(*argv))

    assert f"'{flag_a}' and '{flag_b}' have names that differ only" in message
    assert f"'{tmp_path / name_a}' and '{tmp_path / name_b}'" in message
    assert "letter case" in message
    assert list_names(tmp_path) == []


def test_an_output_that_differs_from_a_byproduct_only_by_case_is_refused(
    tmp_path: Path,
    run_refused: Refuse,
) -> None:
    path = tmp_path / "A.bedGraph.mask_zone.bed"
    argv = ["--fil_in", FIL_BAM, "--fil_out", tmp_path / "a.bedGraph"]
    argv.extend(["--report_n_frg", path, "--fil_mask", REGIONS])

    message = run_refused(compute_signal.main, build_argv(*argv))

    assert "'--report_n_frg' and the by-product" in message
    assert "differ only by letter case" in message
    assert list_names(tmp_path) == []


def test_names_that_differ_only_by_case_may_be_in_two_folders(
    tmp_path: Path,
) -> None:
    for name in ("one", "two"):
        (tmp_path / name).mkdir()

    paths = [tmp_path / "one" / "r.txt", tmp_path / "two" / "R.txt"]
    run_signal("--report_n_frg", paths[0], "--report_n_ovlp", paths[1])

    assert [read_lines(path) for path in paths] == [
        [count] for count in COUNTS_UNMASKED
    ]


def test_folders_that_differ_only_by_case_are_compared_on_disk(
    tmp_path: Path,
    run_refused: Refuse,
) -> None:
    (tmp_path / "WT").mkdir()
    is_one_folder = (tmp_path / "wt").exists()
    paths = [tmp_path / "WT" / "r.txt", tmp_path / "wt" / "r.txt"]
    argv = ["--report_n_frg", paths[0], "--report_n_ovlp", paths[1]]

    if is_one_folder:
        message = run_refused(
            compute_signal.main,
            build_argv("--fil_in", FIL_BAM, *argv),
        )

        assert "name the same file" in message
        assert not paths[0].exists()
    else:
        (tmp_path / "wt").mkdir()
        run_signal(*argv)

        assert [read_lines(path) for path in paths] == [
            [count] for count in COUNTS_UNMASKED
        ]


def test_reports_alone_name_the_byproducts(tmp_path: Path) -> None:
    run_signal(
        "--report_n_ovlp",
        tmp_path / "a.n_ovlp.txt",
        "--report_n_frg",
        tmp_path / "b.n_frg.txt",
        "--fil_mask",
        REGIONS,
    )

    assert list_names(tmp_path) == sorted(
        ["a.n_ovlp.txt", "b.n_frg.txt", *list_byproducts("b.n_frg.txt")],
    )


def test_unmasked_run_removes_the_byproducts_of_each_output(
    tmp_path: Path,
) -> None:
    fil_out = make_track(tmp_path / "a.bedGraph", REGIONS)
    path = tmp_path / "a.n_frg.txt"
    run_signal("--report_n_frg", path, "--fil_mask", REGIONS)
    make_track(tmp_path / "c.bedGraph", REGIONS)
    run_signal("--fil_out", fil_out, "--report_n_frg", path)

    assert list_names(tmp_path) == sorted(
        [
            "a.bedGraph",
            "a.n_frg.txt",
            "c.bedGraph",
            *list_byproducts("c.bedGraph"),
        ],
    )


def test_masked_run_removes_the_old_byproducts_of_its_other_outputs(
    tmp_path: Path,
) -> None:
    names = ["a.n_frg.txt", "a.n_ovlp.txt"]
    paths = [tmp_path / name for name in names]
    reports = ["--report_n_frg", paths[0], "--report_n_ovlp", paths[1]]

    # Each report is the first output of one run, which names its by-products.
    run_signal(*reports[:2], "--fil_mask", REGIONS)
    run_signal(*reports[2:], "--fil_mask", REGIONS)

    assert list_names(tmp_path) == sorted(
        [*names, *list_byproducts(names[0]), *list_byproducts(names[1])],
    )

    fil_out = tmp_path / "a.bedGraph"
    run_signal("--fil_out", fil_out, *reports, "--fil_mask", OTHER)

    assert list_names(tmp_path) == sorted(
        ["a.bedGraph", *names, *list_byproducts("a.bedGraph")],
    )


def test_masked_run_keeps_a_new_output_with_the_name_of_a_byproduct(
    tmp_path: Path,
) -> None:
    fil_out = tmp_path / "r.txt.mask_zone.bed"
    report = tmp_path / "r.txt"
    run_signal(
        "--fil_out",
        fil_out,
        "--report_n_frg",
        report,
        "--fil_mask",
        REGIONS,
    )

    assert read_lines(fil_out)[0] == LINE_REGIONS
    assert list_names(tmp_path) == sorted(
        [report.name, fil_out.name, *list_byproducts(fil_out.name)],
    )


@pytest.mark.parametrize(
    ("mask", "name", "state"),
    [
        (None, "a.bedGraph", "unmasked"),
        (None, "a.n_frg.txt", "unmasked"),
        (REGIONS, "a.n_frg.txt", "masked"),
    ],
)
def test_run_leaves_a_byproduct_name_that_it_did_not_write(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    mask: Path | None,
    name: str,
    state: str,
) -> None:
    paths = [tmp_path / name_by for name_by in list_byproducts(name)]

    for path in paths:
        path.symlink_to(REGIONS)

    options = [] if mask is None else ["--fil_mask", mask]
    run_signal(
        "--fil_out",
        tmp_path / "a.bedGraph",
        "--report_n_frg",
        tmp_path / "a.n_frg.txt",
        *options,
    )
    err = capsys.readouterr().err

    for path in paths:
        assert path.is_symlink()
        assert f"Note: '{path}' was left in place" in err

    assert err.count(f"which is now {state},") == len(paths)


# The files of a masked run in the order that it writes them.
NAMES_SET = (
    "a.bedGraph",
    "a.n_frg.txt",
    "a.n_ovlp.txt",
    "a.bedGraph.mask_zone.bed",
    "a.bedGraph.mask_frg.tsv",
)


@pytest.mark.parametrize("name", NAMES_SET[1:])
def test_failure_after_the_output_leaves_a_mixed_set_until_a_rerun(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    run_refused: Refuse,
    name: str,
) -> None:
    atomic_path = utils_io.atomic_path

    @contextmanager
    def fill_disk(path: str) -> Iterator[str]:
        with atomic_path(path) as path_tmp:
            if path == str(tmp_path / name):
                code = errno.ENOSPC
                raise OSError(code, os.strerror(code), path_tmp)

            yield path_tmp

    def list_digests() -> list[str]:
        texts = [(tmp_path / one).read_text() for one in NAMES_SET]

        return [
            next(sha for sha in (SHA_REGIONS, SHA_OTHER) if sha in text)
            for text in texts
        ]

    reports = ("--report_n_frg", "--report_n_ovlp")
    options = ("--fil_out", tmp_path / "a.bedGraph", *reports)
    run_signal(*options, "--fil_mask", REGIONS)

    # The fixture 'run_refused' also checks that the exit status is 2.
    with monkeypatch.context() as patch:
        patch.setattr(utils_io, "atomic_path", fill_disk)

        message = run_refused(
            compute_signal.main,
            build_argv("--fil_in", FIL_BAM, *options, "--fil_mask", OTHER),
        )

    n_new = NAMES_SET.index(name)
    n_old = len(NAMES_SET) - n_new

    assert os.strerror(errno.ENOSPC) in message
    assert f"'{tmp_path / name}'" in message
    assert list_names(tmp_path) == sorted(NAMES_SET)
    assert list_digests() == [SHA_OTHER] * n_new + [SHA_REGIONS] * n_old

    run_signal(*options, "--fil_mask", OTHER)

    assert list_names(tmp_path) == sorted(NAMES_SET)
    assert list_digests() == [SHA_OTHER] * len(NAMES_SET)


@pytest.mark.parametrize("command", PSEUDO)
@pytest.mark.parametrize(
    "counts",
    [
        pytest.param((), id="both-read"),
        pytest.param(("--n_ovlp_A", 61), id="a-set-aside"),
        pytest.param(("--n_ovlp_B", 69), id="b-set-aside"),
        pytest.param(("--n_ovlp_A", 61, "--n_ovlp_B", 69), id="none-read"),
    ],
)
@pytest.mark.parametrize("options", [(), ("--skp_pfx", "track")])
def test_pseudo_refuses_two_masks(
    tmp_path: Path,
    run_refused: Refuse,
    command: str,
    counts: tuple[object, ...],
    options: tuple[str, ...],
) -> None:
    main, fixed = PSEUDO[command]
    fil_a = make_track(tmp_path / "ip.bedGraph.gz", REGIONS)
    fil_b = make_track(tmp_path / "in.bedGraph", None)

    message = run_refused(
        main,
        build_argv(
            *fixed,
            "--typ_sig",
            "CPM" if command == "deeptools" else "count",
            "--fil_A",
            fil_a,
            "--fil_B",
            fil_b,
            *counts,
            *options,
        ),
    )

    assert f"'{fil_a}' (sha256={SHA_REGIONS} mode=clip)" in message
    assert f"'{fil_b}' (no mask)" in message


def test_pseudo_distribution_methods_refuse_two_masks(
    tmp_path: Path,
    run_refused: Refuse,
) -> None:
    fil_a = make_track(tmp_path / "ip.bedGraph", REGIONS)
    fil_b = make_track(tmp_path / "in.bedGraph", OTHER)

    message = run_refused(
        compute_pseudo.main,
        build_argv("--fil_A", fil_a, "--fil_B", fil_b),
    )

    assert SHA_REGIONS in message
    assert SHA_OTHER in message


@pytest.mark.parametrize("command", PSEUDO)
@pytest.mark.parametrize("side", ["A", "B"])
def test_pseudo_refuses_a_typed_count_beside_a_masked_track(
    tmp_path: Path,
    run_refused: Refuse,
    command: str,
    side: str,
) -> None:
    main, fixed = PSEUDO[command]
    path = make_track(tmp_path / "a.bedGraph", REGIONS)
    typed = "B" if side == "A" else "A"

    message = run_refused(
        main,
        build_argv(
            *fixed,
            "--typ_sig",
            "CPM" if command == "deeptools" else "count",
            f"--fil_{side}",
            path,
            f"--n_ovlp_{typed}",
            61,
        ),
    )

    assert f"'{path}' (sha256={SHA_REGIONS} mode=clip)" in message
    assert f"'--n_ovlp_{typed}'" in message


@pytest.mark.parametrize("command", PSEUDO)
@pytest.mark.parametrize("mask", [None, REGIONS])
@pytest.mark.parametrize("source", ["path", "stdin"])
@pytest.mark.parametrize("options", [(), ("--skp_pfx", "track")])
def test_pseudo_of_one_mask_equals_its_typed_counts(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    command: str,
    mask: Path | None,
    source: str,
    options: tuple[str, ...],
) -> None:
    main, fixed = PSEUDO[command]
    fil_a = make_track(tmp_path / "a.bedGraph", mask)
    fil_b = make_track(tmp_path / "b.bedGraph.gz", mask)
    n_ovlp = int((COUNTS_REGIONS if mask else COUNTS_UNMASKED)[1])
    typ_sig = "CPM" if command == "deeptools" else "count"
    fixed = (*fixed, "--typ_sig", typ_sig)

    if source == "stdin":
        monkeypatch.setattr("sys.stdin", io.StringIO(fil_a.read_text()))

    capsys.readouterr()
    argv = ("--fil_A", "-" if source == "stdin" else fil_a, "--fil_B", fil_b)

    assert main(build_argv(*fixed, *argv, *options)) == 0

    from_tracks = capsys.readouterr().out

    argv = ("--n_ovlp_A", n_ovlp, "--n_ovlp_B", n_ovlp)

    assert main(build_argv(*fixed, *argv)) == 0
    assert capsys.readouterr().out == from_tracks


@pytest.mark.parametrize("command", PSEUDO)
def test_pseudo_still_only_warns_of_a_missing_track_it_does_not_read(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    command: str,
) -> None:
    main, fixed = PSEUDO[command]
    counts = ("--n_ovlp_A", 61, "--n_ovlp_B", 69)

    status = main(
        build_argv(
            *fixed,
            "--typ_sig",
            "CPM" if command == "deeptools" else "count",
            *counts,
            "--fil_A",
            tmp_path / "missing.bedGraph",
        ),
    )

    assert status == 0
    assert "'--fil_A'" in capsys.readouterr().err


def test_sum_bdg_compares_nothing(tmp_path: Path) -> None:
    fil_a = make_track(tmp_path / "a.bedGraph", REGIONS)
    fil_b = make_track(tmp_path / "b.bedGraph", None)

    assert sum_bdg.main(build_argv(fil_a, fil_b)) == 0


@pytest.mark.parametrize("source", ["path", "stdin"])
@pytest.mark.parametrize("options", [(), ("--skp_pfx", "track")])
def test_one_track_readers_skip_the_line_under_every_prefix(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    options: tuple[str, ...],
    source: str,
) -> None:
    fil_in = make_track(tmp_path / "a.bedGraph", REGIONS)
    rows = [line.split("\t") for line in read_lines(fil_in)[1:]]
    values = [float(row[3]) for row in rows]
    name = "-" if source == "stdin" else fil_in
    argv_dist = ["--mode", "dist", "--fil_in", name, "--fmt_in", "bedgraph"]
    capsys.readouterr()

    for main, argv in (
        (sum_bdg.main, (name,)),
        (compute_input_floor.main, (*argv_dist, "--qntl_nz", 0)),
    ):
        if source == "stdin":
            monkeypatch.setattr("sys.stdin", io.StringIO(fil_in.read_text()))

        assert main(build_argv(*argv, *options)) == 0

    # The table of 'sum_bdg' ends with the total.
    *_table, total, floor = capsys.readouterr().out.split()

    assert float(total) == sum(values)
    assert float(floor) == min(values)


def test_mask_with_a_malformed_status_is_refused(
    tmp_path: Path,
    run_refused: Refuse,
) -> None:
    fil_out = tmp_path / "a.bedGraph"
    fil_mask = MASKS / "status" / "malformed.bed"
    options = ("--fil_out", fil_out, "--fil_mask", fil_mask)
    argv = build_argv("--fil_in", FIL_BAM, *options)

    message = run_refused(compute_signal.main, argv)

    assert f"line 1 in '{fil_mask}' starts with '# mask'" in message
    assert "may not start with '# mask', so reword it or move it" in message
    assert not fil_out.exists()


@pytest.mark.parametrize(
    ("path", "text"),
    [
        ("refused/damaged.bed.gz", "cannot be read: Error"),
        ("refused/gzip_data.bed", "holds gzip data, which does not fit"),
        ("refused/not_utf8.bed", "cannot be read: 'utf-8' codec"),
        ("refused/plain_text.bed.gz", "does not hold gzip data"),
        ("refused/truncated.bed.gz", "cannot be read: Compressed file ended"),
        ("refused", "Mask file is a folder, not a file"),
        (os.devnull, "Mask file is a device or a pipe, not a file"),
    ],
)
def test_unreadable_mask_is_named_with_its_fault(
    tmp_path: Path,
    run_refused: Refuse,
    path: str,
    text: str,
) -> None:
    fil_mask = MASKS / path
    options = ("--fil_out", tmp_path / "a.bedGraph", "--report_n_frg")

    message = run_refused(
        compute_signal.main,
        build_argv("--fil_in", FIL_BAM, *options, "--fil_mask", fil_mask),
    )

    assert text in message
    assert str(fil_mask) in message
    assert list_names(tmp_path) == []


def test_malformed_status_is_refused(
    tmp_path: Path,
    run_refused: Refuse,
) -> None:
    fil_out = tmp_path / "out.bedGraph"
    text = f"line 1 in '{MALFORMED}' starts with '# mask'"
    pair = ("--fil_A", MALFORMED, "--fil_B", MALFORMED)

    for main, argv in (
        (utils_mask.main, (MALFORMED,)),
        (compute_signal_ratio.main, (*pair, "--fil_out", fil_out)),
        (compute_pseudo.main, pair),
        (compute_pseudo_deeptools.main, (*pair, "--typ_sig", "CPM")),
        (merge_bins_bdg.main, ("--fil_in", MALFORMED, "--fil_out", fil_out)),
        (sum_bdg.main, (MALFORMED,)),
        (
            compute_input_floor.main,
            ("--mode", "dist", "--fil_in", MALFORMED),
        ),
    ):
        assert text in run_refused(main, build_argv(*argv)), main.__module__
        assert not fil_out.exists()
