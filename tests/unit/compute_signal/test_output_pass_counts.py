#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_output_pass_counts.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Test that 'compute_signal' counts in the pass that writes its output.

A run that writes only reports reads the alignments in a pass of its own, which
other tests check against values worked out by hand. Its files are the expected
ones here.
"""

import os
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest

from protocol_chipseq_signal_norm.cli import compute_signal
from protocol_chipseq_signal_norm.cli.compute_signal import main
from protocol_chipseq_signal_norm.utilities import utils_frg
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_frg import (
    FrgCounts,
    count_pieces,
)
from protocol_chipseq_signal_norm.utilities.utils_mask import MaskTally

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "compute_signal"
FIL_BAM = FIXTURES / "bam" / "pe" / "mask.bam"
REGIONS = FIXTURES / "mask" / "accepted" / "regions.bed"

MASKS = {"unmasked": [], "masked": ["--fil_mask", str(REGIONS)]}
WINDOW = ["--engine", "window", "--siz_win", "35"]

# Each layout is an output's extension and the options that choose how it is
# made.
LAYOUTS = {
    "track-chrom": ("bedGraph", ["--method", "norm"]),
    "track-chrom-threads": (
        "bedGraph",
        ["--method", "norm", "--threads", "2"],
    ),
    "track-window": ("bedGraph", ["--method", "frag", *WINDOW]),
    "track-window-threads": (
        "bedGraph",
        ["--method", "unadj", *WINDOW, "--threads", "2"],
    ),
    "track-unordered": (
        "bedGraph",
        [*WINDOW, "--threads", "2", "--mode_exec", "as_completed"],
    ),
    "whole-chrom": ("bedGraph", ["--method", "count"]),
    "whole-window": ("bedGraph", ["--method", "cpm", *WINDOW]),
    "bed-serial": ("bed", ["--strat_bed", "serial"]),
    "bed-chrom": ("bed", ["--strat_bed", "idx_chrom"]),
    "bed-window": ("bed", ["--strat_bed", "idx_win", "--siz_win", "35"]),
    "bed-threads": ("bed", ["--threads", "2"]),
}
INDEXED = [layout for layout in LAYOUTS if layout != "bed-serial"]


def run_signal(*arguments: object) -> None:
    """
    Run the command on the 'mask' library, which must succeed.
    """

    argv = ["--fil_in", str(FIL_BAM), *(str(value) for value in arguments)]

    assert main(argv) == 0


def list_output_options(folder: Path, layout: str, mask: str) -> list[str]:
    """
    List the options of a run that writes one output and both reports.
    """

    ext, options = LAYOUTS[layout]

    return [
        "--fil_out",
        str(folder / f"a.{ext}"),
        "--report_n_frg",
        "--report_n_ovlp",
        *MASKS[mask],
        *options,
    ]


@pytest.mark.parametrize("siz_bin", [1, 10, 25])
@pytest.mark.parametrize("mask", MASKS)
@pytest.mark.parametrize("layout", LAYOUTS)
def test_output_run_counts_as_a_report_only_run_does(
    tmp_path: Path,
    layout: str,
    mask: str,
    siz_bin: int,
) -> None:
    alone = tmp_path / "alone"
    alone.mkdir()
    run_signal(
        "--report_n_frg",
        alone / "a.n_frg.txt",
        "--report_n_ovlp",
        alone / "a.n_ovlp.txt",
        "--siz_bin",
        siz_bin,
        *MASKS[mask],
    )
    run_signal(
        *list_output_options(tmp_path, layout, mask),
        "--siz_bin",
        siz_bin,
    )

    for name in ("a.n_frg.txt", "a.n_ovlp.txt"):
        assert (tmp_path / name).read_bytes() == (alone / name).read_bytes()

    if mask == "masked":
        ext, _options = LAYOUTS[layout]
        tally = (alone / "a.n_frg.txt.mask_frg.tsv").read_bytes()

        assert (tmp_path / f"a.{ext}.mask_frg.tsv").read_bytes() == tally


@pytest.mark.parametrize("mask", MASKS)
@pytest.mark.parametrize("layout", INDEXED)
def test_indexed_output_makes_no_serial_pass(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    layout: str,
    mask: str,
) -> None:
    def refuse(**_settings: object) -> None:
        raise AssertionError("the alignments were read in a pass of their own")

    monkeypatch.setattr(compute_signal, "iter_aln_frg", refuse)

    run_signal(*list_output_options(tmp_path, layout, mask))


@pytest.mark.parametrize("mask", MASKS)
def test_serial_bed_reads_the_alignments_once(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    mask: str,
) -> None:
    calls = []
    iter_aln_frg = compute_signal.iter_aln_frg

    def record(**settings: Any) -> object:
        calls.append(settings)

        return iter_aln_frg(**settings)

    monkeypatch.setattr(compute_signal, "iter_aln_frg", record)

    run_signal(*list_output_options(tmp_path, "bed-serial", mask))

    assert len(calls) == 1


@pytest.mark.parametrize("stage", ["read", "write"])
@pytest.mark.parametrize("mask", MASKS)
@pytest.mark.parametrize(
    "layout",
    ["track-chrom", "track-window", "whole-chrom", "bed-serial", "bed-chrom"],
)
def test_failed_run_leaves_every_old_file(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    run_refused: Callable[..., str],
    layout: str,
    mask: str,
    stage: str,
) -> None:
    options = list_output_options(tmp_path, layout, mask)
    run_signal(*options)

    # A file that the next run writes again has a new time, even if it has the
    # same bytes.
    old = {}

    for path in tmp_path.iterdir():
        os.utime(path, (0, 0))
        old[path.name] = path.read_bytes()

    if stage == "read":
        read_to_frg = utils_frg.read_to_frg

        def fail_on_contig_two(read: Any, *settings: Any) -> object:
            if read.reference_id == 1:
                raise InputError("planted failure")

            return read_to_frg(read, *settings)

        monkeypatch.setattr(utils_frg, "read_to_frg", fail_on_contig_two)
    else:
        open_out = compute_signal.open_out

        def fail_on_output(path: str) -> object:
            if path == options[1]:
                raise OSError("planted failure")

            return open_out(path)

        monkeypatch.setattr(compute_signal, "open_out", fail_on_output)

    message = run_refused(main, ["--fil_in", str(FIL_BAM), *options])

    assert "planted failure" in message
    assert {p.name: p.read_bytes() for p in tmp_path.iterdir()} == old
    assert {p.stat().st_mtime for p in tmp_path.iterdir()} == {0}


def test_count_pieces_passes_on_every_piece_and_counts_it() -> None:
    # The second fragment has three pieces, and the first two share a bin.
    pieces = [
        ("I", 0, 25, 25, None),
        ("I", 50, 103, 100, None),
        ("I", 107, 109, 100, 103),
        ("I", 120, 150, 100, 109),
        ("II", 95, 105, 10, None),
    ]
    counts = FrgCounts()

    assert list(count_pieces(iter(pieces), 10, counts)) == pieces
    assert (counts.n_frg, counts.n_ovlp) == (3, 3 + 6 + 3 + 2)


def test_add_counts_sums_two_tasks() -> None:
    first = FrgCounts(2, 5, MaskTally())
    first.tally.add_fragment("I", [60], False)
    second = FrgCounts(3, 7, MaskTally())
    second.tally.add_fragment("I", [60, 80], False)
    second.tally.add_fragment("II", [5], True)

    first.add_counts(second)

    assert (first.n_frg, first.n_ovlp) == (5, 12)
    assert first.tally.clipped == {("I", 60): 2, ("I", 80): 1}
    assert first.tally.removed == {("II", 5): 1}
    assert (first.tally.n_removed, first.tally.n_clipped) == (1, 2)
