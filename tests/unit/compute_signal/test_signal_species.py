#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_signal_species.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Test 'compute_signal' under a mask that names the contigs of two species.

The 'mask' library has the contigs 'I' and 'II'. The masks and tables of
'mask/species' add 'SP_I' and 'SP_II', which stand for a spike-in species.
"""

import hashlib
import shutil
from collections.abc import Callable
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.cli.compute_signal import main

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "compute_signal"
FIL_BAM = FIXTURES / "bam" / "pe" / "mask.bam"
REGIONS = FIXTURES / "mask" / "accepted" / "regions.bed"
SPECIES = FIXTURES / "mask" / "species"
SIZES = SPECIES / "both.sizes"

ROWS_SPIKE = "SP_I\t10\t50\nSP_II\t100\t200\n"

LAYOUTS = {
    "chrom": ["--engine", "chrom"],
    "window-threads": [
        "--engine",
        "window",
        "--siz_win",
        "35",
        "--threads",
        "2",
    ],
}


def build_argv(folder: Path, name: str, *options: object) -> list[str]:
    """
    Build a command that writes a track or BED file and both reports.
    """

    folder.mkdir(exist_ok=True)

    return [
        "--fil_in",
        str(FIL_BAM),
        "--fil_out",
        str(folder / name),
        "--report_n_frg",
        "--report_n_ovlp",
        *(str(option) for option in options),
    ]


def read_folder(folder: Path) -> dict[str, bytes]:
    """
    Read each file of a folder, by name.
    """

    return {path.name: path.read_bytes() for path in folder.iterdir()}


def digest_rows(rows: str) -> str:
    """
    Digest merged regions, given as the sorted rows of a BED file.
    """

    return hashlib.sha256(rows.encode()).hexdigest()


@pytest.mark.parametrize("name", ["a.bedGraph", "a.bed"])
@pytest.mark.parametrize("layout", LAYOUTS)
def test_sizes_change_no_byte_of_a_masked_run(
    tmp_path: Path,
    layout: str,
    name: str,
) -> None:
    masked = ["--fil_mask", REGIONS, *LAYOUTS[layout]]
    checked = [*masked, "--chr_siz", SIZES]

    assert main(build_argv(tmp_path / "plain", name, *masked)) == 0
    assert main(build_argv(tmp_path / "sizes", name, *checked)) == 0

    plain = read_folder(tmp_path / "plain")

    assert len(plain) == 5
    assert read_folder(tmp_path / "sizes") == plain


@pytest.mark.parametrize("table", ["both.sizes", "both.fa.fai"])
@pytest.mark.parametrize("layout", LAYOUTS)
def test_rows_of_another_species_change_only_the_status(
    tmp_path: Path,
    layout: str,
    table: str,
) -> None:
    options = LAYOUTS[layout]
    one = ["--fil_mask", REGIONS, *options]
    two = [
        "--fil_mask",
        SPECIES / "both.bed",
        "--chr_siz",
        SPECIES / table,
        *options,
    ]

    assert main(build_argv(tmp_path / "one", "a.bedGraph", *one)) == 0
    assert main(build_argv(tmp_path / "two", "a.bedGraph", *two)) == 0

    digest_one = digest_rows(REGIONS.read_text()).encode()
    digest_two = digest_rows(REGIONS.read_text() + ROWS_SPIKE).encode()
    files = read_folder(tmp_path / "one")

    assert len(files) == 5
    assert all(digest_one in content for content in files.values())
    assert read_folder(tmp_path / "two") == {
        name: content.replace(digest_one, digest_two)
        for name, content in files.items()
    }


def test_mask_of_another_species_alone_still_marks_the_run(
    tmp_path: Path,
) -> None:
    fil_mask = SPECIES / "spike.bed"
    options = ["--fil_mask", fil_mask, "--chr_siz", SIZES]

    assert main(build_argv(tmp_path / "plain", "a.bedGraph")) == 0
    assert main(build_argv(tmp_path / "spike", "a.bedGraph", *options)) == 0

    digest = digest_rows(ROWS_SPIKE)
    line = f"# mask sha256={digest} mode=clip\n".encode()
    marked = {
        name: line + content
        for name, content in read_folder(tmp_path / "plain").items()
    }
    names = "chrom start end n_removed n_clipped mask_sha256 mode".split()
    total = ["total", "", "", "0", "0", digest, "clip"]

    tally = "".join("\t".join(row) + "\n" for row in (names, total))

    assert len(marked) == 3
    assert read_folder(tmp_path / "spike") == {
        **marked,
        "a.bedGraph.mask_frg.tsv": tally.encode(),
        "a.bedGraph.mask_zone.bed": line,
    }


@pytest.mark.parametrize(
    ("name", "table", "texts"),
    [
        pytest.param(
            "both.bed",
            None,
            ["contig 'SP_I'", "contig 'SP_II'", "if '--chr_siz' gives their"],
            id="no-table",
        ),
        pytest.param(
            "unknown.bed",
            "both.sizes",
            ["line 2 in", "contig 'SP_III'", "if '--chr_siz' gives their"],
            id="unknown",
        ),
        pytest.param(
            "beyond_end.bed",
            "both.sizes",
            ["line 2 in", "ends at 301, past the end of 'SP_II' (300 bp)."],
            id="beyond-end",
        ),
        pytest.param(
            "both.bed",
            "wrong_length.sizes",
            [
                "'I' (1004 bp, not 1005 bp), 'II' (201 bp, not 200 bp)",
                "different genomes",
            ],
            id="wrong-length",
        ),
        pytest.param(
            "prefixed.bed",
            "prefixed.sizes",
            ["another spelling: 'chrI' is 'I' there"],
            id="prefixed",
        ),
        pytest.param(
            "both.bed",
            "missing.sizes",
            ["Chr.sizes file not found"],
            id="missing",
        ),
    ],
)
def test_bad_pair_of_mask_and_table_is_refused(
    tmp_path: Path,
    run_refused: Callable[..., str],
    name: str,
    table: str | None,
    texts: list[str],
) -> None:
    options = ["--fil_mask", SPECIES / name]

    if table is not None:
        options.extend(["--chr_siz", SPECIES / table])

    message = run_refused(main, build_argv(tmp_path, "a.bedGraph", *options))

    for text in texts:
        assert message.count(text) == 1

    assert read_folder(tmp_path) == {}


def test_contig_of_another_length_is_no_other_spelling(
    tmp_path: Path,
) -> None:
    table = SPECIES / "prefixed_other.sizes"
    options = ["--fil_mask", SPECIES / "prefixed.bed", "--chr_siz", table]

    assert main(build_argv(tmp_path / "plain", "a.bedGraph")) == 0
    assert main(build_argv(tmp_path / "other", "a.bedGraph", *options)) == 0

    track = (tmp_path / "other" / "a.bedGraph").read_bytes()
    _line, _newline, rows = track.partition(b"\n")

    assert rows == (tmp_path / "plain" / "a.bedGraph").read_bytes()


def test_wrong_length_is_refused_with_a_mask_without_rows(
    tmp_path: Path,
    run_refused: Callable[..., str],
) -> None:
    message = run_refused(
        main,
        build_argv(
            tmp_path,
            "a.bedGraph",
            "--fil_mask",
            REGIONS.with_name("empty.bed"),
            "--chr_siz",
            SPECIES / "wrong_length.sizes",
        ),
    )

    assert "different genomes" in message


@pytest.mark.parametrize("flag", ["--chr_siz", "--chr-siz", "-cs"])
def test_sizes_without_a_mask_are_ignored_with_a_warning(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    flag: str,
) -> None:
    # The table is not there, and nothing looks for it.
    path = SPECIES / "missing.sizes"

    assert main(build_argv(tmp_path / "plain", "a.bedGraph")) == 0
    assert capsys.readouterr().err == ""
    assert main(build_argv(tmp_path / "sizes", "a.bedGraph", flag, path)) == 0

    err = capsys.readouterr().err

    assert err == (
        "Note: '--chr_siz' has no effect with no mask and is ignored.\n"
    )
    assert read_folder(tmp_path / "sizes") == read_folder(tmp_path / "plain")


@pytest.mark.parametrize("flag", ["--fil_out", "--report_n_frg"])
def test_output_that_names_the_sizes_file_is_refused(
    tmp_path: Path,
    run_refused: Callable[..., str],
    flag: str,
) -> None:
    fil_siz = tmp_path / "both.bedGraph"
    shutil.copyfile(SIZES, fil_siz)  # fixture-perturbation: outputs name it

    message = run_refused(
        main,
        [
            *build_argv(tmp_path, "a.bedGraph", "--fil_mask", REGIONS),
            "--chr_siz",
            str(fil_siz),
            flag,
            str(fil_siz),
        ],
    )

    assert f"'{flag}' names the '--chr_siz' file" in message
    assert fil_siz.read_bytes() == SIZES.read_bytes()
