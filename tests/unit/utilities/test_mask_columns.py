#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_mask_columns.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Tests of the two columns that say which mask a table was made under.

Both commands that read such a table keep the columns, and refuse rows that
were not all made under one mask.
"""

from collections.abc import Callable
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.cli import add_coeffs_namespaced as add
from protocol_chipseq_signal_norm.cli import relativize_scaling_factors as rel
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_mask import (
    check_mask_columns,
)

ROOT = Path(__file__).resolve().parents[3]
TABLES = (
    ROOT / "tests" / "fixtures" / "calculate_scaling_factor" / "table" / "mask"
)
SHA = "a" * 64


def list_argv(command: str, name: str) -> list[str]:
    path = str(TABLES / name)

    return [path] if command == "add" else ["--fil_in", path]


@pytest.mark.parametrize("command", ["add", "rel"])
def test_masked_table_keeps_its_columns_last(
    command: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    main = {"add": add.main, "rel": rel.main}[command]

    assert main(list_argv(command, "masked.tsv")) == 0

    header, *rows = [
        line.split("\t") for line in capsys.readouterr().out.splitlines()
    ]

    assert header[-2:] == ["mask_sha256", "mode"]
    assert [row[-2:] for row in rows] == [[SHA, "clip"], [SHA, "clip"]]
    assert {len(row) for row in rows} == {len(header)}


@pytest.mark.parametrize("command", ["add", "rel"])
@pytest.mark.parametrize(
    ("name", "message"),
    [
        (
            "two_masks.tsv",
            "data rows 1 and 2 were not made under the same mask",
        ),
        (
            "masked_and_unmasked.tsv",
            "data row 2 does not say which mask it was made under",
        ),
        ("no_mode.tsv", "'mask_sha256' without a column 'mode'"),
    ],
)
def test_table_of_mixed_masks_is_refused(
    command: str,
    name: str,
    message: str,
    run_refused: Callable[..., str],
) -> None:
    main = {"add": add.main, "rel": rel.main}[command]

    assert message in run_refused(main, list_argv(command, name))


def test_column_named_mode_alone_says_nothing_of_a_mask() -> None:
    assert check_mask_columns(["sample", "mode"], [{"mode": "siq"}]) is None


@pytest.mark.parametrize(
    ("sha", "mode"),
    [("a" * 63, "clip"), ("A" * 64, "clip"), (SHA, "drop"), (SHA, "")],
)
def test_row_needs_a_whole_digest_and_a_known_mode(
    sha: str,
    mode: str,
) -> None:
    rows = [{"mask_sha256": sha, "mode": mode}]

    with pytest.raises(InputError, match="data row 1 does not say which mask"):
        check_mask_columns(["mask_sha256", "mode"], rows)
