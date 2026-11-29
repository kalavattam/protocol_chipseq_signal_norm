#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_source_text.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Tests for the source-text checker.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from dev.audit.shell_source_form import check_text as check_shell_text
from dev.audit.source_text import scan

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = "tests/fixtures/source_text"


def facet_lines(relative: str, facet: str) -> list[int]:
    """
    Return the lines of one fixture's findings for one facet.
    """

    _, findings = scan(ROOT, [f"{FIXTURES}/{relative}"])

    return [item.line for item in findings if item.facet == facet]


@pytest.mark.parametrize(
    "relative",
    [
        "rejected/tabs.py",
        "rejected/tabs.awk",
        "rejected/tabs.R",
        "rejected/tabs.toml",
    ],
)
def test_literal_tab_blocks_outside_shell(relative: str) -> None:
    """
    A literal tab in Python, AWK, R, or TOML is one blocking finding.
    """

    _, findings = scan(ROOT, [f"{FIXTURES}/{relative}"])

    tabs = [item for item in findings if item.facet == "literal_tab"]

    assert [item.line for item in tabs] == [1]
    assert all(item.blocking for item in tabs)


def test_literal_tab_accepts_an_escape() -> None:
    """
    A tab written as an escape is not a literal tab.
    """

    assert facet_lines("accepted/tabs.py", "literal_tab") == []


def test_literal_tab_in_shell_has_one_emitter() -> None:
    """
    A Shell tab is reported by the Shell checker alone.
    """

    relative = f"{FIXTURES}/rejected/tabs.sh"
    text = (ROOT / relative).read_text(encoding="utf-8")

    shell = [
        item.line
        for item in check_shell_text(text, relative)
        if item.facet == "literal_tab"
    ]

    assert facet_lines("rejected/tabs.sh", "literal_tab") == []
    assert shell == [3]


def test_accepted_file_reports_nothing() -> None:
    """
    ASCII comparison operators pass in code, comments, and docstrings.
    """

    _, findings = scan(ROOT, [f"{FIXTURES}/accepted/comparison.py"])

    assert findings == []


@pytest.mark.parametrize(
    ("relative", "code", "prose"),
    [
        ("rejected/comparison.py", [5], [2, 6, 6]),
        ("rejected/comparison.sh", [3], [4, 5, 7]),
        ("rejected/comparison.awk", [1], [2]),
        ("rejected/comparison.toml", [1], []),
    ],
)
def test_rejected_files_split_code_from_prose(
    relative: str,
    code: list[int],
    prose: list[int],
) -> None:
    """
    A symbol in code blocks; one in prose is an advisory candidate.
    """

    assert facet_lines(relative, "comparison_code") == code
    assert facet_lines(relative, "comparison_prose") == prose

    _, findings = scan(ROOT, [f"{FIXTURES}/{relative}"])

    assert all(
        item.blocking == (item.facet == "comparison_code") for item in findings
    )
