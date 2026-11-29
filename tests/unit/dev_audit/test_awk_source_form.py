#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_awk_source_form.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Tests for the AWK file-form and caller checker.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from dev.audit.awk_source_form import Finding, scan

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = "tests/fixtures/awk_source_form"


def findings_for(relative: str) -> list[Finding]:
    """
    Return the findings for one fixture file, read in place.
    """

    _, findings = scan(ROOT, [f"{FIXTURES}/{relative}"])

    return findings


@pytest.mark.parametrize(
    "relative",
    ["accepted/canonical.awk", "accepted/caller.sh"],
)
def test_accepted_files_report_nothing(relative: str) -> None:
    """
    A canonical file and conforming callers pass.
    """

    assert findings_for(relative) == []


@pytest.mark.parametrize(
    ("relative", "facet", "lines"),
    [
        ("rejected/shebang.awk", "shebang", [1]),
        ("rejected/header.awk", "header", [1, 1, 8]),
        ("rejected/caller.sh", "caller", [3, 4, 5, 7, 8]),
        ("rejected/help_order.awk", "help_order", [19, 24]),
        ("rejected/help_underline.awk", "help_underline", [12, 15]),
        ("rejected/help_missing.awk", "help_missing", [11]),
        ("rejected/help_required.awk", "help_missing", [11, 11]),
        ("rejected/help_repeat.awk", "help_order", [19]),
    ],
)
def test_rejected_files_report_their_facet(
    relative: str,
    facet: str,
    lines: list[int],
) -> None:
    """
    Each rejected file reports its own facet, and only it, as blocking.
    """

    findings = findings_for(relative)

    assert sorted(item.line for item in findings) == lines
    assert {item.facet for item in findings} == {facet}
    assert all(item.blocking for item in findings)


def test_scan_reports_the_inspected_count() -> None:
    """
    A missing explicit path is not counted as inspected.
    """

    inspected, _ = scan(
        ROOT,
        [f"{FIXTURES}/accepted/canonical.awk", f"{FIXTURES}/absent.awk"],
    )

    assert inspected == 1
