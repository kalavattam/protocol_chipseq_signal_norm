#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_r_source_form.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Tests for the R source-form checker.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from dev.audit.r_source_form import scan

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = "tests/fixtures/r_source_form"


def facets(relative: str) -> list[tuple[str, int]]:
    """
    Return the facet and line of each finding for one fixture, sorted.
    """

    _, findings = scan(ROOT, [f"{FIXTURES}/{relative}"])

    return sorted((item.facet, item.line) for item in findings)


def test_accepted_file_reports_only_its_s3_candidate() -> None:
    """
    Canonical R passes, apart from one advisory S3-method candidate.
    """

    _, findings = scan(ROOT, [f"{FIXTURES}/accepted/canonical.R"])

    assert [(item.facet, item.line) for item in findings] == [
        ("name_dot_method", 20),
    ]
    assert not any(item.blocking for item in findings)


@pytest.mark.parametrize(
    ("relative", "expected"),
    [
        (
            "rejected/naming.R",
            [
                ("name_camel", 1),
                ("name_camel", 1),
                ("name_camel", 2),
                ("name_camel", 5),
                ("name_dot", 4),
            ],
        ),
        (
            "rejected/comments.R",
            [("comment_marker", 1), ("comment_marker", 3)],
        ),
        (
            "rejected/layout.R",
            [
                ("call_closer", 7),
                ("call_item", 9),
                ("call_opener", 6),
                ("control_boundary", 3),
                ("control_boundary", 5),
                ("indent", 2),
                ("trailing_comma", 10),
            ],
        ),
    ],
)
def test_rejected_files_report_their_facets(
    relative: str,
    expected: list[tuple[str, int]],
) -> None:
    """
    Each rejected file reports its facets, all blocking, on the named lines.
    """

    _, findings = scan(ROOT, [f"{FIXTURES}/{relative}"])

    assert facets(relative) == expected
    assert all(item.blocking for item in findings)
