#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_commit_message.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Tests for the commit-message checker.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from dev.audit.commit_message import check_message, main, strip_comments

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "commit_message"


def findings_for(relative: str) -> list[tuple[str, int]]:
    """
    Return the rule and line of each finding for one fixture message.
    """

    text = strip_comments((FIXTURES / relative).read_text(encoding="utf-8"))

    return [(item.rule_id, item.line) for item in check_message(text)]


@pytest.mark.parametrize(
    "relative",
    [
        "accepted/subject_only.txt",
        "accepted/full.txt",
        "accepted/breaking.txt",
        "accepted/edited.txt",
        "accepted/note_paragraph.txt",
        "accepted/verified_body.txt",
        "accepted/person_coauthor.txt",
    ],
)
def test_accepted_messages_report_nothing(relative: str) -> None:
    """
    Conforming messages pass, including a breaking change and an edited one.
    """

    assert findings_for(relative) == []


@pytest.mark.parametrize(
    ("relative", "finding"),
    [
        ("rejected/subject_long.txt", ("COMMIT.SUBJECT", 1)),
        ("rejected/subject_form.txt", ("COMMIT.SUBJECT", 1)),
        ("rejected/subject_gap.txt", ("COMMIT.BODY", 2)),
        ("rejected/paragraph_break.txt", ("COMMIT.BODY", 4)),
        ("rejected/four_paragraphs.txt", ("COMMIT.BODY", 9)),
        ("rejected/words.txt", ("COMMIT.BODY", 2)),
        ("rejected/attribution.txt", ("COMMIT.TRAILERS", 5)),
        ("rejected/agent_named.txt", ("COMMIT.TRAILERS", 5)),
        ("rejected/paren_form.txt", ("COMMIT.TRAILERS", 5)),
        ("rejected/agent_email.txt", ("COMMIT.TRAILERS", 5)),
        ("rejected/trailer_set.txt", ("COMMIT.TRAILERS", 5)),
        ("rejected/split_trailers.txt", ("COMMIT.BODY", 6)),
        ("rejected/curly_quote.txt", ("COMMIT.ASCII", 3)),
    ],
)
def test_rejected_messages_report_one_finding(
    relative: str,
    finding: tuple[str, int],
) -> None:
    """
    Each rejected message breaks one rule on one line.
    """

    assert findings_for(relative) == [finding]


def test_file_mode_fails_on_a_rejected_message() -> None:
    """
    The command-line entry point returns 1 for a rejected message file.
    """

    path = FIXTURES / "rejected/subject_form.txt"

    assert main(["--file", str(path)]) == 1
    assert main(["--file", str(FIXTURES / "accepted/full.txt")]) == 0
