#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_spelling_american.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Tests for the advisory British-spelling checker.
"""

from __future__ import annotations

from dev.audit.spelling_american import SPELLINGS, check_text


def test_reports_listed_british_words_once_per_line() -> None:
    """
    Report each listed word once per line, with its American form.
    """

    findings = check_text("# The colour of a neighbour's colour.\n", "x.sh")

    assert [item.message for item in findings] == [
        "British spelling 'colour'; American is 'color'",
        "British spelling 'neighbour'; American is 'neighbor'",
    ]
    assert not any(item.blocking for item in findings)


def test_reads_identifier_segments_and_ise_forms() -> None:
    """
    Read the words of a 'snake_case' name and each '-ise' form.
    """

    findings = check_text("normalised_bins = summarisation(x)\n", "x.py")

    assert [item.message for item in findings] == [
        "British spelling 'normalised'; American is 'normalized'",
        "British spelling 'summarisation'; American is 'summarization'",
    ]


def test_leaves_american_and_shared_spellings_alone() -> None:
    """
    Leave American words, words that only end alike, and shared spellings.
    """

    text = "Otherwise, exercise the analyses; normalize the color.\n"

    assert check_text(text, "notes.md") == []
    assert {"analyses", "otherwise", "exercise", "dialogue"}.isdisjoint(
        SPELLINGS,
    )
