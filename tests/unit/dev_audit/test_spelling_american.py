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

# Each input word comes from the checker's own list by its American form, so
# this file holds no British spelling of its own to report.
BRITISH = {american: british for british, american in SPELLINGS.items()}


def test_reports_listed_british_words_once_per_line() -> None:
    """
    Report each listed word once per line, with its American form.
    """

    brit_color, brit_neighbor = BRITISH["color"], BRITISH["neighbor"]
    text = f"# The {brit_color} of a {brit_neighbor}'s {brit_color}.\n"

    findings = check_text(text, "x.sh")

    assert [item.message for item in findings] == [
        f"British spelling '{brit_color}'; American is 'color'",
        f"British spelling '{brit_neighbor}'; American is 'neighbor'",
    ]
    assert not any(item.blocking for item in findings)


def test_reads_identifier_segments_and_ise_forms() -> None:
    """
    Read the words of a 'snake_case' name and each '-ise' form.
    """

    brit_normalized = BRITISH["normalized"]
    brit_summary = BRITISH["summarization"]
    text = f"{brit_normalized}_bins = {brit_summary}(x)\n"

    findings = check_text(text, "x.py")

    assert [item.message for item in findings] == [
        f"British spelling '{brit_normalized}'; American is 'normalized'",
        f"British spelling '{brit_summary}'; American is 'summarization'",
    ]


def test_reports_capitalized_and_uppercase_words() -> None:
    """
    Match a word at a sentence start or in capitals as well as in lowercase.
    """

    brit_center, brit_normalized = BRITISH["center"], BRITISH["normalized"]
    capital, upper = brit_center.capitalize(), brit_normalized.upper()
    text = f"{capital} of {upper} bins.\n"

    findings = check_text(text, "notes.md")

    assert [item.message for item in findings] == [
        f"British spelling '{capital}'; American is 'center'",
        f"British spelling '{upper}'; American is 'normalized'",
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
