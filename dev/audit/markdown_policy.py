#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: markdown_policy.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5.5).
#
# Distributed under the MIT license.


"""
Check maintained Markdown against the proposed golden-source policy.
"""

from __future__ import annotations

import argparse
import dataclasses
import html
import json
import re
from pathlib import Path
from urllib.parse import unquote, unquote_to_bytes

from dev.tools.markdown_format import (
    ANCHOR_CANDIDATE,
    ATX,
    BLOCKQUOTE,
    CANONICAL_ANCHOR,
    FENCE,
    LIST,
    HeadingUnit,
    canonical_blockquote,
    contains_emoji,
    fence_errors,
    fenced_indexes,
    format_document,
    format_table,
    heading_source_at,
    heading_units,
    informal_heading,
    maintained_markdown,
    parse_table,
    split_pipe_row,
    starts_new_list,
)

STANDARD_RULE_ID = re.compile(r"`[A-Z][A-Z0-9]*(?:\.[A-Z0-9_]+)+`")
STANDARD_FIELDS = (
    "Classification",
    "Scope",
    "Automation",
    "Semantic remainder",
    "Exceptions",
)
STANDARD_FIELD = re.compile(
    r"^\*\*(?P<label>Classification|Scope|Automation|"
    r"Semantic remainder|Exceptions):\*\*[ \t]+\S.*$",
)
MARKDOWN_LINK = re.compile(
    r"(?<!!)\[[^\]]*\]\((?P<target>[^)\s]+)(?:\s+[^)]*)?\)",
)


@dataclasses.dataclass(frozen=True)
class Finding:
    """
    Represent one stable Markdown policy finding.
    """

    rule_id: str
    line: int
    message: str
    classification: str = "deterministic"


def _blank_count(lines: list[str], start: int) -> tuple[int, int]:
    index = start

    while index < len(lines) and not lines[index].strip():
        index += 1

    return index - start, index


def _fenced_lines(lines: list[str]) -> set[int]:
    """
    Return zero-based line indexes belonging to fenced code blocks.
    """

    return fenced_indexes(lines)


def check_standard_sections(text: str) -> list[Finding]:
    """
    Check canonical fields and IDs in maintained standards sections.

    Parameters
    ----------
    text : str
        Complete maintained standards document.

    Returns
    -------
    findings : list[Finding]
        Missing, duplicate, malformed, or misplaced owner-field findings.
    """

    lines = text.splitlines()
    literal = _fenced_lines(lines)
    findings: list[Finding] = []
    rule_sections: list[int] = []
    boundaries: list[int] = []

    for index, line in enumerate(lines):
        if index in literal:
            continue

        heading = ATX.match(line)
        if heading is None:
            continue

        level = len(heading.group("marks"))

        if level <= 2:
            boundaries.append(index)

        if level == 2:
            if STANDARD_RULE_ID.search(heading.group("text")):
                rule_sections.append(index)
            else:
                findings.append(
                    Finding(
                        "MD.STANDARD.SECTION",
                        index + 1,
                        "maintained standards H2 is missing a rule ID",
                    ),
                )

    for start in rule_sections:
        end = next(
            (value for value in boundaries if value > start),
            len(lines),
        )
        fields: list[tuple[str, int]] = []

        for index in range(start + 1, end):
            if index in literal:
                continue

            field = STANDARD_FIELD.match(lines[index])

            if field is not None:
                fields.append((field.group("label"), index))

        labels = [label for label, _ in fields]

        for required in STANDARD_FIELDS:
            positions = [index for label, index in fields if label == required]

            if not positions:
                findings.append(
                    Finding(
                        "MD.STANDARD.SECTION",
                        start + 1,
                        f"rule section is missing **{required}:**",
                    ),
                )
            elif len(positions) > 1:
                findings.append(
                    Finding(
                        "MD.STANDARD.SECTION",
                        positions[1] + 1,
                        f"rule section repeats **{required}:**",
                    ),
                )

        if (
            all(labels.count(required) == 1 for required in STANDARD_FIELDS)
            and tuple(labels) != STANDARD_FIELDS
        ):
            findings.append(
                Finding(
                    "MD.STANDARD.SECTION",
                    start + 1,
                    "rule fields must appear in canonical order",
                ),
            )

        adjacent = (
            start + 1 < end
            and start + 1 not in literal
            and (field := STANDARD_FIELD.match(lines[start + 1])) is not None
            and field.group("label") == "Classification"
        )

        if not adjacent:
            findings.append(
                Finding(
                    "MD.STANDARD.SECTION",
                    start + 1,
                    "**Classification:** must immediately follow the heading",
                ),
            )

    return findings


def _anchor_findings(
    lines: list[str],
    literal: set[int],
) -> list[Finding]:
    """
    Return canonical-source, attachment, and uniqueness findings.
    """

    findings: list[Finding] = []
    identifiers: dict[str, list[int]] = {}
    candidates = [
        index
        for index, line in enumerate(lines)
        if index not in literal and ANCHOR_CANDIDATE.fullmatch(line)
    ]

    for index in candidates:
        line = lines[index]
        match = CANONICAL_ANCHOR.fullmatch(line)

        if match is None:
            findings.append(
                Finding(
                    "MD.ANCHOR.CANONICAL",
                    index + 1,
                    'heading anchor must use exact <a id="ID"></a> source',
                ),
            )
        else:
            identifier = html.unescape(match.group("id"))

            if not identifier or any(
                character in " \t\r\n\f\v" for character in identifier
            ):
                findings.append(
                    Finding(
                        "MD.ANCHOR.CANONICAL",
                        index + 1,
                        (
                            "decoded anchor ID must be nonempty and contain "
                            "no ASCII whitespace"
                        ),
                    ),
                )

            identifiers.setdefault(identifier, []).append(index)

        following = index + 1
        attached = (
            following < len(lines)
            and following not in literal
            and heading_source_at(lines, following, literal) is not None
        )

        if not attached:
            findings.append(
                Finding(
                    "MD.ANCHOR.CANONICAL",
                    index + 1,
                    (
                        "heading anchor must be immediately followed by one "
                        "heading"
                    ),
                ),
            )

        if following < len(lines) and ANCHOR_CANDIDATE.fullmatch(
            lines[following],
        ):
            findings.append(
                Finding(
                    "MD.ANCHOR.CANONICAL",
                    following + 1,
                    "consecutive heading anchors are prohibited",
                ),
            )

    for identifier, indexes in identifiers.items():
        for index in indexes[1:]:
            findings.append(
                Finding(
                    "MD.ANCHOR.CANONICAL",
                    index + 1,
                    f"decoded anchor ID is duplicated: {identifier}",
                ),
            )

    return findings


def _boundary_tokens(
    lines: list[str],
    start: int,
    end: int,
    literal: set[int],
) -> list[str]:
    """
    Return boundary source with anchor candidates erased.
    """

    tokens: list[str] = []

    for index in range(start, end):
        if (
            index in literal
            or ANCHOR_CANDIDATE.fullmatch(lines[index]) is not None
        ):
            continue

        token = lines[index]
        if token == "" and tokens and tokens[-1] == "":
            continue

        tokens.append(token)

    return tokens


def _last_real_index(
    lines: list[str],
    start: int,
    end: int,
    literal: set[int],
) -> int | None:
    for index in range(end - 1, start - 1, -1):
        if index in literal:
            return index

        line = lines[index]
        if (
            line.strip()
            and line != "<br />"
            and ANCHOR_CANDIDATE.fullmatch(line) is None
        ):
            return index

    return None


def _section_findings(
    lines: list[str],
    literal: set[int],
    units: list[HeadingUnit],
) -> list[Finding]:
    """
    Return one deterministic finding for each malformed boundary.
    """

    findings: list[Finding] = []

    for position, unit in enumerate(units[1:], 1):
        previous = units[position - 1]
        segment_start = previous.heading + 1
        segment_end = unit.start
        last_real = _last_real_index(
            lines,
            segment_start,
            segment_end,
            literal,
        )
        direct_child = unit.level == previous.level + 1 and last_real is None
        first_boundary = (
            _boundary_tokens(
                lines,
                last_real + 1,
                segment_end,
                literal,
            )[:1]
            if last_real is not None
            else []
        )

        if direct_child:
            actual = _boundary_tokens(
                lines,
                segment_start,
                segment_end,
                literal,
            )
            valid = actual == []
            message = (
                "contentless direct parent and child must have no separator "
                "or blank"
            )
        elif (
            last_real is not None
            and lines[last_real].lower() == "</details>"
            and first_boundary == ["<br />"]
        ):
            actual = _boundary_tokens(
                lines,
                last_real + 1,
                segment_end,
                literal,
            )
            valid = actual == ["<br />", ""]
            message = (
                "details-close boundary must use its direct break with no "
                "second separator"
            )
        else:
            boundary_start = (
                last_real + 1 if last_real is not None else segment_start
            )
            actual = _boundary_tokens(
                lines,
                boundary_start,
                segment_end,
                literal,
            )
            valid = actual == ["", "<br />", ""]
            message = (
                "ordinary headed section needs blank, <br />, blank boundary"
            )

        if not valid:
            findings.append(
                Finding(
                    "MD.SECTION.BREAK",
                    unit.title + 1,
                    message,
                ),
            )

    return findings


def _heading_spacing_findings(
    lines: list[str],
    units: list[HeadingUnit],
) -> list[Finding]:
    """
    Return spacing findings for formal and recognized informal headings.
    """

    findings: list[Finding] = []

    for unit in units:
        if unit.heading + 1 >= len(lines):
            continue

        blanks, following = _blank_count(lines, unit.heading + 1)
        section_break_follows = (
            following < len(lines) and lines[following] == "<br />"
        )
        expected = 1 if section_break_follows else 0

        if following < len(lines) and blanks != expected:
            findings.append(
                Finding(
                    "MD.HEADING.SPACING",
                    unit.title + 1,
                    (
                        "heading needs one blank before an ordinary section "
                        "break and none before its first content block"
                    ),
                ),
            )

    return findings


def _ambiguous_informal_findings(
    lines: list[str],
    literal: set[int],
    units: list[HeadingUnit],
) -> list[Finding]:
    """
    Inventory emphasized-only lines not safely recognized as headings.
    """

    recognized = {unit.heading for unit in units if unit.informal}
    return [
        Finding(
            "MD.HEADING.INFORMAL",
            index + 1,
            "review whether standalone emphasis was intended as H7/H8",
            "advisory",
        )
        for index, line in enumerate(lines)
        if index not in literal
        and index not in recognized
        and informal_heading(line) is not None
    ]


def explicit_anchor_ids(text: str) -> dict[str, list[int]]:
    """
    Return decoded canonical anchor IDs and their source lines.
    """

    lines = text.splitlines()
    literal = fenced_indexes(lines)
    identifiers: dict[str, list[int]] = {}

    for index, line in enumerate(lines):
        if index in literal:
            continue

        match = CANONICAL_ANCHOR.fullmatch(line)
        if match is None:
            continue

        identifiers.setdefault(
            html.unescape(match.group("id")),
            [],
        ).append(index + 1)

    return identifiers


def _decode_fragment(fragment: str) -> str | None:
    try:
        return unquote_to_bytes(fragment).decode("utf-8", errors="strict")
    except (UnicodeDecodeError, ValueError):
        return None


def check_explicit_links(
    texts: dict[Path, str],
) -> dict[Path, list[Finding]]:
    """
    Check only links whose fragment names a present explicit ID.
    """

    resolved_texts = {
        file_path.resolve(): text for file_path, text in texts.items()
    }
    identifiers = {
        file_path: explicit_anchor_ids(text)
        for file_path, text in resolved_texts.items()
    }
    findings = {file_path: [] for file_path in resolved_texts}

    for source, text in resolved_texts.items():
        lines = text.splitlines()
        literal = fenced_indexes(lines)

        for index, line in enumerate(lines):
            if index in literal:
                continue

            for match in MARKDOWN_LINK.finditer(line):
                target = match.group("target")
                if (
                    target.startswith(
                        ("http://", "https://", "mailto:", "ftp://"),
                    )
                    or "#" not in target
                ):
                    continue

                relative, fragment = target.split("#", 1)
                decoded = _decode_fragment(fragment)
                if decoded is None:
                    continue

                target_path = (
                    source
                    if not relative
                    else (source.parent / unquote(relative)).resolve()
                )
                target_ids = identifiers.get(target_path)
                if not target_ids or decoded not in target_ids:
                    continue

                if len(target_ids[decoded]) != 1:
                    findings[source].append(
                        Finding(
                            "MD.ANCHOR.CANONICAL",
                            index + 1,
                            f"explicit-ID link is ambiguous: {target}",
                        ),
                    )

    return findings


LIST_ITEM = re.compile(
    r"^(?P<indent> *)(?P<marker>[-+*]|[0-9]{1,9}[.)])(?P<gap>[ \t]+)\S",
)
THEMATIC_BREAK = re.compile(
    r"^ {0,3}(?P<mark>[-*_])(?:[ \t]*(?P=mark)){2,}[ \t]*$",
)


@dataclasses.dataclass(frozen=True)
class ListItem:
    """
    Represent one list item and the item it nests under.
    """

    index: int
    marker: str
    depth: int
    marker_column: int
    parent_column: int


def _list_items(lines: list[str], literal: set[int]) -> list[ListItem]:
    """
    Return each list item with its depth and its parent's content column.

    The parser tracks the content column of each open item, as CommonMark does.
    A line that starts left of an open item's content column closes that item,
    unless it is a lazy continuation: plain text directly after paragraph text,
    with no blank line between, continues that paragraph and keeps every item
    open. A thematic break, such as '* * *', is never an item. A fence opener
    closes only the items it starts left of, and the fence body leaves every
    item as it was. Complex containers, such as a list inside a blockquote, are
    left to review.

    Parameters
    ----------
    lines : list[str]
        Physical Markdown source lines.
    literal : set[int]
        Zero-based indexes of fenced lines, which are never list structure.

    Returns
    -------
    items : list[ListItem]
        Each item's zero-based line index, marker, depth counting every
        enclosing list level, marker column, and the content column of the item
        it nests under, or 0 at the top level.
    """

    items: list[ListItem] = []

    # Each open item is its marker column and its content column.
    open_items: list[tuple[int, int]] = []
    after_text = False

    for index, line in enumerate(lines):
        width = len(line) - len(line.lstrip(" "))

        if index in literal:
            if index - 1 not in literal:
                while open_items and width < open_items[-1][1]:
                    open_items.pop()

            after_text = False

            continue

        if not line.strip():
            after_text = False

            continue

        item = LIST_ITEM.match(line)
        breaks = THEMATIC_BREAK.match(line) is not None

        if item is None or breaks:
            lazy = after_text and not breaks and ATX.match(line) is None

            while not lazy and open_items and width < open_items[-1][1]:
                open_items.pop()

            after_text = not breaks and ATX.match(line) is None

            continue

        marker_column = len(item.group("indent"))

        while open_items and marker_column < open_items[-1][1]:
            open_items.pop()

        marker = item.group("marker")
        parent_column = open_items[-1][1] if open_items else 0
        items.append(
            ListItem(
                index,
                marker,
                len(open_items),
                marker_column,
                parent_column,
            ),
        )
        content_column = marker_column + len(marker) + len(item.group("gap"))
        open_items.append((marker_column, content_column))
        after_text = True

    return items


def _list_marker_findings(items: list[ListItem]) -> list[Finding]:
    """
    Report unordered-list markers that break the depth alternation.

    'MD.LIST.MARKER' asks for '-' at the top level, '+' for children, '-' for
    grandchildren, and so on, and never '*'. Depth counts every enclosing list
    level, ordered levels included, so an unordered list inside an ordered list
    takes '+'.

    Parameters
    ----------
    items : list[ListItem]
        List items from '_list_items'.

    Returns
    -------
    findings : list[Finding]
        Deterministic 'MD.LIST.MARKER' findings.
    """

    findings: list[Finding] = []

    for item in items:
        if item.marker not in "-+*":
            continue

        expected = "-" if item.depth % 2 == 0 else "+"

        if item.marker == "*":
            message = (
                f"unordered-list marker '*' is not used; depth {item.depth} "
                f"takes '{expected}'"
            )
        elif item.marker != expected:
            message = (
                f"unordered-list marker '{item.marker}' at depth "
                f"{item.depth} should be '{expected}'; markers alternate "
                "'-', '+', '-' by depth"
            )
        else:
            continue

        findings.append(
            Finding("MD.LIST.MARKER", item.index + 1, message),
        )

    return findings


CLOSING_ATX = re.compile(r"(?:^|[ \t]+)#+[ \t]*$")


def _heading_stop_findings(units: list[HeadingUnit]) -> list[Finding]:
    """
    Report formal and recognized informal headings that end in a full stop.

    'MD.HEADING.CASE' forbids a terminal period and leaves capitalization and
    other punctuation to review. An optional ATX closing sequence is not part
    of the title. A trailing ellipsis is other punctuation, so a title ending
    in two or more periods is left to review.

    Parameters
    ----------
    units : list[HeadingUnit]
        Heading units from the shared fence-aware parser.

    Returns
    -------
    findings : list[Finding]
        Deterministic 'MD.HEADING.CASE' findings.
    """

    findings: list[Finding] = []

    for unit in units:
        title = CLOSING_ATX.sub("", unit.text).rstrip()

        if not title.endswith(".") or title.endswith(".."):
            continue

        findings.append(
            Finding(
                "MD.HEADING.CASE",
                unit.heading + 1,
                "heading ends with a full stop; drop the terminal period",
            ),
        )

    return findings


def _fence_style_findings(lines: list[str]) -> list[Finding]:
    """
    Report tilde fences and fences without an info string.

    'MD.FENCE.STYLE' prefers backtick fences and a language info string, and
    permits a tilde fence or an unlabeled fence only in cases a reader must
    judge, so both findings are advisory candidates. Only an opening fence is
    judged: a fence line inside a longer fence of the same character, or one of
    the other character, is literal content.

    Parameters
    ----------
    lines : list[str]
        Physical Markdown source lines.

    Returns
    -------
    findings : list[Finding]
        Advisory 'MD.FENCE.STYLE' findings.
    """

    findings: list[Finding] = []
    opened: tuple[str, int] | None = None

    for index, line in enumerate(lines):
        fence = FENCE.match(line)

        if fence is None:
            continue

        marker = fence.group("marker")
        info = fence.group("info").strip()

        if opened is not None:
            closes = (
                marker[0] == opened[0]
                and len(marker) >= opened[1]
                and not info
            )

            if closes:
                opened = None

            continue

        opened = (marker[0], len(marker))

        if marker[0] == "~":
            findings.append(
                Finding(
                    "MD.FENCE.STYLE",
                    index + 1,
                    "use a backtick fence unless a tilde fence is materially "
                    "clearer",
                    "advisory",
                ),
            )

        if not info:
            findings.append(
                Finding(
                    "MD.FENCE.STYLE",
                    index + 1,
                    "give the fence a language info string, or 'text' for "
                    "plain literal output",
                    "advisory",
                ),
            )

    return findings


QUOTE_CODE_SPAN = re.compile(r"(`+)(?!`).+?(?<!`)\1(?!`)")
QUOTE_TAG = re.compile(
    r"<(?:[A-Za-z/!?][^<>]*|[A-Za-z][A-Za-z0-9+.-]*:[^<>\s]*)>",
)
QUOTE_LINK_TARGET = re.compile(r"\]\((?:[^()]|\([^()]*\))*\)")
QUOTE_ESCAPE = re.compile(r"\\[\"']")
REFERENCE_DEFINITION = re.compile(r"^ {0,3}\[[^\]]+\]:\s")
BLOCKQUOTE_PREFIX = re.compile(r"^ {0,3}(?:> ?)+")


def _quote_findings(lines: list[str]) -> list[Finding]:
    """
    Report prose lines that hold a straight quote.

    'MD.PROSE.QUOTES' asks for curly quotes in prose and keeps straight quotes
    where they are syntax. Each line loses its blockquote markers first, so a
    fence inside a blockquote or a list item is found like any other. Fenced
    lines and reference-link definitions are skipped, and code spans, HTML
    tags, autolinks, link and image targets with their titles, and escaped
    quotes are blanked before the line is searched. A table whose header names
    a 'Canonical description' column holds help text and is skipped.

    Parameters
    ----------
    lines : list[str]
        Physical Markdown source lines.

    Returns
    -------
    findings : list[Finding]
        Deterministic 'MD.PROSE.QUOTES' findings, one per line.
    """

    findings: list[Finding] = []
    fence: tuple[str, int] | None = None
    help_table = False

    for index, line in enumerate(lines):
        body = BLOCKQUOTE_PREFIX.sub("", line)
        opener = FENCE.match(body.lstrip(" "))
        cells = split_pipe_row(body)

        # A table with a 'Canonical description' column holds help text,
        # which keeps help's straight quotes.
        help_table = cells is not None and (
            help_table or "Canonical description" in cells
        )

        if help_table:
            continue

        if fence is not None:
            closes = (
                opener is not None
                and opener.group("marker")[0] == fence[0]
                and len(opener.group("marker")) >= fence[1]
                and not opener.group("info").strip()
            )

            if closes:
                fence = None

            continue

        if opener is not None:
            marker = opener.group("marker")
            fence = (marker[0], len(marker))

            continue

        if REFERENCE_DEFINITION.match(body):
            continue

        for pattern in (
            QUOTE_CODE_SPAN,
            QUOTE_TAG,
            QUOTE_LINK_TARGET,
            QUOTE_ESCAPE,
        ):
            body = pattern.sub(lambda match: " " * len(match.group(0)), body)

        if '"' in body or "'" in body:
            findings.append(
                Finding(
                    "MD.PROSE.QUOTES",
                    index + 1,
                    "prose holds a straight quote; write curly quotes",
                ),
            )

    return findings


def check_text(text: str) -> list[Finding]:
    """
    Return deterministic and advisory findings for one Markdown source.

    Parameters
    ----------
    text : str
        Markdown source to inspect.

    Returns
    -------
    findings : list[Finding]
        Deterministic and advisory policy findings.
    """

    lines = text.splitlines()
    literal = fenced_indexes(lines)

    units = heading_units(lines)
    findings: list[Finding] = []

    if not text.startswith("\n") or text.startswith("\n\n"):
        findings.append(
            Finding(
                "MD.FILE.BOUNDARY",
                1,
                "file must begin with exactly one line feed",
            ),
        )
    elif units:
        first_nonempty = next(
            (index for index, line in enumerate(lines) if line.strip()),
            None,
        )

        if first_nonempty != units[0].start:
            findings.append(
                Finding(
                    "MD.FILE.BOUNDARY",
                    1,
                    (
                        "first heading unit must immediately follow the "
                        "leading line feed"
                    ),
                ),
            )

    if not text.endswith("\n") or text.endswith("\n\n"):
        findings.append(
            Finding(
                "MD.FILE.BOUNDARY",
                max(1, len(lines)),
                "file must end with one terminal line feed and no empty line",
            ),
        )

    findings.extend(
        Finding("MD.FENCE.CLOSED", line, message)
        for line, message in fence_errors(text)
    )
    findings.extend(_anchor_findings(lines, literal))
    findings.extend(_heading_spacing_findings(lines, units))
    findings.extend(_section_findings(lines, literal, units))
    findings.extend(_ambiguous_informal_findings(lines, literal, units))
    items = _list_items(lines, literal)
    findings.extend(_list_marker_findings(items))
    findings.extend(_heading_stop_findings(units))
    findings.extend(_fence_style_findings(lines))
    findings.extend(_quote_findings(lines))

    parent_columns = {item.index: item.parent_column for item in items}
    index = 0

    while index < len(lines):
        line = lines[index]

        if index in literal:
            index += 1

            continue

        if "\t" in line[: len(line) - len(line.lstrip(" \t"))]:
            findings.append(
                Finding(
                    "MD.INDENT.SPACES",
                    index + 1,
                    "structural indentation contains a tab",
                ),
            )

        canonical_quote = canonical_blockquote(line)

        if canonical_quote is not None and canonical_quote != line:
            findings.append(
                Finding(
                    "MD.BLOCKQUOTE.MARKER",
                    index + 1,
                    (
                        "blockquote text and nested markers require one "
                        "space; an empty quoted separator is exactly '>'"
                    ),
                ),
            )

        if line.rstrip().endswith(":"):
            blanks, following = _blank_count(lines, index + 1)

            if following < len(lines):
                list_or_fence = bool(
                    FENCE.match(lines[following])
                    or LIST.match(lines[following])
                    or BLOCKQUOTE.match(lines[following]),
                )
                table_follows = False

                if following + 1 < len(lines):
                    table = parse_table(lines[following : following + 2])
                    table_follows = table is not None

                expected = 1 if table_follows else 0

                if (list_or_fence or table_follows) and blanks != expected:
                    findings.append(
                        Finding(
                            "MD.COLON.STRUCTURE",
                            index + 1,
                            (
                                "colon needs one blank before a table and "
                                "none before a list, fence, or blockquote"
                            ),
                        ),
                    )

        list_match = LIST.match(line)

        if list_match is not None:
            indent = list_match.group("indent")
            parent_column = parent_columns.get(index)

            # A nested list sits at its parent item's content column, and a
            # top-level list at column zero.
            if parent_column is None and len(indent) % 2:
                findings.append(
                    Finding(
                        "MD.LIST.INDENT",
                        index + 1,
                        "list indentation must use two-space levels",
                    ),
                )
            elif parent_column is not None and len(indent) != parent_column:
                findings.append(
                    Finding(
                        "MD.LIST.INDENT",
                        index + 1,
                        f"list item starts at column {len(indent)}; its "
                        f"parent's content column is {parent_column}",
                    ),
                )

            blanks, following = _blank_count(lines, index + 1)

            if (
                following < len(lines)
                and LIST.match(lines[following])
                and blanks != 0
                and not starts_new_list(lines, following)
            ):
                findings.append(
                    Finding(
                        "MD.LIST.SPACING",
                        following + 1,
                        "ordinary list peers and nested lists remain tight",
                    ),
                )

        if index + 1 < len(lines) and split_pipe_row(line) is not None:
            end = index + 2

            while end < len(lines) and split_pipe_row(lines[end]) is not None:
                end += 1

            table = parse_table(lines[index:end])

            if table is not None:
                actual = "\n".join(lines[index:end])

                if actual != format_table(table):
                    findings.append(
                        Finding(
                            "MD.TABLE.CANONICAL",
                            index + 1,
                            "GFM table is not in canonical source form",
                        ),
                    )

                findings.extend(
                    Finding(
                        "MD.TABLE.CANONICAL",
                        row + 1,
                        "GFM table row holds an emoji; keep emoji out of "
                        "table cells",
                    )
                    for row in range(index, end)
                    if contains_emoji(lines[row])
                )

                index = end

                continue

        index += 1

    if format_document(text) != text:
        findings.append(
            Finding(
                "MD.PROSE.UNWRAP",
                1,
                "explicit formatter would change prose or block spacing",
                "advisory",
            ),
        )

    return findings


def main(argv: list[str] | None = None) -> int:
    """
    Check explicit paths or the maintained repository Markdown scope.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    status : int
        Zero when deterministic Markdown checks pass and one otherwise.
    """

    parser = argparse.ArgumentParser()
    parser.add_argument("paths", nargs="*", type=Path)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--json", action="store_true")
    parser.add_argument(
        "--counts",
        action="store_true",
        help=(
            "Print the inspected-file count and the finding count of each "
            "class and rule as '|'-separated lines instead of the findings."
        ),
    )
    parser.add_argument(
        "--fail-on",
        choices=("deterministic", "all", "none"),
        default="deterministic",
        help="Select which finding class determines the exit status.",
    )
    args = parser.parse_args(argv)
    root = args.root.resolve()
    paths = args.paths or maintained_markdown(root)

    texts: dict[Path, str] = {}

    for file_path in paths:
        absolute = file_path if file_path.is_absolute() else root / file_path
        if (
            absolute.parent == root / "docs/standards"
            and absolute.name.startswith("bak.")
        ):
            continue

        texts[absolute.resolve()] = absolute.read_text(encoding="utf-8")

    link_findings = check_explicit_links(texts)
    output: list[dict[str, object]] = []

    for absolute, text in texts.items():
        relative = absolute.relative_to(root).as_posix()
        findings = check_text(text)
        findings.extend(link_findings[absolute])

        if (
            absolute.parent == root / "docs/standards"
            and not absolute.name.startswith("bak.")
        ):
            findings.extend(check_standard_sections(text))

        for finding in findings:
            output.append({"path": relative, **dataclasses.asdict(finding)})

    if args.counts:
        counts: dict[tuple[str, str], int] = {}

        for item in output:
            key = (str(item["classification"]), str(item["rule_id"]))
            counts[key] = counts.get(key, 0) + 1

        print(f"inspected|{len(texts)}")

        for (classification, rule_id), number in sorted(counts.items()):
            print(f"{classification}|{rule_id}|{number}")
    elif args.json:
        print(json.dumps(output, indent=2, sort_keys=True))
    else:
        for finding in output:
            print(
                f"{finding['rule_id']}: {finding['path']}:"
                f"{finding['line']}: {finding['message']}",
            )

    if args.fail_on == "none":
        return 0

    if args.fail_on == "all":
        return 1 if output else 0

    return (
        1
        if any(item["classification"] == "deterministic" for item in output)
        else 0
    )


if __name__ == "__main__":
    raise SystemExit(main())
