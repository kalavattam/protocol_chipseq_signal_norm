#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_markdown_policy.py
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
Unit tests for pure Markdown checker and formatter primitives.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from dev.audit.markdown_policy import (
    check_explicit_links,
    check_standard_sections,
    check_text,
)
from dev.tools.markdown_format import (
    contains_emoji,
    convert_delimited,
    format_deterministic,
    format_document,
)
from dev.tools.markdown_format import (
    main as formatter_main,
)

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests/fixtures/markdown"


def read(relative: str) -> str:
    """
    Read one Markdown fixture.
    """

    return (FIXTURES / relative).read_text(encoding="utf-8")


@pytest.mark.parametrize(
    "fixture",
    [
        "accepted/basic.md",
        "accepted/anchors.md",
        "accepted/section_boundaries.md",
        "accepted/list_markers.md",
        "accepted/list_indent.md",
        "accepted/table_emoji.md",
        "accepted/list_kinds.md",
        "accepted/quotes.md",
        "accepted/heading_stops.md",
        "accepted/fence_style.md",
    ],
)
def test_accepted_fixture_has_no_deterministic_findings(
    fixture: str,
) -> None:
    findings = check_text(read(fixture))

    assert not [
        item for item in findings if item.classification == "deterministic"
    ]


def section_count(text: str) -> int:
    """
    Return deterministic section-boundary finding count.
    """

    return sum(item.rule_id == "MD.SECTION.BREAK" for item in check_text(text))


def section_signature(text: str) -> tuple[tuple[str, str], ...]:
    """
    Return line-number-independent section decisions.
    """

    return tuple(
        (item.message, item.classification)
        for item in check_text(text)
        if item.rule_id == "MD.SECTION.BREAK"
    )


def anchored(heading: str, identifier: str, present: bool) -> str:
    """
    Return one heading with an optional canonical explicit anchor.
    """

    if not present:
        return heading

    return f'<a id="{identifier}"></a>\n{heading}'


@pytest.mark.parametrize("with_anchor", [False, True])
def test_ordinary_boundary_anchor_transparency(
    with_anchor: bool,
) -> None:
    valid = (
        "\n# Title\nContent.\n\n<br />\n\n"
        + anchored("## Later", "later", with_anchor)
        + "\nBody.\n"
    )
    invalid = (
        "\n# Title\nContent.\n"
        + anchored("## Later", "later", with_anchor)
        + "\nBody.\n"
    )

    assert section_count(valid) == 0
    assert section_count(invalid) == 1


@pytest.mark.parametrize("parent_anchor", [False, True])
@pytest.mark.parametrize("child_anchor", [False, True])
def test_contentless_parent_child_anchor_matrix(
    parent_anchor: bool,
    child_anchor: bool,
) -> None:
    valid = (
        "\n# Title\n"
        + anchored("## Parent", "parent", parent_anchor)
        + "\n"
        + anchored("### Child", "child", child_anchor)
        + "\nBody.\n"
    )
    invalid = valid.replace(
        anchored("### Child", "child", child_anchor),
        "\n<br />\n\n" + anchored("### Child", "child", child_anchor),
    )

    assert section_count(valid) == 0
    assert section_count(invalid) == 1


@pytest.mark.parametrize("with_anchor", [False, True])
def test_parent_content_requires_ordinary_boundary(
    with_anchor: bool,
) -> None:
    heading = anchored("### Child", "child", with_anchor)
    valid = f"\n# Title\n## Parent\nContent.\n\n<br />\n\n{heading}\nBody.\n"
    invalid = f"\n# Title\n## Parent\nContent.\n{heading}\nBody.\n"

    assert section_count(valid) == 0
    assert section_count(invalid) == 1


@pytest.mark.parametrize(
    ("later", "identifier"),
    [("## Sibling", "sibling"), ("# Shallower", "shallower")],
)
@pytest.mark.parametrize("with_anchor", [False, True])
def test_empty_sibling_and_shallower_use_ordinary_boundary(
    later: str,
    identifier: str,
    with_anchor: bool,
) -> None:
    heading = anchored(later, identifier, with_anchor)
    valid = f"\n# Title\n## Empty\n\n<br />\n\n{heading}\nBody.\n"
    invalid = f"\n# Title\n## Empty\n{heading}\nBody.\n"

    assert section_count(valid) == 0
    assert section_count(invalid) == 1


@pytest.mark.parametrize("with_anchor", [False, True])
def test_details_close_boundary_anchor_transparency(
    with_anchor: bool,
) -> None:
    heading = anchored("## Later", "later", with_anchor)
    prefix = (
        "\n# Title\n<details>\n<summary>More</summary>\n"
        "Content.\n</details>\n<br />\n\n"
    )
    valid = f"{prefix}{heading}\nBody.\n"
    invalid = f"{prefix}<br />\n\n{heading}\nBody.\n"

    assert section_count(valid) == 0
    assert section_count(invalid) == 1


@pytest.mark.parametrize("with_anchor", [False, True])
def test_doubled_ordinary_break_is_prohibited(
    with_anchor: bool,
) -> None:
    heading = anchored("## Later", "later", with_anchor)
    source = f"\n# Title\nContent.\n\n<br />\n\n<br />\n\n{heading}\nBody.\n"

    assert section_count(source) == 1


@pytest.mark.parametrize(
    "template",
    [
        "\n# Title\nContent.\n\n<br />\n\n{unit}\nBody.\n",
        "\n# Title\nContent.\n{unit}\nBody.\n",
        ("\n# Title\n## Parent\nContent.\n\n<br />\n\n{unit}\nBody.\n"),
        ("\n# Title\n## Empty\n\n<br />\n\n{unit}\nBody.\n"),
        (
            "\n# Title\n<details>\n<summary>More</summary>\n"
            "Content.\n</details>\n<br />\n\n{unit}\nBody.\n"
        ),
        ("\n# Title\nContent.\n\n<br />\n\n<br />\n\n{unit}\nBody.\n"),
    ],
)
def test_anchor_presence_keeps_boundary_decisions_identical(
    template: str,
) -> None:
    without = template.format(unit="## Later")
    with_anchor = template.format(unit='<a id="later"></a>\n## Later')

    assert section_signature(without) == section_signature(with_anchor)


def test_parent_and_child_anchor_matrix_has_identical_decisions() -> None:
    signatures = []

    for parent_anchor in (False, True):
        for child_anchor in (False, True):
            source = (
                "\n# Title\n"
                + anchored("## Parent", "parent", parent_anchor)
                + "\n"
                + anchored("### Child", "child", child_anchor)
                + "\nBody.\n"
            )
            signatures.append(section_signature(source))

    assert signatures == [signatures[0]] * 4


def test_noncanonical_adjacent_anchor_has_independent_diagnostic() -> None:
    without = "\n# Title\nContent.\n\n<br />\n\n## Later\nBody.\n"
    with_invalid = without.replace(
        "## Later",
        '<a name="later"></a>\n## Later',
    )

    assert section_count(without) == section_count(with_invalid) == 0
    assert "MD.ANCHOR.CANONICAL" in {
        item.rule_id for item in check_text(with_invalid)
    }


def test_informal_heading_recognition_does_not_require_conformance() -> None:
    source = (
        "\n# Title\n\n<br />\n\n###### Parent\n\n<br />\n\n**Child**\nBody.\n"
    )

    findings = check_text(source)

    assert section_count(source) == 1
    assert not [
        item for item in findings if item.rule_id == "MD.HEADING.INFORMAL"
    ]


def test_ambiguous_emphasis_remains_visible_advisory() -> None:
    source = "\n# Title\nContent.\n*Possible H8 or prose.*\n"

    findings = check_text(source)

    assert section_count(source) == 0
    assert [
        item
        for item in findings
        if item.rule_id == "MD.HEADING.INFORMAL"
        and item.classification == "advisory"
    ]


def test_section_fixture_covers_accepted_and_rejected_forms() -> None:
    assert section_count(read("accepted/section_boundaries.md")) == 0
    assert section_count(read("rejected/section_boundaries.md")) == 6


def test_anchor_fixture_reports_independent_defects() -> None:
    findings = [
        item
        for item in check_text(read("rejected/anchors.md"))
        if item.rule_id == "MD.ANCHOR.CANONICAL"
    ]
    messages = {item.message for item in findings}
    expected = "heading anchor must be immediately followed by one heading"

    assert 'heading anchor must use exact <a id="ID"></a> source' in messages
    assert expected in messages
    assert "consecutive heading anchors are prohibited" in messages
    assert any("duplicated" in message for message in messages)


def test_explicit_links_are_narrow_and_exact(tmp_path: Path) -> None:
    target = tmp_path / "target.md"
    source = tmp_path / "source.md"
    texts = {
        target: (
            '\n# Target\n<a id="exact"></a>\n'
            '## First\n\n<br />\n\n<a id="exact"></a>\n## Second\n'
        ),
        source: (
            "\n# Source\n[Explicit](target.md#exact) and "
            "[generated](target.md#renderer-fragment).\n"
        ),
    }

    findings = check_explicit_links(texts)

    assert len(findings[source.resolve()]) == 1
    assert "explicit-ID link is ambiguous" in (
        findings[source.resolve()][0].message
    )


def test_fenced_anchor_and_boundary_examples_are_literal() -> None:
    source = (
        '\n# Title\n```markdown\n<a id="same"></a>\n'
        '<a id="same"></a>\n## Literal\n```\n'
    )
    owned = {
        "MD.ANCHOR.CANONICAL",
        "MD.SECTION.BREAK",
    }

    assert not [item for item in check_text(source) if item.rule_id in owned]


@pytest.mark.parametrize(
    ("leading", "has_finding"),
    [("", True), ("\n", False), ("\n\n", True), ("\n\n\n", True)],
)
def test_file_boundary_complete_leading_line_feed_matrix(
    leading: str,
    has_finding: bool,
) -> None:
    """
    Cover zero, one, and two-or-more leading line feeds directly.
    """

    findings = [
        item
        for item in check_text(f"{leading}# Title\nBody.\n")
        if item.rule_id == "MD.FILE.BOUNDARY" and item.line == 1
    ]

    assert bool(findings) is has_finding


@pytest.mark.parametrize(
    ("terminal", "has_finding"),
    [("", True), ("\n", False), ("\n\n", True), ("\n\n\n", True)],
)
def test_file_boundary_complete_terminal_line_feed_matrix(
    terminal: str,
    has_finding: bool,
) -> None:
    """
    Cover zero, one, and two-or-more terminal line feeds directly.
    """

    findings = [
        item
        for item in check_text(f"\n# Title\nBody.{terminal}")
        if item.rule_id == "MD.FILE.BOUNDARY" and item.line != 1
    ]

    assert bool(findings) is has_finding


def test_colon_structure_finding_has_exact_owned_identity() -> None:
    """
    Keep constructor order and the deterministic diagnostic stable.
    """

    findings = [
        item
        for item in check_text("\n# Title\nIntro:\n\n- item\n")
        if item.rule_id == "MD.COLON.STRUCTURE"
    ]

    assert findings == [
        type(findings[0])(
            rule_id="MD.COLON.STRUCTURE",
            line=3,
            message=(
                "colon needs one blank before a table and none before a list, "
                "fence, or blockquote"
            ),
            classification="deterministic",
        ),
    ]


@pytest.mark.parametrize(
    ("following", "blank_count"),
    [
        ("Paragraph.", 0),
        ("- Item.", 0),
        ("```text\nliteral\n```", 0),
        ("> Quoted.", 0),
        ("| A | B |\n| :--- | :--- |\n| C | D |", 0),
    ],
)
def test_heading_first_content_has_no_blank(
    following: str,
    blank_count: int,
) -> None:
    gap = "\n" * (blank_count + 1)
    source = f"\n# Title{gap}{following}\n"

    assert not [
        item
        for item in check_text(source)
        if item.rule_id == "MD.HEADING.SPACING"
    ]


@pytest.mark.parametrize(
    ("following", "blank_count"),
    [
        ("- Item.", 0),
        ("```text\nliteral\n```", 0),
        ("> Quoted.", 0),
        ("| A | B |\n| :--- | :--- |\n| C | D |", 1),
    ],
)
def test_colon_structure_uses_block_specific_spacing(
    following: str,
    blank_count: int,
) -> None:
    gap = "\n" * (blank_count + 1)
    source = f"\n# Title\nIntroduced:{gap}{following}\n"

    assert not [
        item
        for item in check_text(source)
        if item.rule_id == "MD.COLON.STRUCTURE"
    ]


def test_table_gap_reports_its_owning_rule() -> None:
    heading_gap = (
        "\n# Title\n\n| A    | B    |\n| :--- | :--- |\n| C    | D    |\n"
    )
    colon_gap = (
        "\n# Title\nIntroduced:\n"
        "| A    | B    |\n"
        "| :--- | :--- |\n"
        "| C    | D    |\n"
    )

    assert {
        item.rule_id
        for item in check_text(heading_gap)
        if item.classification == "deterministic"
    } == {"MD.HEADING.SPACING"}
    assert {
        item.rule_id
        for item in check_text(colon_gap)
        if item.classification == "deterministic"
    } == {"MD.COLON.STRUCTURE"}


@pytest.mark.parametrize(
    ("fixture", "rule_id"),
    [
        ("rejected/unclosed_fence.md", "MD.FENCE.CLOSED"),
        ("rejected/spacing.md", "MD.FILE.BOUNDARY"),
        ("rejected/spacing.md", "MD.HEADING.SPACING"),
        ("rejected/spacing.md", "MD.COLON.STRUCTURE"),
        ("rejected/spacing.md", "MD.LIST.SPACING"),
        ("rejected/anchors.md", "MD.ANCHOR.CANONICAL"),
        ("rejected/section_boundaries.md", "MD.SECTION.BREAK"),
    ],
)
def test_rejected_fixtures_report_owned_rules(
    fixture: str,
    rule_id: str,
) -> None:
    assert rule_id in {item.rule_id for item in check_text(read(fixture))}


def test_formatter_matches_expected_and_is_idempotent() -> None:
    expected = read("format/expected.md")
    actual = format_document(read("format/input.md"))

    assert actual == expected
    assert format_document(actual) == actual


def test_deterministic_formatter_preserves_deferred_behaviors() -> None:
    source = (
        "\n# Title\n\nHard-wrapped prose that must\nremain wrapped.\n\n"
        "<details>\n<summary>More</summary>\n### Child\n</details>\n"
        "\nValues:\n| A | B |\n| --- | ---: |\n| x | 界 |\n"
    )
    expected = (
        "\n# Title\nHard-wrapped prose that must\nremain wrapped.\n\n"
        "<details>\n<summary>More</summary>\n\n<br />\n\n"
        "### Child\n</details>\n"
        "\nValues:\n\n| A    | B    |\n| :--- | ---: |\n"
        "| x    | 界   |\n"
    )
    actual = format_deterministic(source)

    assert actual == expected
    assert format_deterministic(actual) == actual


def test_deterministic_formatter_preserves_fenced_literals() -> None:
    source = "\n# Title\n```markdown\n## Literal\nA | B\n--- | ---\n```\n"

    assert format_deterministic(source) == source


def test_nested_fence_fixtures_preserve_outer_literal_bytes() -> None:
    accepted = read("accepted/nested_fences.md")
    expected = read("format/nested_fences_expected.md")
    actual = format_document(read("format/nested_fences_input.md"))

    assert not [
        item
        for item in check_text(accepted)
        if item.classification == "deterministic"
    ]
    assert actual == expected
    assert format_document(actual) == actual

    opener = "````````````markdown\n"
    closer = "````````````\n"
    accepted_body = accepted.split(opener, 1)[1].rsplit(closer, 1)[0]
    formatted_body = (
        format_document(accepted)
        .split(opener, 1)[1]
        .rsplit(
            closer,
            1,
        )[0]
    )

    assert formatted_body == accepted_body


def test_shorter_nested_fence_does_not_close_outer_fence() -> None:
    rejected = read("rejected/nested_fences.md")

    findings = check_text(rejected)

    assert [item for item in findings if item.rule_id == "MD.FENCE.CLOSED"]


def test_other_character_fence_run_remains_literal() -> None:
    boundary = read("boundary/nested_fences.md")

    assert not [
        item
        for item in check_text(boundary)
        if item.classification == "deterministic"
    ]
    assert format_document(boundary) == boundary


def test_blockquote_owner_is_exact_and_nonoverlapping() -> None:
    accepted = check_text(read("accepted/blockquotes.md"))
    rejected = check_text(read("rejected/blockquotes.md"))
    boundary = check_text(read("boundary/blockquotes.md"))
    nonapplicable = check_text(read("nonapplicable/blockquotes.md"))

    assert not [
        item for item in accepted if item.rule_id == "MD.BLOCKQUOTE.MARKER"
    ]
    assert {
        item.rule_id
        for item in rejected
        if item.classification == "deterministic"
    } == {"MD.BLOCKQUOTE.MARKER"}
    assert not [
        item for item in boundary if item.rule_id == "MD.BLOCKQUOTE.MARKER"
    ]
    assert not [
        item
        for item in nonapplicable
        if item.rule_id == "MD.BLOCKQUOTE.MARKER"
    ]


def test_blockquote_formatter_is_bounded_and_idempotent() -> None:
    expected = read("format/blockquotes_expected.md")
    actual = format_document(read("format/blockquotes_input.md"))

    assert actual == expected
    assert format_document(actual) == actual


def test_blockquote_formatter_preserves_content_indentation() -> None:
    source = "\n> command \\\n>     --option value\n"

    assert format_deterministic(source) == source


def test_deterministic_formatter_handles_anchor_boundary_cluster() -> None:
    source = (
        '\n# Title\nBody.\n\n<a id="later"></a>\n\n<br />\n\n'
        '<a id="later"></a>\n## Later\nBody.\n'
    )
    expected = (
        '\n# Title\nBody.\n\n<br />\n\n<a id="later"></a>\n## Later\nBody.\n'
    )
    actual = format_deterministic(source)

    assert actual == expected
    assert format_deterministic(actual) == actual


def test_deterministic_formatter_does_not_guess_distinct_ids() -> None:
    source = (
        '\n# Title\nBody.\n\n<a id="first"></a>\n\n<br />\n\n'
        '<a id="second"></a>\n## Later\nBody.\n'
    )

    assert format_deterministic(source) == source


def test_proposed_mode_is_preview_only(tmp_path: Path) -> None:
    path = tmp_path / "sample.md"
    path.write_text("\n# Title\nHard\nwrapped.\n", encoding="utf-8")

    with pytest.raises(SystemExit, match="2"):
        formatter_main(["--mode", "proposed", "--write", str(path)])

    assert path.read_text(encoding="utf-8") == "\n# Title\nHard\nwrapped.\n"


def test_delimited_conversion_requires_explicit_equal_width_rows() -> None:
    output = convert_delimited("Name\tValue\nA\t界\n", "\t")

    assert "| Name | Value |" in output

    with pytest.raises(ValueError, match="equal column counts"):
        convert_delimited("a,b\n1\n", ",")


def test_standard_rule_sections_require_canonical_fields_and_order() -> None:
    """
    Require all canonical standards fields in their source order.
    """

    assert not check_standard_sections(read("accepted/standard_section.md"))

    findings = check_standard_sections(read("rejected/standard_section.md"))
    messages = {item.message for item in findings}

    assert "rule fields must appear in canonical order" in messages
    assert (
        "**Classification:** must immediately follow the heading" in messages
    )
    assert "rule section is missing **Scope:**" in messages
    assert {item.rule_id for item in findings} == {"MD.STANDARD.SECTION"}


def test_standard_rule_sections_reject_idless_h2() -> None:
    """
    Do not let an ID-less maintained H2 disappear from review.
    """

    findings = check_standard_sections(
        "\n# Standard\nIntro.\n\n<br />\n\n## Hidden policy\nText.\n",
    )

    assert [item.message for item in findings] == [
        "maintained standards H2 is missing a rule ID",
    ]


def marker_lines(relative: str) -> list[int]:
    """
    Return the lines of one fixture's list-marker findings.
    """

    findings = check_text(read(relative))

    return [item.line for item in findings if item.rule_id == "MD.LIST.MARKER"]


def test_list_markers_accept_depth_alternation() -> None:
    """
    Alternating markers, an ordered level, and a fenced star pass.
    """

    assert marker_lines("accepted/list_markers.md") == []


def test_list_markers_leave_thematic_breaks_alone() -> None:
    """
    Thematic breaks such as '* * *' and '- - -' are not list items.
    """

    assert marker_lines("nonapplicable/list_markers.md") == []


def test_list_markers_report_each_break_as_blocking() -> None:
    """
    A star, a repeated marker, and an unordered child of an ordered item fail.
    """

    findings = [
        item
        for item in check_text(read("rejected/list_markers.md"))
        if item.rule_id == "MD.LIST.MARKER"
    ]

    assert [item.line for item in findings] == [3, 5, 6, 7, 9, 11, 14]
    assert {item.classification for item in findings} == {"deterministic"}
    assert "'*' is not used" in findings[0].message


def indent_lines(relative: str) -> list[int]:
    """
    Return the lines of one fixture's list-indentation findings.
    """

    findings = check_text(read(relative))

    return [item.line for item in findings if item.rule_id == "MD.LIST.INDENT"]


def test_list_indent_accepts_the_parent_content_column() -> None:
    """
    Three spaces under '1. ', four under '10. ', and two under '-' pass.
    """

    assert indent_lines("accepted/list_indent.md") == []


def test_list_indent_rejects_every_other_column() -> None:
    """
    An item off its parent's content column fails, at odd or even columns.
    """

    findings = {
        item.line: item.classification
        for item in check_text(read("rejected/list_indent.md"))
        if item.rule_id == "MD.LIST.INDENT"
    }

    assert findings == {
        4: "deterministic",
        6: "deterministic",
        8: "deterministic",
        10: "deterministic",
        12: "deterministic",
        17: "deterministic",
    }


@pytest.mark.parametrize(
    ("text", "found"),
    [
        ("plain", False),
        ("\u2713", False),
        ("\u00a9", False),
        ("\u754c", False),
        ("\U0001f600", True),
        ("\u231a", True),
        ("\u2714\ufe0f", True),
        ("\U0001f1fa\U0001f1f8", True),
        ("1\ufe0f\u20e3", True),
    ],
)
def test_contains_emoji_reads_presentation_and_the_selector(
    text: str,
    found: bool,
) -> None:
    """
    Emoji_Presentation and U+FE0F count; text-presentation symbols do not.
    """

    assert contains_emoji(text) is found


def emoji_lines(relative: str) -> list[int]:
    """
    Return the lines of one fixture's table-emoji findings.
    """

    return [
        item.line
        for item in check_text(read(relative))
        if item.rule_id == "MD.TABLE.CANONICAL" and "emoji" in item.message
    ]


def test_table_emoji_accepts_symbols_prose_and_fences() -> None:
    """
    Text symbols in cells, an emoji in prose, and a fenced table pass.
    """

    assert emoji_lines("accepted/table_emoji.md") == []


def test_table_emoji_rejects_each_row_as_blocking() -> None:
    """
    Each table row holding an emoji fails with a deterministic finding.
    """

    findings = [
        item
        for item in check_text(read("rejected/table_emoji.md"))
        if "emoji" in item.message
    ]

    assert [item.line for item in findings] == [5, 6, 8, 9]
    assert {item.classification for item in findings} == {"deterministic"}


def spacing_lines(relative: str) -> list[int]:
    """
    Return the lines of one fixture's list-spacing findings.
    """

    findings = check_text(read(relative))

    return [
        item.line for item in findings if item.rule_id == "MD.LIST.SPACING"
    ]


def test_list_spacing_allows_a_blank_between_list_types() -> None:
    """
    A blank line between a bulleted and a numbered list passes.
    """

    assert spacing_lines("accepted/list_kinds.md") == []


def test_formatter_keeps_a_blank_between_list_types() -> None:
    """
    Both formatter modes keep the blank lines between lists of two types.
    """

    text = read("accepted/list_kinds.md")

    assert format_deterministic(text) == text
    assert format_document(text) == text


def test_formatter_removes_only_blanks_inside_one_list() -> None:
    """
    The blank before a new list type stays; the two inside one list go.
    """

    lines = format_deterministic(read("rejected/list_kinds.md")).split("\n")

    assert [index for index, line in enumerate(lines) if not line] == [0, 3, 8]


def test_list_spacing_rejects_a_blank_inside_one_list() -> None:
    """
    A blank line before a nested list or between peers still fails.
    """

    assert spacing_lines("rejected/list_kinds.md") == [7, 10]


def quote_findings(relative: str) -> dict[int, str]:
    """
    Return each straight-quote finding's line and classification.
    """

    return {
        item.line: item.classification
        for item in check_text(read(relative))
        if item.rule_id == "MD.PROSE.QUOTES"
    }


def test_prose_quotes_accept_curly_prose_and_straight_syntax() -> None:
    """
    Curly prose passes, and straight quotes in syntax contexts are left alone.
    """

    assert quote_findings("accepted/quotes.md") == {}


def test_prose_quotes_reject_straight_quotes_in_prose() -> None:
    """
    A straight quote in a heading, item, cell, or blockquote is advisory.
    """

    assert quote_findings("rejected/quotes.md") == dict.fromkeys(
        [2, 3, 5, 9, 11],
        "advisory",
    )


def test_heading_stops_accept_other_endings() -> None:
    """
    A question, an ellipsis, a closing sequence, and a fenced heading pass.
    """

    findings = check_text(read("accepted/heading_stops.md"))

    assert [
        item for item in findings if item.rule_id == "MD.HEADING.CASE"
    ] == []


def test_heading_stops_report_formal_and_informal_headings() -> None:
    """
    A terminal full stop fails in formal and informal headings alike.
    """

    findings = [
        item
        for item in check_text(read("rejected/heading_stops.md"))
        if item.rule_id == "MD.HEADING.CASE"
    ]

    assert [item.line for item in findings] == [2, 7, 13]
    assert {item.classification for item in findings} == {"deterministic"}


def test_fence_style_accepts_labeled_backticks_and_inner_fences() -> None:
    """
    Labeled backtick fences pass, and inner fence lines are literal.
    """

    findings = check_text(read("accepted/fence_style.md"))

    assert [
        item for item in findings if item.rule_id == "MD.FENCE.STYLE"
    ] == []


def test_fence_style_reports_tilde_and_unlabeled_openers() -> None:
    """
    A tilde opener and an unlabeled opener are advisory candidates.
    """

    findings = [
        item
        for item in check_text(read("rejected/fence_style.md"))
        if item.rule_id == "MD.FENCE.STYLE"
    ]

    assert [item.line for item in findings] == [4, 9]
    assert {item.classification for item in findings} == {"advisory"}
