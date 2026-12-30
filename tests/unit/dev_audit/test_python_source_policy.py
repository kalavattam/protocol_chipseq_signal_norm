#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_python_source_policy.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


"""
Test deterministic portions of the bounded Python source-policy checker.
"""

from __future__ import annotations

import ast
import hashlib
import tomllib
from pathlib import Path

import pytest
from dev.audit import python_source_policy
from dev.audit.python_naming_vocabulary import (
    CONTEXTS,
    MATCH_KINDS,
    STATUSES,
    VocabularyEntry,
    evidence_candidate_segments,
    load_vocabulary,
    ordinary_short_words,
    prohibited_internal_segments,
)
from dev.audit.python_source_policy import (
    HELP_RENDER_INDENT,
    RULE_ANNOTATIONS,
    RULE_ATOMIC_OUTPUT,
    RULE_CLI_HELP_LAYOUT,
    RULE_COMMENTS,
    RULE_DOC_LAYOUT,
    RULE_DOC_NUMPY,
    RULE_ERROR_GUARD,
    RULE_HELP_SENTENCES,
    RULE_MULTILINE,
    RULE_NAMING,
    RULE_PROSE_WRAP,
    RULE_STRINGS,
    RULE_TOPOLOGY,
    analyze_text,
    load_script_mains,
    parse_args,
    report,
)
from dev.tools.markdown_format import _rebase_details
from dev.tools.python_help_format import format_source

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "python_source_policy"
EVIDENCE_STATUSES = frozenset(
    {
        "allowed_domain_term",
        "prohibited_internal_shorthand",
        "review_candidate",
    },
)
ENTRY_KEYS = frozenset(
    {"spelling", "status", "match_kind", "contexts", "evidence_candidate"},
)


def is_evidence_candidate(entry: VocabularyEntry) -> bool:
    """
    Return whether a vocabulary entry should be an evidence candidate.
    """

    return (
        entry.match_kind == "casefold_segment"
        and entry.status in EVIDENCE_STATUSES
    )


def expected_entry_keys(raw_entry: dict[str, object]) -> set[str]:
    """
    Return the keys one raw vocabulary entry must hold.
    """

    if raw_entry["status"] == "prohibited_internal_shorthand":
        return {*ENTRY_KEYS, "replacement"}

    return set(ENTRY_KEYS)


def test_governed_naming_vocabulary_preserves_policy_projections() -> None:
    """
    Preserve accepted, protected, prohibited, and review-only vocabulary.
    """

    vocabulary_path = ROOT / "dev" / "config" / "python_naming_vocabulary.toml"
    raw_vocabulary = tomllib.loads(
        vocabulary_path.read_text(encoding="utf-8"),
    )
    entries = load_vocabulary(vocabulary_path)
    prohibited = {
        entry.spelling: entry.replacement
        for entry in entries
        if entry.status == "prohibited_internal_shorthand"
    }
    protected = {
        entry.spelling
        for entry in entries
        if entry.status == "protected_external_or_interface_spelling"
    }

    def projection_hash(values: frozenset[str]) -> str:
        payload = "".join(f"{value}\n" for value in sorted(values))

        return hashlib.sha256(payload.encode("utf-8")).hexdigest()

    assert raw_vocabulary["schema_version"] == 2
    assert len(entries) == 123
    assert {entry.status for entry in entries} == set(STATUSES)
    assert {entry.match_kind for entry in entries} == set(MATCH_KINDS)
    assert {context for entry in entries for context in entry.contexts} == set(
        CONTEXTS,
    )
    assert all(entry.contexts for entry in entries)
    assert all(
        entry.evidence_candidate == is_evidence_candidate(entry)
        for entry in entries
    )
    assert all(
        set(raw_entry) == expected_entry_keys(raw_entry)
        for raw_entry in raw_vocabulary["entry"]
    )

    ordinary = ordinary_short_words()

    evidence = evidence_candidate_segments()
    prohibited_projection = prohibited_internal_segments()

    assert len(ordinary) == 25
    assert len(evidence) == 77
    assert prohibited_projection == frozenset(prohibited)
    assert projection_hash(ordinary) == (
        "5d3389826ca59f5e638b14ae80314de7263c20ea2581cebea26c66b8c41d9629"
    )
    assert projection_hash(evidence) == (
        "2b9aabb7c42cf07089cf5bafc47b6644d86815f4a449466cd61816e1fb42bd0b"
    )
    assert projection_hash(prohibited_projection) == (
        "21befe987728341e0f05e7ecba4c26e24f34d2fc75165374021cf697ce184fbc"
    )
    assert prohibited == {
        "fh": "handle",
        "py": "python",
        "sb": "start_bins",
        "str": "text",
        "xs": "values",
        "ys": "values",
    }
    assert protected == {
        "fil_in",
        "fil_out",
        "siz_bin",
        "skp_pfx",
        "scl_fct",
        "frg",
        "psc",
        "qntl",
    }


def test_comment_registry_preserves_shared_delegation() -> None:
    """
    Preserve the shared-to-Python comment checker delegation.
    """

    registry = tomllib.loads(
        (ROOT / "dev" / "config" / "rules.toml").read_text(
            encoding="utf-8",
        ),
    )
    entries = {entry["rule_id"]: entry for entry in registry["rule"]}

    assert "SOURCE.COMMENT.ATTACHMENT" not in entries

    python_entry = entries["PY.COMMENT.FORM"]

    assert python_entry["command"] == [
        "conda",
        "run",
        "-n",
        "env_protocol",
        "python",
        "-m",
        "dev.audit.python_source_policy",
        "--root",
        ".",
        "--all-maintained",
        "--rule",
        "PY.COMMENT.FORM",
    ]
    assert set(python_entry["applicable_paths"]) == {
        "docs/standards/source_layout.md",
        "docs/standards/python.md",
        "dev/audit/python_source_policy.py",
        "tests/fixtures/python_source_policy/**",
        "tests/unit/dev_audit/test_python_source_policy.py",
        "src/**/*.py",
        "tests/**/*.py",
        "dev/**/*.py",
    }
    assert "SOURCE.COMMENT.ATTACHMENT" in python_entry["covered_scope"]
    assert "SOURCE.COMMENT.ATTACHMENT" in python_entry["remaining_scope"]

    shared_owner = (
        ROOT / "docs" / "standards" / "source_layout.md"
    ).read_text(encoding="utf-8")
    router = (ROOT / "docs" / "standards" / "README.md").read_text(
        encoding="utf-8",
    )

    assert "No dedicated registry entry exists for this shared owner." in (
        shared_owner
    )
    assert "registered `PY.COMMENT.FORM` execution delegates" in shared_owner
    assert "source_layout.md#comment-attachment" in router
    assert "--rule PY.COMMENT.FORM <paths>" in router


def rule_messages(text: str, rule_id: str) -> list[str]:
    """
    Return messages for one rule and source string.
    """

    return [
        finding.message
        for finding in analyze_text(text, "<fixture>").findings
        if finding.rule_id == rule_id
    ]


def help_source(*parts: str) -> str:
    """
    Build one canonical parse_args source around literal parts.
    """

    literals = "\n".join(f'            "{part}"' for part in parts)
    return f'''
"""
Provide one help-layout fixture.
"""

import argparse


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """
    Parse fixture arguments.
    """

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--value",
        help=(
{literals}
        ),
    )
    return parser.parse_args(argv)
'''


def help_value(text: str) -> str:
    """
    Return the constant value of one fixture help keyword.
    """

    tree = ast.parse(text)
    return next(
        node.value.value
        for node in ast.walk(tree)
        if isinstance(node, ast.keyword)
        and node.arg == "help"
        and isinstance(node.value, ast.Constant)
    )


def test_fixture_cohorts_cover_positive_negative_and_exceptions() -> None:
    """
    Keep canonical and literal-exception fixtures clean and negatives broad.
    """

    for name in (
        "accepted/canonical.py",
        "accepted/exceptions.py",
        "accepted/guarded.py",
        "boundary/source_form.py",
    ):
        text = (FIXTURES / name).read_text(encoding="utf-8")

        assert analyze_text(text, name).findings == ()

    negative = "rejected/deterministic_owners.py"
    text = (FIXTURES / negative).read_text(encoding="utf-8")
    rule_ids = {
        finding.rule_id for finding in analyze_text(text, negative).findings
    }

    # RULE_NAMING and RULE_TOPOLOGY are asserted here rather than in the
    # fixture recipe. The recipe used to run the checker over its own output
    # and require eleven owners, nine of which this set already covered;
    # 'make.sh' generates, and deciding which owners a fixture must provoke is
    # a unit-level property of the checker.
    assert {
        RULE_HELP_SENTENCES,
        RULE_ANNOTATIONS,
        RULE_CLI_HELP_LAYOUT,
        RULE_COMMENTS,
        RULE_DOC_LAYOUT,
        RULE_DOC_NUMPY,
        RULE_MULTILINE,
        RULE_NAMING,
        RULE_PROSE_WRAP,
        RULE_STRINGS,
        RULE_TOPOLOGY,
    } <= rule_ids


def test_details_rebasing_preserves_relative_heading_levels() -> None:
    """
    Keep heading rebasing identical while retaining successful matches.
    """

    source = [
        "## Parent",
        "<details>",
        "<summary>More</summary>",
        "## Child",
        "### Grandchild",
        "</details>",
    ]
    expected = [
        "## Parent",
        "<details>",
        "<summary>More</summary>",
        "### Child",
        "#### Grandchild",
        "</details>",
    ]

    assert _rebase_details(source) == expected


def test_docstring_layout_prefix_summary_and_spacing_boundaries() -> None:
    """
    Reject bad summaries and unnecessary raw prefixes.
    """

    no_full_stop = '''
"""
Describe this module
"""
'''
    unnecessary_raw = r'''
r"""
Describe this module.
"""
'''

    summary_messages = rule_messages(
        no_full_stop,
        RULE_DOC_LAYOUT,
    )
    raw_messages = rule_messages(unnecessary_raw, RULE_DOC_LAYOUT)

    assert "docstring summary must end with a full stop" in summary_messages
    assert "raw docstring prefix requires literal backslash content" in (
        raw_messages
    )


def test_numpy_docstring_sections_accept_canonical_rendering() -> None:
    """
    Accept exact headings, order, underlines, and body indentation.
    """

    source = '''
"""
Provide one module.
"""


def render(value: str) -> str:
    """
    Render one value.

    Parameters
    ----------
    value : str
        Value to render.

    Returns
    -------
    rendered : str
        Rendered value.

    Notes
    -----
    The fixture keeps each section at canonical indentation.
    """

    return value
'''

    assert rule_messages(source, RULE_DOC_NUMPY) == []


def test_numpy_multiline_type_closer_has_one_diagnostic_owner() -> None:
    """
    Align textual type closers and report only through the NumPy adapter.
    """

    accepted = '''
"""
Provide one module.
"""


def render() -> tuple[int, str]:
    """
    Render two values.

    Returns
    -------
    result : tuple[
        int, str
    ]
        Rendered values.
    """

    return 1, "value"
'''
    rejected = accepted.replace("\n    ]\n", "\n        ]\n")
    expected = (
        "multiline NumPy type closing delimiter must align with the entry line"
    )

    assert rule_messages(accepted, RULE_DOC_NUMPY) == []
    assert rule_messages(rejected, RULE_DOC_NUMPY) == [expected]
    assert expected not in rule_messages(rejected, RULE_MULTILINE)


def test_numpy_docstring_sections_require_typed_named_entries() -> None:
    """
    Reject untyped parameters and unnamed return or yield values.
    """

    source = '''
"""
Provide one module.
"""


def render(value: str):
    """
    Render one value.

    Parameters
    ----------
    value
        Value to render.

    Returns
    -------
    str
        Rendered value.

    Yields
    ------
    bytes
        Encoded values.
    """

    yield value.encode()
'''

    messages = rule_messages(source, RULE_DOC_NUMPY)

    assert "NumPy section 'Parameters' entry requires 'name : type'" in (
        messages
    )
    assert "NumPy section 'Returns' entry requires 'name : type'" in messages
    assert "NumPy section 'Yields' entry requires 'name : type'" in messages


def test_numpy_docstring_types_match_callable_annotations() -> None:
    """
    Reject documented types that disagree with callable annotations.
    """

    source = '''
"""
Provide one module.
"""


def render(value: str) -> int:
    """
    Render one value.

    Parameters
    ----------
    value : bytes
        Value to render.

    Returns
    -------
    rendered : str
        Rendered value.
    """

    return len(value)
'''

    messages = rule_messages(source, RULE_DOC_NUMPY)

    mismatch = "does not match annotation"
    parameter_message = (
        f"NumPy section 'Parameters' type 'bytes' {mismatch} 'str'"
    )
    return_message = f"NumPy section 'Returns' type 'str' {mismatch} 'int'"

    assert parameter_message in messages
    assert return_message in messages


def test_numpy_docstring_names_match_stable_direct_returns() -> None:
    """
    Require stable direct result names without guessing computed identities.
    """

    source = '''
"""
Provide one module.
"""


def prepare(header: list[str]) -> tuple[list[str], list[dict[str, str]]]:
    """
    Prepare one header and its rows.

    Parameters
    ----------
    header : list[str]
        Input header.

    Returns
    -------
    result : tuple[list[str], list[dict[str, str]]]
        Prepared header and rows.
    """

    rows: list[dict[str, str]] = []

    return header, rows
'''

    messages = rule_messages(source, RULE_DOC_NUMPY)

    assert (
        "NumPy section 'Returns' names 'result' do not match stable returned "
        "names 'header, rows'"
    ) in messages


def test_numpy_docstring_names_do_not_guess_branch_dependent_results() -> None:
    """
    Leave branch-dependent result identities to semantic review.
    """

    source = '''
"""
Provide one module.
"""


def choose(use_first: bool, first: str, second: str) -> str:
    """
    Choose one value.

    Parameters
    ----------
    use_first : bool
        Whether to select the first value.
    first : str
        First candidate.
    second : str
        Second candidate.

    Returns
    -------
    selected : str
        Selected candidate.
    """

    if use_first:
        return first

    return second
'''

    assert rule_messages(source, RULE_DOC_NUMPY) == []


def test_numpy_parameters_match_annotated_signature_membership() -> None:
    """
    Reject unknown entries and omitted annotated parameters.
    """

    source = '''
"""
Provide one module.
"""


def render(value: str, mode: str) -> str:
    """
    Render one value.

    Parameters
    ----------
    item : str
        Value to render.

    Returns
    -------
    rendered : str
        Rendered value.
    """

    return value if mode else ""
'''

    messages = rule_messages(source, RULE_DOC_NUMPY)

    assert (
        "NumPy section 'Parameters' documents unknown parameter(s): item"
    ) in messages
    assert (
        "NumPy section 'Parameters' omits annotated parameter(s): mode, value"
    ) in messages


def test_numpy_docstring_sections_reject_malformed_boundaries() -> None:
    """
    Reject pseudo-headings, bad underlines, order, and indentation.
    """

    source = '''
"""
Provide one module.
"""


def render(value: str) -> str:
    """
    Render one value.

    Returns
    ----
        str
            Rendered value.

    Parameters
    ----------
    value : str
        Value to render.

    Exits:
        Never.
    """

    return value
'''

    messages = rule_messages(source, RULE_DOC_NUMPY)

    assert "NumPy section 'Returns' requires an exact underline" in messages
    assert "NumPy section 'Returns' body is overindented" in messages
    assert "NumPy section 'Parameters' is out of canonical order" in messages
    assert "noncanonical NumPy pseudo-section 'Exits:'" in messages


def test_numpy_docstring_sections_require_blank_boundaries() -> None:
    """
    Reject a section heading attached directly to prior section prose.
    """

    source = '''
"""
Provide one module.
"""


def render(value: str) -> str:
    """
    Render one value.

    Parameters
    ----------
    value : str
        Value to render.
    Returns
    -------
    rendered : str
        Rendered value.
    """

    return value
'''

    messages = rule_messages(source, RULE_DOC_NUMPY)

    expected_message = (
        "NumPy section 'Returns' requires a blank line before its heading"
    )

    assert expected_message in messages


def test_numpy_docstring_sections_reject_empty_and_overlong_summary() -> None:
    """
    Reject an empty section and expose summary-line width candidates.
    """

    source = (
        '"""\nProvide one module.\n"""\n\n\n'
        "def render() -> None:\n"
        '    """\n'
        f"    {'Describe one deliberately overlong summary ' * 2}.\n"
        "\n"
        "    Notes\n"
        "    -----\n"
        '    """\n'
        "\n"
        "    return None\n"
    )

    messages = rule_messages(source, RULE_DOC_NUMPY)

    assert "docstring summary exceeds 79 columns" in messages
    assert "NumPy section 'Notes' requires substantive content" in messages


def test_adjacent_prose_literals_avoid_orphaned_words() -> None:
    """
    Reject a safely movable final prose word while preserving its value.
    """

    fragmented = """
def render(fact_count: int) -> str:
    return (
        f"No deterministic finding; {fact_count} normalized "
        f"evidence record(s) support that "
        f"result."
    )
"""
    canonical = """
def render(fact_count: int) -> str:
    return (
        f"No deterministic finding; {fact_count} normalized "
        f"evidence record(s) support that result."
    )
"""

    expected = (
        "adjacent prose literal breaks before a word or punctuation fragment "
        "that would still fit within 79 columns"
    )

    assert expected in rule_messages(fragmented, RULE_MULTILINE)
    assert rule_messages(canonical, RULE_MULTILINE) == []

    fragmented_namespace: dict[str, object] = {}
    canonical_namespace: dict[str, object] = {}
    exec(fragmented, fragmented_namespace)
    exec(canonical, canonical_namespace)
    fragmented_render = fragmented_namespace["render"]
    canonical_render = canonical_namespace["render"]

    assert callable(fragmented_render)
    assert callable(canonical_render)
    assert fragmented_render(3) == canonical_render(3)

    structured = """
def render() -> str:
    return (
        "Notes\\n"
        "-----\\n"
    )
"""

    assert rule_messages(structured, RULE_MULTILINE) == []

    orphaned_punctuation = """
def render() -> str:
    return (
        "Done"
        "."
    )
"""

    expected = (
        "adjacent prose literal breaks before a word or punctuation fragment "
        "that would still fit within 79 columns"
    )

    assert expected in rule_messages(orphaned_punctuation, RULE_MULTILINE)


def test_docstring_indentation_and_single_token_are_exact() -> None:
    """
    Reject overindented content and implicitly concatenated docstrings.
    """

    overindented = '''
"""
Provide one module.
"""


def run() -> None:
    """
        Run one value.
        """

    return None
'''

    messages = rule_messages(overindented, RULE_DOC_LAYOUT)

    assert "docstring summary must align with the opener" in messages
    assert "closing docstring delimiter must align with the opener" in messages

    concatenated = '''
(
"""
Provide one module.
"""
"""
Add implicit content.
"""
)
'''

    assert "docstring must be one triple-double-quoted token" in rule_messages(
        concatenated,
        RULE_DOC_LAYOUT,
    )


def test_annotations_exclude_only_actual_method_receivers() -> None:
    """
    Keep a real receiver exempt without exempting a free self parameter.
    """

    method = '''
"""
Provide one receiver fixture.
"""


class Value:
    """
    Hold one value.
    """

    def get(self) -> int:
        """
        Return one value.
        """

        return 1
'''
    free = '''
"""
Provide one free-function fixture.
"""


def get(self) -> int:
    """
    Return one value.
    """

    return 1
'''

    method_messages = rule_messages(method, RULE_ANNOTATIONS)
    annotation_messages = rule_messages(
        free,
        RULE_ANNOTATIONS,
    )

    assert method_messages == []
    assert "parameter 'self' requires an annotation" in annotation_messages[0]


def test_annotations_distinguish_class_static_and_free_parameters() -> None:
    """
    Exclude only the receiver implied by the callable's actual role.
    """

    source = '''
"""
Provide receiver-role fixtures.
"""


class Value:
    """
    Hold one value.
    """

    @classmethod
    def from_value(cls) -> "Value":
        """
        Return one value.
        """

        return cls()

    @staticmethod
    def static(self) -> int:
        """
        Return one value.
        """

        return 1
'''

    messages = rule_messages(source, RULE_ANNOTATIONS)

    assert messages == [
        "<module>.Value.static parameter 'self' requires an annotation",
    ]


def test_string_quote_and_literal_content_boundaries() -> None:
    """
    Distinguish canonical quotes from bounded literal-content exceptions.
    """

    good = (
        '"""\n'
        "Provide one string fixture.\n"
        '"""\n\n'
        "value = 'Contains \"double quotes\".'\n"
        "block = '''\n"
        'Contains a """ delimiter.\n'
        "'''\n"
    )
    bad = (
        '"""\n'
        "Provide one string fixture.\n"
        '"""\n\n'
        "value = 'plain'\n"
        "block = '''one line with "
        '""" inside'
        "'''\n"
    )

    assert rule_messages(good, RULE_STRINGS) == []
    assert len(rule_messages(bad, RULE_STRINGS)) == 2


def test_comment_prose_rejects_a_double_hyphen_used_as_a_dash() -> None:
    """
    A double hyphen is a prose dash; a quoted one is delimiter syntax.

    The exemption carries the rule: over a hundred maintained lines pass an
    end-of-options delimiter, and flagging those would make it unusable.
    """

    header = '''
"""
Provide one comment fixture.
"""


def run() -> None:
    """
    Run one fixture.
    """
'''
    bad = f"{header}\n    # The prior stays nominal -- edgeR behaves so too.\n    value = 1\n    _ = value\n"
    good = f"{header}\n    # Remove the scratch tree with 'rm -r -- \"${{tmp}}\"'.\n    value = 1\n    _ = value\n"
    expected = (
        "ordinary comment prose must use a comma, colon, semicolon, or "
        "parentheses instead of a double hyphen as a prose dash"
    )

    assert expected in rule_messages(bad, RULE_COMMENTS)
    assert expected not in rule_messages(good, RULE_COMMENTS)


def test_comments_cover_markers_separators_inline_spacing_and_width() -> None:
    """
    Exercise exact comment forms and 79/80-column boundaries.
    """

    accepted = "    # " + ("x" * 73)
    rejected = "    # " + ("x" * 74)

    assert len(accepted) == 79
    assert len(rejected) == 80

    good = f'''
"""
Provide one comment fixture.
"""


def run() -> None:
    """
    Run one fixture.
    """

{accepted}
    #
    # First paragraph.
    #
    # Second paragraph.
    # This wrapped sentence ends on its short
    # continuation.
    #
    # value = computed + 1
    value = 1  # Inline sentence.
    _ = value
'''
    bad = f'''
"""
Provide one comment fixture.
"""


def run() -> None:
    """
    Run one fixture.
    """

{rejected}
    #
    # lowercase prose has no full stop
    value = 1 # Bad inline spacing.
    #
    _ = value  # Inline prose has no full stop
'''

    good_messages = rule_messages(good, RULE_COMMENTS)
    messages = rule_messages(bad, RULE_COMMENTS)
    expected = "bare '#' is allowed only between full-line comment paragraphs"
    punctuation_count = messages.count(
        "ordinary comment prose must end with terminal punctuation",
    )

    assert good_messages == []
    assert "ordinary comment source line exceeds 79 columns" in messages
    assert expected in messages
    assert "inline comment requires exactly two preceding spaces" in messages
    assert (
        "ordinary comment prose must begin with a capital letter" in messages
    )
    assert punctuation_count == 2


def test_comment_prose_uses_one_space_between_sentences() -> None:
    """
    Reject repeated sentence spacing without duplicating marker findings.
    """

    accepted = '''
"""
Provide one comment fixture.
"""

# First sentence. Second sentence.
VALUE = 1
'''
    rejected = accepted.replace(
        "First sentence. Second",
        "First sentence.  Second",
    )

    assert rule_messages(accepted, RULE_COMMENTS) == []
    assert rule_messages(rejected, RULE_COMMENTS) == [
        "ordinary comment prose must use one space between sentences",
    ]


def docstring_source(*body: str) -> str:
    """
    Return one module whose callable docstring holds the supplied body.
    """

    rows = "\n".join(f"    {line}" if line else "" for line in body)
    return f'def subject() -> None:\n    """\n{rows}\n    """\n\n    return None\n'


def test_docstring_prose_wraps_greedily_through_column_79() -> None:
    """
    Require the next whole word to move whenever it still fits.
    """

    filler = "w" * 60
    accepted = docstring_source(
        "Summary.",
        "",
        f"{filler} abcdefghijklmn",
        "x.",
    )
    premature = docstring_source("Summary.", "", f"{filler} abcdefghijk", "x.")
    accepted_line = next(
        line for line in accepted.splitlines() if filler in line
    )
    premature_line = next(
        line for line in premature.splitlines() if filler in line
    )

    assert len(accepted_line) == 79
    assert len(premature_line) == 76
    assert rule_messages(accepted, RULE_PROSE_WRAP) == []
    assert rule_messages(premature, RULE_PROSE_WRAP) == [
        "docstring prose breaks before a word that would still fit within 79 "
        "columns",
    ]


def test_colon_ends_a_sentence_unless_a_structure_follows() -> None:
    """
    Fit-test a colon line before prose, but not before a fence or display.

    A colon introduces a structure only when a fence or a deeper display
    follows it. Before prose at the same indentation, it is ordinary
    punctuation, and the next word moves up when it fits.
    """

    filler = "w" * 60
    prose = docstring_source("Summary.", "", f"{filler} colon:", "it fits.")
    fence = docstring_source(
        "Summary.",
        "",
        f"{filler} colon:",
        "'''",
        "literal",
        "'''",
    )
    display = docstring_source(
        "Summary.",
        "",
        f"- {filler} item:",
        "      [start, end) = [0, 1)",
    )

    assert rule_messages(prose, RULE_PROSE_WRAP) == [
        "docstring prose breaks before a word that would still fit within 79 "
        "columns",
    ]
    assert rule_messages(fence, RULE_PROSE_WRAP) == []
    assert rule_messages(display, RULE_PROSE_WRAP) == []


def test_docstring_structural_boundaries_are_not_prose_breaks() -> None:
    """
    Exclude entry headers, dedents, textual types, and doctest rows.
    """

    structural = docstring_source(
        "Summary.",
        "",
        "Parameters",
        "----------",
        "first : int",
        "    A short description.",
        "second : int",
        "    A short description.",
        "",
        "Returns",
        "-------",
        "result : tuple[",
        "    int,",
        "]",
        "    A short description.",
        "",
        "Examples",
        "--------",
        ">>> subject()",
        "None",
    )

    assert rule_messages(structural, RULE_PROSE_WRAP) == []


def test_aligned_list_continuations_keep_the_fit_test() -> None:
    """
    Judge an aligned list item by its wrap point, not its indentation.

    A list item whose continuation is aligned under the item text rather than
    under the marker's own continuation column is still wrapped prose. The
    alignment is an indentation choice; only the break itself is checked.
    """

    premature = docstring_source(
        "Summary.",
        "",
        "- alpha: " + ("w" * 57),
        "               tail.",
    )
    accepted = docstring_source(
        "Summary.",
        "",
        "- beta: " + ("w" * 63),
        "              tail.",
    )
    premature_line = next(
        line for line in premature.splitlines() if "alpha" in line
    )
    accepted_line = next(
        line for line in accepted.splitlines() if "beta" in line
    )

    assert len(premature_line) == 70
    assert len(accepted_line) == 75
    assert rule_messages(accepted, RULE_PROSE_WRAP) == []
    assert rule_messages(premature, RULE_PROSE_WRAP) == [
        "docstring prose breaks before a word that would still fit within 79 "
        "columns",
    ]


def test_quoted_units_spanning_words_are_indivisible() -> None:
    """
    Keep a break that would split one quoted multi-word unit unreported.

    A following word that opens a quote without closing it begins a quoted
    formula or condition. Filling it forward would move only its first word and
    split the unit, so the break is not reported even though the word fits. A
    complete quoted token is a different case: moving it splits nothing, so it
    is reported like any other word.
    """

    spanning = docstring_source(
        "Summary.",
        "",
        "A paragraph line that ends before a quoted " + ("w" * 20),
        "'a / b' is the unit.",
    )
    complete = docstring_source(
        "Summary.",
        "",
        "A paragraph line that ends before a quoted " + ("w" * 20),
        "'ab' is the unit.",
    )

    assert rule_messages(spanning, RULE_PROSE_WRAP) == []
    assert rule_messages(complete, RULE_PROSE_WRAP) == [
        "docstring prose breaks before a word that would still fit within 79 "
        "columns",
    ]


def test_hyphen_broken_words_rejoin_without_a_separator() -> None:
    """
    Measure a mid-word hyphen break without charging for a space.

    A trailing hyphen touching the preceding character splits one word, so
    rejoining inserts no space and the width test must not reserve one. A
    hyphen preceded by a space is a minus sign or dash and keeps its separator.
    """

    # Rejoining the broken word gives exactly 79 columns without a separator
    # and 80 with one, so the two readings disagree on this line.
    mid_word = docstring_source(
        "Summary.",
        "",
        ("w" * 54) + " whitespace-",
        "separated columns.",
    )
    operator = docstring_source(
        "Summary.",
        "",
        ("w" * 64) + " -",
        "separated columns.",
    )
    mid_word_line = next(
        line for line in mid_word.splitlines() if "whitespace-" in line
    )
    operator_line = next(
        line for line in operator.splitlines() if line.rstrip().endswith(" -")
    )

    # A suspended hyphen joins two words sharing one hyphen. Rejoining it would
    # produce 'zero-or', so width cannot decide it.
    suspended = docstring_source(
        "Summary.",
        "",
        ("w" * 54) + " whitespace-",
        "or negative columns.",
    )

    assert len(mid_word_line) == len(operator_line) == 70
    assert len(mid_word_line) + len("separated") == 79
    assert len(operator_line) + 1 + len("separated") == 80
    assert rule_messages(suspended, RULE_PROSE_WRAP) == []
    assert rule_messages(mid_word, RULE_PROSE_WRAP) == [
        "docstring prose breaks before a word that would still fit within 79 "
        "columns",
    ]
    assert rule_messages(operator, RULE_PROSE_WRAP) == []


def test_fenced_blocks_are_verbatim_content() -> None:
    """
    Leave a fenced pseudocode block entirely outside the fit test.

    A line holding only ''', ```, or ~~~ opens and closes verbatim content
    whose line breaks carry meaning. Joining them would rewrite the pseudocode
    rather than restore greedy wrapping.
    """

    fenced = docstring_source(
        "Summary.",
        "",
        "All of the following are true:",
        "'''",
        "    read.is_paired",
        "and read.is_proper_pair",
        "and read.reference_id == read.next_reference_id",
        "'''",
        "A trailing paragraph.",
    )

    assert rule_messages(fenced, RULE_PROSE_WRAP) == []


def test_colon_introduced_display_blocks_are_verbatim_content() -> None:
    """
    Leave an unfenced display block outside the fit test.

    A colon, a blank line, and a deeper indent introduce the same verbatim
    content a fence would, and 'utils_stabilizer.py' writes its two equations
    that way. Joining them would state one thing neither row says.

    The listed block proves the exclusion stays narrow: a display holding a
    list marker is indented prose and keeps the ordinary fit test.
    """

    display = docstring_source(
        "Summary.",
        "",
        "It splits into a slope and an intercept:",
        "",
        "    s_i = 1e6 / (L_i + 2 * y0_i)",
        "    p_i = s_i * y0_i = 1e6 * prior.count / (mean(L) + 2 * prior)",
        "",
        "A trailing paragraph.",
    )
    listed = docstring_source(
        "Summary.",
        "",
        "The recognized boundaries are:",
        "",
        "    - a section header, which ends a paragraph for a reason the",
        "      width does not govern",
    )

    assert rule_messages(display, RULE_PROSE_WRAP) == []
    assert rule_messages(listed, RULE_PROSE_WRAP) == [
        "docstring prose breaks before a word that would still fit within 79 "
        "columns",
    ]


def test_deeper_indentation_alone_is_not_wrapped_prose() -> None:
    """
    Keep a non-list line followed by a deeper line outside the fit test.

    Only a list marker licenses the wider continuation column. Without this
    boundary, every entry header followed by its indented description would be
    read as one wrapped paragraph.
    """

    nested = docstring_source(
        "Summary.",
        "",
        "A short paragraph line",
        "        a deeper continuation line.",
    )

    assert rule_messages(nested, RULE_PROSE_WRAP) == []


def test_quoted_span_moves_whole_or_not_at_all() -> None:
    """
    A quoted span is one movable unit, punctuation included.

    Each case is sized so the verdict flips on the unit definition alone. A
    leading quote fragment fits where the whole span '|x| >= eps' does not, so
    whitespace splitting would call the break premature and demand that the
    expression be split. A span carrying a trailing comma is wider than the
    bare span, so a span-only unit would invent a premature break where plain
    splitting never saw one.
    """

    expression = help_source(("x" * 57) + " ", "'|x| >= eps' trailing.")
    punctuated = help_source(("y" * 57), "'--opt', trailing.")

    assert rule_messages(expression, RULE_CLI_HELP_LAYOUT) == []
    assert rule_messages(punctuated, RULE_CLI_HELP_LAYOUT) == []


def test_colon_lead_in_is_terminal_only_before_a_structure() -> None:
    """
    A colon introducing the structure that follows completes the lead-in.

    Separating a lead-in from its list or table with a blank line makes it a
    paragraph of its own, where a colon is the correct terminal mark rather
    than a missing full stop. The allowance is bounded by what follows, so a
    colon before ordinary prose, or one ending the last paragraph, still fails.
    """

    before_table = help_source(
        "Lead in:\\n",
        "\\n",
        "| name | value |\\n",
        "| :--- | :---  |\\n",
    )
    before_prose = help_source(
        "Lead in:\\n",
        "\\n",
        "An ordinary following sentence.\\n",
    )
    trailing = help_source("Lead in:\\n")

    assert rule_messages(before_table, RULE_HELP_SENTENCES) == []
    assert rule_messages(before_prose, RULE_HELP_SENTENCES) == [
        "help prose must end with terminal punctuation",
    ]
    assert rule_messages(trailing, RULE_HELP_SENTENCES) == [
        "help prose must end with terminal punctuation",
    ]


def test_help_table_block_is_exempt_from_prose_and_source_width() -> None:
    """
    Pin the table exemption itself, not only its boundaries.

    A row is structure: it carries no sentence and cannot be refilled without
    destroying the table. The exemption is what lets a row exceed the source
    budget, since the indent, both quotes, and the newline escape cost fifteen
    columns the reader never sees. This pins the admitted case so a later
    tightening of either rule cannot silently withdraw it.
    """

    header = "| name" + (" " * 55) + "| value |"
    delimiter = "| :---" + (" " * 55) + "| :---  |"
    table = help_source(header + "\\n", delimiter + "\\n")
    source_line = next(line for line in table.splitlines() if "| name" in line)

    assert len(header) == 70
    assert len(source_line) > 79
    assert HELP_RENDER_INDENT + len(header) <= 79
    assert rule_messages(table, RULE_CLI_HELP_LAYOUT) == []
    assert rule_messages(table, RULE_HELP_SENTENCES) == []


def test_help_table_row_beyond_the_rendered_budget_is_reported() -> None:
    """
    The exemption admits tables, not long lines.

    A row wide enough to wrap in an eighty-column terminal defeats the reason
    tables are legible, so the budget moves to the rendered row rather than
    disappearing.
    """

    header = "| name" + (" " * 65) + "| value |"
    delimiter = "| :---" + (" " * 65) + "| :---  |"
    wide = help_source(header + "\\n", delimiter + "\\n")

    assert HELP_RENDER_INDENT + len(header) > 79
    assert rule_messages(wide, RULE_CLI_HELP_LAYOUT) == [
        "parse_args help table row renders beyond 79 columns",
        "parse_args help table row renders beyond 79 columns",
    ]


def test_malformed_table_does_not_earn_the_exemption() -> None:
    """
    A lone pipe-delimited line is not a table and keeps the ordinary rules.

    A table needs a header and its delimiter, so one row is either prose that
    happens to contain pipes or an unfinished table. Either way it stays under
    the source-width and sentence rules, which is what keeps this a door for
    tables rather than a hole for long lines.
    """

    lone = "| name" + (" " * 55) + "| value |"
    single = help_source(lone + "\\n")

    assert len(lone) == 70
    assert rule_messages(single, RULE_CLI_HELP_LAYOUT) == [
        "splittable static parse_args help source line exceeds 79 columns",
    ]
    assert rule_messages(single, RULE_HELP_SENTENCES) == [
        "help prose must begin with sentence capitalization",
        "help prose must end with terminal punctuation",
    ]

    # One row among prose literals is the case the run requirement exists for:
    # the single-literal path above never consults it.
    stranded = help_source(
        "Prose line.\\n",
        lone + "\\n",
        "More prose.\\n",
    )

    assert rule_messages(stranded, RULE_CLI_HELP_LAYOUT) == [
        "parse_args help source line exceeds 79 columns",
    ]


def test_help_literals_use_greedy_wrapping_and_preserve_value() -> None:
    """
    Require the next whole word to move whenever it still fits.
    """

    accepted = help_source(("x" * 64) + " ", "a continuation.")
    premature = help_source(("x" * 62) + " ", "a continuation.")
    accepted_line = next(
        line for line in accepted.splitlines() if ("x" * 20) in line
    )

    assert len(accepted_line) == 79
    assert rule_messages(accepted, RULE_CLI_HELP_LAYOUT) == []
    assert rule_messages(premature, RULE_CLI_HELP_LAYOUT) == [
        "parse_args help line breaks before a prose word that would still fit "
        "within 79 columns",
    ]

    before = help_source(
        "Output file path. Path to the output bedGraph file. ",
        "When a real path is provided.",
    )
    after = help_source(
        "Output file path. Path to the output bedGraph file. When a ",
        "real path is provided.",
    )

    assert help_value(before) == help_value(after)


def test_help_literal_width_counts_escapes_as_written() -> None:
    """
    Charge a newline escape the two columns it occupies in source.

    The budget is the serialized literal rather than the rendered value. On the
    62-column break below, the rendered measurement reads 62 plus a 17-character
    word and calls the break premature at exactly 79; the literal that would
    carry the word is 81, because its trailing newline costs two columns and its
    own closing quote costs one more. Reporting it made the formatter and this
    checker reject each other's output.

    The 60-column case proves the check still fires, so the repair narrows the
    arithmetic rather than the rule.
    """

    escaped = help_source(("x" * 47) + " ", ("y" * 17) + "\\n")
    fitting = help_source(("x" * 45) + " ", ("y" * 17) + "\\n")
    escaped_line = next(
        line for line in escaped.splitlines() if ("x" * 20) in line
    )

    assert len(escaped_line) == 62
    assert rule_messages(escaped, RULE_CLI_HELP_LAYOUT) == []
    assert rule_messages(fitting, RULE_CLI_HELP_LAYOUT) == [
        "parse_args help line breaks before a prose word that would still fit "
        "within 79 columns",
    ]


def test_help_paragraph_escapes_occupy_their_own_literal() -> None:
    """
    Separate the line a newline terminates from the blank line after it.

    A newline escape ends its own rendered line, so the blank line dividing two
    paragraphs is a line of its own and takes its own literal. One literal
    carrying both conflates a terminator with a separator, and it is the form
    'python_help_format' never emits.
    """

    joined = help_source("Short paragraph.\\n\\n", "Next paragraph.")
    separated = help_source(
        "Short paragraph.\\n",
        "\\n",
        "Next paragraph.",
    )

    assert rule_messages(separated, RULE_CLI_HELP_LAYOUT) == []
    assert rule_messages(joined, RULE_CLI_HELP_LAYOUT) == [
        "parse_args help literal must end at one newline escape; a paragraph "
        "separator is a literal of its own",
    ]


def test_unicode_help_formatter_matches_cli_width_policy() -> None:
    """
    Require Unicode-preserving formatter widths to match emitted literals.
    """

    source = (FIXTURES / "format/help_unicode_input.py").read_text(
        encoding="utf-8",
    )
    expected = (
        FIXTURES / "format/help_unicode_expected.py"
    ).read_text(encoding="utf-8")
    joined = expected.replace('"\n            "available', "available")

    assert format_source(source) == expected
    assert rule_messages(source, RULE_CLI_HELP_LAYOUT) == [
        "parse_args help line breaks before a prose word that would still fit "
        "within 79 columns",
    ]
    assert rule_messages(expected, RULE_CLI_HELP_LAYOUT) == []
    assert rule_messages(joined, RULE_CLI_HELP_LAYOUT) == [
        "splittable static parse_args help source line exceeds 79 columns",
    ]
    assert help_value(source) == help_value(expected)
    assert format_source(expected) == expected


def test_single_static_help_boundaries_and_dynamic_exclusion() -> None:
    """
    Accept fitting static prose, reject overflow, and exclude dynamic help.
    """

    fitting = "x" * 65
    overlong = fitting + "x"
    accepted = help_source(fitting)
    rejected = help_source(overlong)
    accepted_line = next(
        line for line in accepted.splitlines() if fitting in line
    )
    rejected_line = next(
        line for line in rejected.splitlines() if overlong in line
    )

    assert len(accepted_line) < 80
    assert len(rejected_line) == len(accepted_line) + 1
    assert rule_messages(accepted, RULE_CLI_HELP_LAYOUT) == []
    assert rule_messages(rejected, RULE_CLI_HELP_LAYOUT) == [
        "splittable static parse_args help source line exceeds 79 columns",
    ]

    dynamic = help_source("value")
    dynamic = dynamic.replace(
        'help=(\n            "value"\n        )',
        'help=build_help("value", "other")',
    )

    assert rule_messages(dynamic, RULE_CLI_HELP_LAYOUT) == []


def test_static_help_prose_uses_complete_sentences() -> None:
    """
    Require sentence capitalization and terminal punctuation in static help.
    """

    accepted = help_source("Write one output file.")
    case_sensitive = help_source("siQ-ChIP metadata table.")
    rejected = help_source("write one output file")

    assert rule_messages(accepted, RULE_HELP_SENTENCES) == []
    assert rule_messages(case_sensitive, RULE_HELP_SENTENCES) == []
    assert rule_messages(rejected, RULE_HELP_SENTENCES) == [
        "help prose must begin with sentence capitalization",
        "help prose must end with terminal punctuation",
    ]


def test_static_help_sentences_exclude_structured_displays() -> None:
    """
    Exclude literal lists and formulas from prose-sentence enforcement.
    """

    choices = help_source("Choices:\\n  - first\\n  - second")
    formula = help_source("dep_min := max(dep_min, floor)")

    assert rule_messages(choices, RULE_HELP_SENTENCES) == []
    assert rule_messages(formula, RULE_HELP_SENTENCES) == []


def test_docstring_detection_excludes_strings_in_first_calls() -> None:
    """
    Do not mistake a string argument in the first statement for a docstring.
    """

    source = '''
"""
Provide one undocumented override fixture.
"""


class Parser:
    """
    Provide one parser fixture.
    """

    def configure(self) -> None:
        self.values.setdefault("formatter", object)
'''

    assert rule_messages(source, RULE_DOC_LAYOUT) == []


def test_naming_allows_framework_protocols_and_private_types() -> None:
    """
    Accept framework-owned spellings, unused parameters, and private types.
    """

    source = '''
"""
Provide one naming fixture.
"""


class _Reader:
    """
    Provide one private reader.
    """


class Case:
    """
    Provide one test case.
    """

    def setUp(self) -> None:
        self.ready = True

    def tearDown(self) -> None:
        self.ready = False

    def inspect(self, **_: object) -> None:
        return None
'''

    assert rule_messages(source, "PY.NAMING.IDENTIFIERS") == []


def test_naming_rejects_opaque_implementation_shorthand() -> None:
    """
    Reject private shorthand while preserving explicit boundary vocabulary.
    """

    source = '''
"""
Provide one naming fixture.
"""


def render(fh: dict[str, object], fil_out: str) -> None:
    """
    Render one fixture.
    """

    xs = fh
    output_path = fil_out
    _ = xs, output_path
'''

    messages = rule_messages(source, RULE_NAMING)

    assert messages == [
        "identifier 'fh' contains opaque shorthand segment(s): fh",
        "identifier 'xs' contains opaque shorthand segment(s): xs",
    ]


def test_topology_counts_blank_lines_before_attached_comments() -> None:
    """
    Keep an attached phase comment with the definition it governs.
    """

    accepted = '''
"""
Provide one topology fixture.
"""

VALUE = 1


# Explain the phase.
def run() -> None:
    """
    Run one fixture.
    """
'''

    assert rule_messages(accepted, RULE_TOPOLOGY) == []


def test_multiline_parameter_lists_and_compact_nested_tuples() -> None:
    """
    Check parameter-list boundaries without expanding compact tuple items.
    """

    accepted = '''
"""
Provide multiline parameter fixtures.
"""

PAIRS = (
    ("left", "right"),
    ("up", "down"),
)


async def run(
    first: int,
    /,
    second: int = 2,
    *values: int,
    third: int,
    **named: int,
) -> None:
    """
    Run one fixture.
    """

    return None


def bare(
    first: int,
    *,
    second: int,
) -> None:
    """
    Run one bare-marker fixture.
    """

    return None
'''

    assert rule_messages(accepted, RULE_MULTILINE) == []

    rejected = '''
"""
Provide one rejected parameter fixture.
"""


def run(
    first: int, second: int
  ) -> None:
    """
    Run one fixture.
    """

    return None
'''

    messages = rule_messages(rejected, RULE_MULTILINE)
    expected = (
        "parameter-list closing delimiter must align with the definition line"
    )

    assert "multiline parameter list requires a trailing comma" in messages
    assert "multiline parameter list requires one item per line" in messages
    assert expected in messages


def test_simple_return_annotations_remain_on_the_definition_line() -> None:
    """
    Reject formatter-unstable parentheses around one simple return type.
    """

    dense = '''
"""
Provide one dense return-annotation fixture.
"""


def result() -> (
    None
):
    return None
'''
    canonical = '''
"""
Provide one canonical return-annotation fixture.
"""


def result() -> None:
    return None
'''

    assert rule_messages(dense, RULE_MULTILINE) == [
        "simple return annotation must remain on the definition line",
    ]
    assert rule_messages(canonical, RULE_MULTILINE) == []


def test_multiline_forms_exclude_sole_generator_calls() -> None:
    """
    Enforce recognized calls without rewriting sole generator arguments.
    """

    source = '''
"""
Provide one multiline fixture.
"""


def values(items: list[int]) -> tuple[bool, list[int]]:
    """
    Return generator and list results.
    """

    matched = all(
        item > 0
        for item in items
    )
    selected = [
        1,
        2,
    ]
    return matched, selected
'''

    assert rule_messages(source, RULE_MULTILINE) == []


def test_multiline_forms_keep_comparisons_with_compact_call_rows() -> None:
    """
    Keep comparisons attached after a bounded compact call payload.
    """

    accepted = '''
"""
Provide one accepted comparison fixture.
"""

assert (
    calculate(
        4.0, 2.0, None, False
    ) == 4.5
)
'''
    rejected = '''
"""
Provide one rejected comparison fixture.
"""

assert (
    calculate(4.0, 2.0, None, False)
    == 4.5
)
'''

    assert rule_messages(accepted, RULE_MULTILINE) == []
    assert rule_messages(rejected, RULE_MULTILINE) == [
        "comparison operator must remain with its left operand",
    ]


def test_compound_conditions_extract_multiline_collection_predicates() -> None:
    """
    Keep a compound condition's boolean relationship visible.
    """

    accepted = '''
"""
Provide one accepted compound-condition fixture.
"""


def classify(value: str, enabled: bool) -> bool:
    """
    Return whether the value is enabled and recognized.
    """

    recognized = value in {"first", "second"}

    if enabled and recognized:
        return True

    return False
'''
    rejected = '''
"""
Provide one rejected compound-condition fixture.
"""


def classify(value: str, enabled: bool) -> bool:
    """
    Return whether the value is enabled and recognized.
    """

    if enabled and value in {
        "first",
        "second",
    }:
        return True

    return False
'''

    assert rule_messages(accepted, RULE_MULTILINE) == []
    assert rule_messages(rejected, RULE_MULTILINE) == [
        "compound condition with a multiline collection requires named "
        "predicates",
    ]


def test_multiline_forms_separate_all_block_literal_boundaries() -> None:
    """
    Separate every block literal from its opening and closing delimiters.
    """

    accepted = '''
source = """
function demo() {
    return 0
}
"""
'''
    rejected = '''
write(
    """function demo() {
        return 0
    }""",
)
'''

    assert rule_messages(accepted, RULE_MULTILINE) == []
    assert rule_messages(rejected, RULE_MULTILINE) == [
        "multiline string closer must be on its own line",
        "multiline string opener must be on its own line",
    ]


def test_multiline_forms_measure_dict_unpacking_from_the_stars() -> None:
    """
    Measure a dictionary-unpacking item from its leading stars.
    """

    source = '''
"""
Provide one dictionary-unpacking fixture.
"""

BASE = {
    "left": 1,
}
MERGED = {
    **BASE,
    "right": 2,
}
'''

    assert rule_messages(source, RULE_MULTILINE) == []


def test_multiline_forms_measure_parenthesized_items_from_the_group() -> None:
    """
    Measure a parenthesized item from its leading grouping delimiter.
    """

    source = '''
"""
Provide one parenthesized-item fixture.
"""

VALUES = [
    ("one"),
    (
        "two-"
        "continued"
    ),
]
'''

    assert rule_messages(source, RULE_MULTILINE) == []


def test_module_imports_precede_executable_calls() -> None:
    """
    Detect late imports even where Ruff deliberately exempts importorskip.
    """

    late = """
import pytest

pytest.importorskip("yaml")

from package import value
"""
    canonical = """
import pytest
from package import value
"""

    assert rule_messages(late, RULE_TOPOLOGY) == [
        "module import must precede executable module statements",
    ]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_noncompact_control_flow_has_visible_sibling_boundaries() -> None:
    """
    Separate adjacent compound phases and completed compact guards.
    """

    dense = '''
"""
Provide one control-flow-boundary fixture.
"""


def status(remote: bool) -> int:
    value = 0
    if remote:
        value = 1
        print(value)
    if value:
        print(value)
        return value
    return 0
'''
    canonical = '''
"""
Provide one control-flow-boundary fixture.
"""


def status(remote: bool) -> int:
    value = 0

    if remote:
        value = 1
        print(value)

    if value:
        print(value)

        return value

    return 0
'''
    compact_guards = '''
"""
Provide one compact-guard fixture.
"""


def validate(first: bool, second: bool) -> None:
    if first:
        raise ValueError("first")

    if second:
        raise ValueError("second")
'''

    boundary_message = (
        "noncompact control-flow phase requires a blank-line boundary from "
        "its sibling statement"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [
        boundary_message,
        boundary_message,
        "terminal transfer after a substantive phase requires a blank-line "
        "boundary",
        "terminal transfer after a substantive phase requires a blank-line "
        "boundary",
    ]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []
    assert rule_messages(compact_guards, RULE_TOPOLOGY) == []


def test_compact_transfer_guards_end_with_visible_boundaries() -> None:
    """
    Separate each completed guard from its following sibling statement.
    """

    dense = '''
"""
Provide compact transfer-guard fixtures.
"""


def select(value: int | None) -> int:
    if value is None:
        return 0
    return value


def collect(values: list[int | None]) -> list[int]:
    selected = []

    for value in values:
        if value is None:
            continue
        selected.append(value)

    return selected
'''
    canonical = '''
"""
Provide compact transfer-guard fixtures.
"""


def select(value: int | None) -> int:
    if value is None:
        return 0

    return value


def collect(values: list[int | None]) -> list[int]:
    selected = []

    for value in values:
        if value is None:
            continue

        selected.append(value)

    return selected
'''
    expected = (
        "completed compact transfer guard requires a blank-line boundary from "
        "the following statement"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [expected, expected]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_one_action_branches_are_not_compact_transfer_guards() -> None:
    """
    Separate ordinary guarded work while retaining direct transfers.
    """

    dense = '''
"""
Provide one guarded-action fixture.
"""


def collect(enabled: bool, values: list[int]) -> int:
    current = 1
    if enabled:
        values.append(current)
    current += 1
    return current
'''
    canonical = '''
"""
Provide one canonical guarded-action fixture.
"""


def collect(enabled: bool, values: list[int]) -> int:
    current = 1

    if enabled:
        values.append(current)

    current += 1

    return current
'''
    boundary_message = (
        "noncompact control-flow phase requires a blank-line boundary from "
        "its sibling statement"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [
        boundary_message,
        boundary_message,
        "terminal transfer after a substantive phase requires a blank-line "
        "boundary",
    ]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_noncompact_control_flow_is_separated_from_plain_siblings() -> None:
    """
    Enforce both visible edges of one noncompact control-flow phase.
    """

    dense = '''
"""
Provide one mixed sibling-boundary fixture.
"""


def inspect(enabled: bool) -> int:
    value = 0
    if enabled:
        value = 1
        print(value)
    result = value + 1
    return result
'''
    canonical = '''
"""
Provide one canonical mixed sibling-boundary fixture.
"""


def inspect(enabled: bool) -> int:
    value = 0

    if enabled:
        value = 1
        print(value)

    result = value + 1

    return result
'''
    boundary_message = (
        "noncompact control-flow phase requires a blank-line boundary from "
        "its sibling statement"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [
        boundary_message,
        boundary_message,
        "terminal transfer after a substantive phase requires a blank-line "
        "boundary",
    ]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_substantive_phases_are_separated_from_every_transfer_form() -> None:
    """
    Enforce transfer boundaries while retaining one-step result preparation.
    """

    dense = '''
"""
Provide one terminal-transfer fixture.
"""


def return_value() -> int:
    first = 1
    second = 2
    return first + second


def raise_error() -> None:
    message = "bad"
    print(message)
    raise ValueError(message)


def yield_value() -> object:
    first = 1
    second = 2
    yield first + second


def stop(values: list[int]) -> None:
    for value in values:
        print(value)
        value += 1
        continue


def leave() -> None:
    first = 1
    second = 2
    sys.exit(first + second)
'''
    canonical = (
        dense.replace(
            "    return first + second",
            "\n    return first + second",
        )
        .replace(
            "    raise ValueError(message)",
            "\n    raise ValueError(message)",
        )
        .replace(
            "    yield first + second",
            "\n    yield first + second",
        )
        .replace(
            "        continue",
            "\n        continue",
        )
        .replace(
            "    sys.exit(first + second)",
            "\n    sys.exit(first + second)",
        )
    )
    compact = '''
"""
Provide one compact terminal-transfer fixture.
"""


def build() -> int:
    value = compute()
    return value


def validate(invalid: bool) -> None:
    if invalid:
        raise ValueError("invalid")
'''

    expected_message = (
        "terminal transfer after a substantive phase requires a blank-line "
        "boundary"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [expected_message] * 5
    assert rule_messages(canonical, RULE_TOPOLOGY) == []
    assert rule_messages(compact, RULE_TOPOLOGY) == []


def test_setup_action_and_assertions_have_visible_phases() -> None:
    """
    Separate direct test assertions from setup and later mutations.
    """

    dense = '''
"""
Provide one dense test-phase fixture.
"""


def test_value() -> None:
    value = 1
    assert value == 1
    value += 1
    assert value == 2
'''
    canonical = '''
"""
Provide one canonical test-phase fixture.
"""


def test_value() -> None:
    value = 1

    assert value == 1

    value += 1

    assert value == 2
'''

    assert rule_messages(dense, RULE_TOPOLOGY) == [
        "semantic setup, action, validation, and assertion phases require a "
        "blank-line boundary",
        "semantic setup, action, validation, and assertion phases require a "
        "blank-line boundary",
        "semantic setup, action, validation, and assertion phases require a "
        "blank-line boundary",
    ]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_actions_large_constructions_and_loops_have_visible_phases() -> None:
    """
    Separate fixture setup, baseline actions, case matrices, and loops.
    """

    dense = '''
"""
Provide one dense test-phase fixture.
"""


def test_cases() -> None:
    fixture = load_fixture()
    expected = expected_result()
    validate_fixture(fixture)
    cases = {
        "one": (
            1,
            2,
            3,
            4,
            5,
        ),
    }
    for label, values in cases.items():
        validate_case(label, values)
'''
    canonical = '''
"""
Provide one canonical test-phase fixture.
"""


def test_cases() -> None:
    fixture = load_fixture()
    expected = expected_result()

    validate_fixture(fixture)

    cases = {
        "one": (
            1,
            2,
            3,
            4,
            5,
        ),
    }

    for label, values in cases.items():
        validate_case(label, values)
'''

    expected = (
        "semantic setup, action, validation, and assertion phases require a "
        "blank-line boundary"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [
        expected,
        expected,
        expected,
    ]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_semantic_phase_boundaries_apply_inside_nested_suites() -> None:
    """
    Keep arrange, act, and assert phases visible inside test-owned suites.
    """

    dense = '''
"""
Provide one dense nested test fixture.
"""


def test_nested() -> None:
    with fixture():
        value = observe()
        assert value
'''
    canonical = '''
"""
Provide one canonical nested test fixture.
"""


def test_nested() -> None:
    with fixture():
        value = observe()

        assert value
'''

    expected = (
        "semantic setup, action, validation, and assertion phases require a "
        "blank-line boundary"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [expected]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_semantic_phase_boundaries_apply_outside_tests() -> None:
    """
    Keep setup, validation, and later work visible in production helpers.
    """

    dense = '''
"""
Provide one dense production fixture.
"""


def load_and_validate() -> None:
    first = load_first()
    second = load_second()
    validate_pair(first, second)
    persist_pair(first, second)
'''
    canonical = '''
"""
Provide one canonical production fixture.
"""


def load_and_validate() -> None:
    first = load_first()
    second = load_second()

    validate_pair(first, second)

    persist_pair(first, second)
'''

    expected = (
        "semantic setup, action, validation, and assertion phases require a "
        "blank-line boundary"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [expected, expected]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_long_repeated_validation_calls_remain_one_phase() -> None:
    """
    Keep consecutive validations together despite multiline call spans.
    """

    source = '''
"""
Provide one validation-run fixture.
"""


def validate_values(first: int, second: int) -> None:
    validate_comparison(
        first,
        "gt",
        0,
        "first",
        allow_none=False,
    )
    validate_comparison(
        second,
        "gt",
        0,
        "second",
        allow_none=False,
    )
'''

    assert rule_messages(source, RULE_TOPOLOGY) == []


def test_result_index_assignment_has_visible_return_boundary() -> None:
    """
    Separate a computed result index from its terminal return.
    """

    dense = '''
"""
Provide one dense result fixture.
"""


def selected_values(values: list[int]) -> list[int]:
    selected_indices = find_selected_indices(values)
    return [values[index] for index in selected_indices]
'''
    canonical = '''
"""
Provide one canonical result fixture.
"""


def selected_values(values: list[int]) -> list[int]:
    selected_indices = find_selected_indices(values)

    return [values[index] for index in selected_indices]
'''

    expected = (
        "semantic setup, action, validation, and assertion phases require a "
        "blank-line boundary"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [expected]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_operation_result_assignments_define_visible_phases() -> None:
    """
    Separate arrange, result capture, mutation, and verification topics.
    """

    dense = '''
"""
Provide one dense operation-result fixture.
"""


def test_report() -> None:
    root = fixture_root()
    target = root / "input.txt"
    target.write_text("input")
    report = scan_target(target)
    report["status"] = "reviewed"
    findings = validate_report(report)
    assert not findings


def production_report() -> dict[str, object]:
    root = fixture_root()
    target = root / "input.txt"
    target.write_text("input")
    report = scan_target(target)
    normalize_report(report)
    return report
'''
    canonical = '''
"""
Provide one canonical operation-result fixture.
"""


def test_report() -> None:
    root = fixture_root()
    target = root / "input.txt"
    target.write_text("input")

    report = scan_target(target)

    report["status"] = "reviewed"

    findings = validate_report(report)

    assert not findings


def production_report() -> dict[str, object]:
    root = fixture_root()
    target = root / "input.txt"
    target.write_text("input")

    report = scan_target(target)

    normalize_report(report)

    return report
'''

    expected = (
        "semantic setup, action, validation, and assertion phases require a "
        "blank-line boundary"
    )

    transfer = (
        "terminal transfer after a substantive phase requires a blank-line "
        "boundary"
    )

    assert rule_messages(dense, RULE_TOPOLOGY) == [
        expected,
        expected,
        expected,
        expected,
        expected,
        expected,
        transfer,
    ]
    assert rule_messages(canonical, RULE_TOPOLOGY) == []


def test_checker_is_idempotent_and_rule_selector_rejects_near_misses() -> None:
    """
    Preserve stable reports and reject unknown rule selectors.
    """

    text = (FIXTURES / "accepted/canonical.py").read_text(encoding="utf-8")

    assert analyze_text(text, "accepted/canonical.py") == analyze_text(
        text,
        "accepted/canonical.py",
    )

    with pytest.raises(SystemExit):
        parse_args(["--rule", "PY.DOCSTRING.LAYOU"])


def test_comment_rejects_a_numbered_label_on_a_block_start() -> None:
    """
    A comment numbered like a plan step is a finding; a wrapped line is not.
    """

    expected = (
        "label a comment by what its block does, in prose; never number it"
    )
    numbered = "value = 0\n# 1. Load the table.\nvalue = 1\n"
    paired = "value = 0\n# 5 and 6. Merge both tables.\nvalue = 1\n"
    wrapped = "value = 0\n# Count the steps, from 1 to\n# 5. Then stop.\n"
    inline = "value = 0\nvalue = 1  # 1. Load the table.\n"

    assert expected in rule_messages(numbered, RULE_COMMENTS)
    assert expected in rule_messages(paired, RULE_COMMENTS)
    assert expected not in rule_messages(wrapped, RULE_COMMENTS)
    assert expected not in rule_messages(inline, RULE_COMMENTS)


def test_comment_accepts_the_fixture_perturbation_marker() -> None:
    """
    The marker 'TEST.FIXTURES' requires is a directive, inline or alone.

    Its reason is a short phrase, which the prose checks would refuse.
    """

    inline = "value = 0\ncopy(a, b)  # fixture-perturbation: rewritten\n"
    alone = "value = 0\n# fixture-perturbation: the run rewrites it\n"

    assert rule_messages(inline, RULE_COMMENTS) == []
    assert rule_messages(alone, RULE_COMMENTS) == []


@pytest.mark.parametrize(
    "comment",
    [
        "# fixture-perturbation rewritten in place",
        "# fixture perturbation: rewritten in place",
        "# fixture-perturbations: rewritten in place",
        "# a fixture-perturbation: rewritten in place",
    ],
)
def test_comment_still_checks_a_near_perturbation_marker(
    comment: str,
) -> None:
    """
    A comment that only resembles the marker is ordinary prose.
    """

    expected = [
        "ordinary comment prose must begin with a capital letter",
        "ordinary comment prose must end with terminal punctuation",
    ]

    for source in (f"value = 0\n{comment}\n", f"value = 0  {comment}\n"):
        assert rule_messages(source, RULE_COMMENTS) == expected


PATH_SRC_EXAMPLE = "src/protocol_chipseq_signal_norm/cli/example.py"
PATH_UTILS_IO = "src/protocol_chipseq_signal_norm/utilities/utils_io.py"


def writer_source(call: str) -> str:
    """
    Build one module whose single function makes one file call.
    """

    return f'''
"""
Provide one atomic-output fixture.
"""

import gzip
import os
from pathlib import Path


def write(path: str, mode: str) -> None:
    """
    Make one file call.
    """

    {call}
'''


@pytest.mark.parametrize(
    "call",
    [
        'open(path, "w")',
        'open(path, mode="wb")',
        'open(path, "r+")',
        'open(path, "x")',
        "open(path, mode)",
        'gzip.open(path, "wt")',
        'Path(path).open("w")',
        'Path(path).write_text("x")',
        'Path(path).write_bytes(b"x")',
        "os.open(path, os.O_WRONLY | os.O_CREAT)",
    ],
)
def test_atomic_output_reports_a_direct_write_in_src(call: str) -> None:
    findings = analyze_text(writer_source(call), PATH_SRC_EXAMPLE).findings

    assert [item.rule_id for item in findings] == [RULE_ATOMIC_OUTPUT]


@pytest.mark.parametrize(
    "call",
    [
        "open(path)",
        'open(path, "rb")',
        'open(path, encoding="utf-8")',
        'gzip.open(path, "rt")',
        'open(path, "a")',
        'Path(path).open("r")',
        "os.open(path, os.O_RDONLY)",
    ],
)
def test_atomic_output_passes_a_read_or_an_appended_log(call: str) -> None:
    findings = analyze_text(writer_source(call), PATH_SRC_EXAMPLE).findings

    assert [item.rule_id for item in findings] == []


@pytest.mark.parametrize(
    "path",
    [
        PATH_UTILS_IO,
        "tests/unit/utilities/test_example.py",
        "dev/tools/example.py",
    ],
)
def test_atomic_output_reaches_only_src_outside_utils_io(path: str) -> None:
    findings = analyze_text(writer_source('open(path, "w")'), path).findings

    assert [item.rule_id for item in findings] == []


CLI_FOLDER = "src/protocol_chipseq_signal_norm/cli"
SCRIPT_NAMES = (
    "add_coeffs_namespaced",
    "calculate_scaling_factor_siqchip",
    "calculate_scaling_factor_spike",
    "compute_input_floor",
    "compute_pseudo",
    "compute_pseudo_deeptools",
    "compute_signal",
    "compute_signal_ratio",
    "merge_bins_bdg",
    "parse_metadata_siqchip",
    "relativize_scaling_factors",
    "sum_bdg",
)
CONSOLE_PROJECT = FIXTURES / "rejected/console_scripts"
UNGUARDED = (
    "console-script 'main' lacks the 'run_cli' decorator from "
    "'utilities/utils_cli'."
)
IMPORT_RUN_CLI = (
    "from protocol_chipseq_signal_norm.utilities.utils_cli import run_cli"
)


def script_source(line_import: str, decorator: str, name: str = "main") -> str:
    """
    Return the console-script fixture with the given import and decorator.
    """

    text = (FIXTURES / "accepted/guarded.py").read_text(
        encoding="utf-8",
    )

    return (
        text.replace(IMPORT_RUN_CLI, line_import)
        .replace("@run_cli", decorator)
        .replace("def main(", f"def {name}(")
    )


def find_unguarded(source: str) -> list[str]:
    """
    Return the messages of the guard findings on one console-script module.
    """

    path = f"{CLI_FOLDER}/example.py"
    findings = analyze_text(source, path, frozenset({(path, "main")})).findings

    assert {item.rule_id for item in findings} <= {RULE_ERROR_GUARD}

    return [item.message for item in findings]


def test_script_mains_are_read_from_the_project_scripts() -> None:
    assert load_script_mains(ROOT) == {
        (f"{CLI_FOLDER}/{name}.py", "main") for name in SCRIPT_NAMES
    }


def test_script_mains_are_empty_without_a_project_file() -> None:
    assert load_script_mains(FIXTURES / "absent") == frozenset()


@pytest.mark.parametrize(
    ("line_import", "decorator"),
    [
        (IMPORT_RUN_CLI, "@run_cli"),
        (f"{IMPORT_RUN_CLI} as guard", "@guard"),
    ],
    ids=["plain", "renamed"],
)
def test_error_guard_passes_a_wrapped_main(
    line_import: str,
    decorator: str,
) -> None:
    assert find_unguarded(script_source(line_import, decorator)) == []


@pytest.mark.parametrize(
    ("line_import", "decorator"),
    [
        (IMPORT_RUN_CLI, "# No decorator."),
        ("from functools import cache", "@cache"),
        ("from elsewhere import run_cli", "@run_cli"),
        (f"{IMPORT_RUN_CLI} as guard", "@run_cli"),
        (IMPORT_RUN_CLI.replace("run_cli", "warn_as_note"), "@warn_as_note"),
    ],
    ids=["bare", "decorator", "module", "unbound name", "other name"],
)
def test_error_guard_reports_an_unwrapped_main(
    line_import: str,
    decorator: str,
) -> None:
    messages = find_unguarded(script_source(line_import, decorator))

    assert messages == [UNGUARDED]


def test_error_guard_reports_a_main_the_module_does_not_define() -> None:
    source = script_source(IMPORT_RUN_CLI, "@run_cli", name="run")

    assert find_unguarded(source) == [
        "'[project.scripts]' names 'main', which this module does not define.",
    ]


def test_error_guard_reaches_only_a_console_script_main() -> None:
    source = script_source(IMPORT_RUN_CLI, "# No decorator.")

    findings = analyze_text(source, f"{CLI_FOLDER}/example.py").findings

    assert findings == ()


@pytest.mark.parametrize("name", SCRIPT_NAMES)
def test_error_guard_fails_when_a_real_main_loses_its_decorator(
    name: str,
) -> None:
    path = f"{CLI_FOLDER}/{name}.py"
    source = (ROOT / path).read_text(encoding="utf-8")

    assert find_unguarded(source) == []

    unwrapped = source.replace("@run_cli\ndef main(", "def main(")

    messages = find_unguarded(unwrapped)

    assert unwrapped != source
    assert len(messages) == 1


@pytest.mark.parametrize(
    "prefix",
    ["", "./", f"{CONSOLE_PROJECT}/"],
    ids=["relative", "dotted", "absolute"],
)
def test_error_guard_finds_a_main_however_its_path_is_written(
    prefix: str,
) -> None:
    path = "src/example/unguarded.py"

    result = report(CONSOLE_PROJECT, [f"{prefix}{path}"], RULE_ERROR_GUARD)

    assert result["paths"] == [path]
    assert (path, UNGUARDED) in {
        (item["path"], item["message"]) for item in result["findings"]
    }


def test_error_guard_finds_a_main_in_a_symbolic_link() -> None:
    path = "src/example/linked.py"

    result = report(CONSOLE_PROJECT, [path], RULE_ERROR_GUARD)

    assert (CONSOLE_PROJECT / path).is_symlink()
    assert result["paths"] == [path]
    assert (path, UNGUARDED) in {
        (item["path"], item["message"]) for item in result["findings"]
    }


@pytest.mark.parametrize(
    "paths",
    [["src/example/unguarded.py"], None],
    ids=["named", "whole_tree"],
)
def test_error_guard_reports_a_console_script_without_a_module(
    paths: list[str] | None,
) -> None:
    result = report(CONSOLE_PROJECT, paths, RULE_ERROR_GUARD)

    assert [
        item["message"]
        for item in result["findings"]
        if item["path"] == "pyproject.toml"
    ] == [
        "'[project.scripts]' names 'main' in 'src/example/absent.py', which "
        "does not exist.",
    ]


def test_scan_keeps_a_path_outside_the_root() -> None:
    path = str(FIXTURES / "accepted/canonical.py")

    assert report(CONSOLE_PROJECT, [path])["paths"] == [path]


def test_error_guard_reports_nothing_on_the_tree() -> None:
    assert report(ROOT, rule_id=RULE_ERROR_GUARD)["findings"] == []


def test_error_guard_reaches_the_command_line_report(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    path = "dev/audit/help_examples.py"
    monkeypatch.setattr(
        python_source_policy,
        "load_script_mains",
        lambda _: frozenset({(path, "main")}),
    )

    status = python_source_policy.main(
        ["--root", str(ROOT), "--rule", "PY.ERROR.EXIT", path],
    )

    assert status == 1
    assert "'main' lacks the 'run_cli' decorator" in capsys.readouterr().out
