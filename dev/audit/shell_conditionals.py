#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: shell_conditionals.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Find Bash conditionals, tests, and 'for' headers that break the #46 forms.

'shell_source_form.py' reports what this module finds under the
'SHELL.SOURCE.FORM' facets it names. The module reads code only: it masks
quoted text, comments, and heredoc bodies before it looks, so an operator
inside a string, an AWK program, or a comment is never judged.
"""

from __future__ import annotations

import re

# A command substitution is code wherever it stands, inside double quotes
# included, so its contents are judged; only string text is masked.
CODE_STATES = frozenset({"code", "sub", "paren"})
KEYWORD_ALONE = re.compile(r"^\s*(?:if|elif|while|until)\s*\\$")
KEYWORD_BANG = re.compile(r"^\s*(?:if|elif|while|until)\s+!\s*\\?$")
KEYWORD_GROUP = re.compile(r"^\s*(?:if|elif|while|until)\s+(?:!\s*)?[{(]$")
FOR_HEADER = re.compile(r"^\s*for\s+\w+\s+in\b(?P<items>.*)\\$")
COMPARISON_START = re.compile(
    r"^(?:==|!=|=~|=|<|>|-(?:eq|ne|lt|le|gt|ge|nt|ot|ef)\b)",
)
NUMBER = re.compile(
    r'^"?(?:-?\d+|\$#|\$\?|\$\{#[^}]*\}|\$\(\(.*\)\))"?$',
)
PLAIN = r"(?:-?\d+|\$#|\$\{?#?[A-Za-z_]\w*(?:\[[@*]\])?\}?|[A-Za-z_]\w*)"
PLAIN_COMPARISON = re.compile(
    rf"^\s*{PLAIN}\s*(?:==|!=|<=|>=|<|>)\s*{PLAIN}\s*$",
)
OPENER = re.compile(r"(?:(?<=^)|(?<=[\s!;(]))(?P<token>\[\[|\(\()(?=\s|$)")
CLOSER = re.compile(r"(?:(?<=^)|(?<=\s))(?P<token>\]\]|\)\))(?=[\s;)&|]|$)")
CLOSING = {"[[": "]]", "((": "))"}
COMMAND_POSITION = re.compile(
    r"(?:^|[\s;&|(])(?:if|elif|while|until|!|&&|\|\||then|do|else|;)$",
)
THEN = re.compile(r"(?:^|;)\s*(?:then|do)\b")
FACET_KEYWORD = "conditional_keyword"
FACET_LAYOUT = "test_layout"
FACET_OPERATOR = "leading_operator"
FACET_NUMBER = "number_comparison"
FACET_FOR = "for_header"
FACET_CHAIN = "test_chain"
FACET_INDENT = "test_indent"
INDENT_STEP = 4
MESSAGES = {
    "keyword": (
        "put a conditional keyword alone on its line, with no '\\' after it"
    ),
    "bang": (
        "never end a line with '!'; put it at the start of the tested "
        "command's line"
    ),
    "group": (
        "open a brace group or subshell on the line under a bare 'if', not on "
        "the 'if' line"
    ),
    "opener": "end a multi-line test's opening line with its opener",
    "backslash": (
        "write no '\\' inside a multi-line test except before a comparison "
        "operator"
    ),
    "closer": "put a multi-line test's closer on its own line",
    "block": (
        "end the line before a bare '&&' or '||' line with '\\', as each "
        "block but the last ends"
    ),
    "operator": (
        "begin a continuation line with '&&' or '||'; never end a line with "
        "one"
    ),
    "number": (
        "compare numbers with '-lt', '-gt', or '(( ))', not '<' or '>' inside "
        "'[[ ]]'"
    ),
    "for_items": "put a multi-line 'for' header's items on continuation lines",
    "for_do": "put 'do' alone after a multi-line 'for' header",
    "chain": (
        "merge a chain of '[[ ]]' tests and plain '(( ))' comparisons into "
        "one '[[ ]]'"
    ),
    "indent_operand": (
        "indent a multi-line test's first operand one level past its opener"
    ),
    "indent_operator": (
        "indent an operator-led line one level past the test's first operand"
    ),
    "indent_group": (
        "indent a group's operands and operators as a test's, and its ')' at "
        "the group's line"
    ),
    "indent_closer": "put a multi-line test's closer at its opener's indent",
    "indent_comparison": (
        "indent a continued comparison one level past its left operand"
    ),
}


def mask_code(lines: list[tuple[int, str]]) -> list[tuple[int, str, str]]:
    """
    Mask quoted text and comments in Bash code lines.

    Quote state carries across lines, so a string or an embedded program that
    spans lines stays masked. A quote character itself is kept, and every
    character between two quotes becomes 'x', so columns are preserved. A
    command substitution is code even inside double quotes, as in the
    multi-line capture form 'x="$(', so its contents stay unmasked, while a
    parameter expansion inside double quotes is masked with its string.

    Parameters
    ----------
    lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.

    Returns
    -------
    masked : list[tuple[int, str, str]]
        Each line number with its original text and its masked code, with the
        comment removed and trailing whitespace stripped.
    """

    masked: list[tuple[int, str, str]] = []
    stack: list[str] = []

    for number, line in lines:
        out: list[str] = []
        index = 0

        while index < len(line):
            char = line[index]
            state = stack[-1] if stack else "code"
            pair = line[index : index + 2]
            code_like = state in CODE_STATES

            if state == "single":
                out.append("'" if char == "'" else "x")

                if char == "'":
                    stack.pop()

                index += 1

                continue

            if char == "\\":
                chunk = line[index : index + 2]
                out.append(chunk if code_like else "x" * len(chunk))
                index += 2

                continue

            if state == "double":
                if char == '"':
                    out.append('"')
                    stack.pop()
                elif pair == "$(":
                    out.append(pair)
                    stack.append("sub")
                    index += 2

                    continue
                elif pair == "${":
                    out.append("xx")
                    stack.append("brace")
                    index += 2

                    continue
                else:
                    out.append("x")

                index += 1

                continue

            if state == "brace":
                if char == "{":
                    stack.append("brace")
                elif char == "}":
                    stack.pop()

                out.append("x")
                index += 1

                continue

            if char == "#" and _starts_word(line, index):
                break

            if state != "code" and pair == "$(":
                out.append(pair)
                stack.append("sub")
                index += 2

                continue

            if char == "'":
                stack.append("single")
            elif char == '"':
                stack.append("double")
            elif state != "code" and char == "(":
                stack.append("paren")
            elif state != "code" and char == ")":
                stack.pop()

            out.append(char)
            index += 1

        masked.append((number, line, "".join(out).rstrip()))

    return masked


def _starts_word(line: str, index: int) -> bool:
    """
    Return whether a '#' at one column begins a word, and so a comment.
    """

    return index == 0 or line[index - 1] in " \t;&|()"


def find_conditional_findings(
    lines: list[tuple[int, str]],
) -> list[tuple[int, str, str]]:
    """
    Report each departure from the #46 forms in Bash code lines.

    Parameters
    ----------
    lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.

    Returns
    -------
    findings : list[tuple[int, str, str]]
        Line number, facet, and message for each finding, in line order.
    """

    masked = mask_code(lines)
    findings: list[tuple[int, str, str]] = []

    findings.extend(_keyword_findings(masked))
    findings.extend(_test_findings(masked))
    findings.extend(_operator_findings(masked))
    findings.extend(_for_findings(masked))
    findings.extend(_chain_findings(masked))
    findings.extend(_indent_findings(masked))

    return sorted(findings)


def _keyword_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report 'if \\', a line ending in '!', and a group opened on the 'if' line.
    """

    findings: list[tuple[int, str, str]] = []

    for number, _, code in masked:
        if KEYWORD_ALONE.match(code):
            findings.append((number, FACET_KEYWORD, MESSAGES["keyword"]))
        elif KEYWORD_BANG.match(code):
            findings.append((number, FACET_KEYWORD, MESSAGES["bang"]))
        elif KEYWORD_GROUP.match(code):
            findings.append((number, FACET_KEYWORD, MESSAGES["group"]))

    return findings


def _test_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report layout departures in multi-line tests and '<' or '>' on numbers.

    A test opens at '[[' or a command-position '((' and closes at its own
    closer. Inside one that spans lines, the opening line ends with the opener,
    a line ends in '\\' only before a line that begins with a comparison
    operator, and the closer stands alone.
    """

    findings: list[tuple[int, str, str]] = []
    open_token = ""

    for position, (number, line, code) in enumerate(masked):
        spans = _test_spans(code, open_token)
        findings.extend(
            (number, FACET_NUMBER, MESSAGES["number"])
            for start, end, token in spans
            if token == "[[" and _compares_numbers(line, code, start, end)
        )

        if open_token:
            closer = _find_closer(code, open_token, 0)

            if closer is not None:
                if code[:closer].strip():
                    findings.append(
                        (number, FACET_LAYOUT, MESSAGES["closer"]),
                    )

                open_token = ""
            elif code.endswith("\\") and not _splits_comparison(
                masked,
                position,
                open_token,
            ):
                findings.append((number, FACET_LAYOUT, MESSAGES["backslash"]))

            continue

        unclosed = _unclosed_opener(code)

        if unclosed is None:
            continue

        column, token = unclosed
        rest = code[column + 2 :].strip()

        if rest == "\\":
            findings.append((number, FACET_LAYOUT, MESSAGES["backslash"]))
        elif rest:
            findings.append((number, FACET_LAYOUT, MESSAGES["opener"]))

        open_token = token

    return findings


def _test_spans(code: str, open_token: str) -> list[tuple[int, int, str]]:
    """
    Return the column spans of the tests on one masked line.

    A test left open by an earlier line spans from column zero to its closer. A
    span with no closer on this line ends at the line's end.
    """

    spans: list[tuple[int, int, str]] = []
    column = 0

    if open_token:
        closer = _find_closer(code, open_token, 0)
        end = len(code) if closer is None else closer
        spans.append((0, end, open_token))
        column = end + 2

    while True:
        opener = OPENER.search(code, column)

        if opener is None:
            return spans

        token = opener.group("token")

        if token == "((" and not _at_command(code, opener.start()):
            column = opener.end()

            continue

        closer = _find_closer(code, token, opener.end())
        end = len(code) if closer is None else closer
        spans.append((opener.end(), end, token))
        column = end + 2


def _find_closer(code: str, token: str, column: int) -> int | None:
    """
    Return the column of the closer that matches one opener, if on this line.
    """

    want = CLOSING[token]

    for closer in CLOSER.finditer(code, column):
        if closer.group("token") == want:
            return closer.start()

    return None


def _at_command(code: str, column: int) -> bool:
    """
    Return whether a '((' at one column opens an arithmetic command.
    """

    before = code[:column].rstrip()

    after_keyword = COMMAND_POSITION.search(before) is not None

    return before == "" or after_keyword


def _splits_comparison(
    masked: list[tuple[int, str, str]],
    position: int,
    token: str,
) -> bool:
    """
    Return whether a '\\' in '[[ ]]' splits a comparison before its operator.
    """

    return token == "[[" and bool(
        COMPARISON_START.match(_next_code(masked, position)),
    )


def _unclosed_opener(code: str) -> tuple[int, str] | None:
    """
    Return the column and token of a test this line opens and leaves open.
    """

    for start, end, token in _test_spans(code, ""):
        if end == len(code) and _find_closer(code, token, start) is None:
            return start - 2, token

    return None


def _next_code(masked: list[tuple[int, str, str]], position: int) -> str:
    """
    Return the next nonempty masked code line, stripped, after one position.
    """

    for _, _, code in masked[position + 1 :]:
        if code.strip():
            return code.strip()

    return ""


def _compares_numbers(line: str, code: str, start: int, end: int) -> bool:
    """
    Return whether a test span compares a number with '<' or '>'.

    The operator is found in the masked code, so a quoted '<' is not one, and
    its neighbors are read from the original text, where a quoted '${#arr[@]}'
    still shows its form.
    """

    tokens = [match.span() for match in re.finditer(r"\S+", code[start:end])]

    for position, (left, right) in enumerate(tokens):
        if code[start + left : start + right] not in ("<", ">"):
            continue

        neighbors = [
            line[start + span[0] : start + span[1]]
            for span in tokens[max(position - 1, 0) : position + 2 : 2]
            if span != (left, right)
        ]

        if any(NUMBER.match(neighbor) for neighbor in neighbors):
            return True

    return False


def _operator_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report a code line that ends in '&&' or '||', with or without '\\'.

    A line that holds the operator alone is the block form's operator line, and
    the code line before it must end in '\\'.
    """

    findings: list[tuple[int, str, str]] = []
    previous = ""

    for number, _, code in masked:
        stripped = code.removesuffix("\\").rstrip()
        trailing = stripped.endswith(("&&", "||"))
        alone = stripped.strip() in ("&&", "||")

        if trailing and not alone:
            findings.append((number, FACET_OPERATOR, MESSAGES["operator"]))
        elif alone and not previous.endswith("\\"):
            findings.append((number, FACET_OPERATOR, MESSAGES["block"]))

        if code.strip():
            previous = code

    return findings


def _for_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report a multi-line 'for' header with items on its first line.

    Also report a header whose last line holds 'do' after its items.
    """

    findings: list[tuple[int, str, str]] = []

    for position, (number, _, code) in enumerate(masked):
        header = FOR_HEADER.match(code)

        if header is None:
            continue

        if header.group("items").strip():
            findings.append((number, FACET_FOR, MESSAGES["for_items"]))

        for later, _, item in masked[position + 1 :]:
            if item.endswith("\\"):
                continue

            if re.search(r"\S.*;\s*do$", item):
                findings.append((later, FACET_FOR, MESSAGES["for_do"]))

            break

    return findings


def _chain_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report a conditional whose test is a chain that merges into one '[[ ]]'.

    Every member is a '[[ ]]' test or a '(( ))' test holding one comparison of
    two plain operands, and at least one is a '[[ ]]' test. A negated member is
    left to review.
    """

    findings: list[tuple[int, str, str]] = []

    for position, (number, _, code) in enumerate(masked):
        keyword = re.match(r"^\s*(?:if|elif|while|until)\b", code)

        if keyword is None:
            continue

        condition, source = _gather_condition(masked, position)

        if condition is None:
            continue

        members = _split_chain(condition, source)

        if (
            len(members) > 1
            and all(_mergeable(*member) for member in members)
            and any(member[0].startswith("[[") for member in members)
        ):
            findings.append((number, FACET_CHAIN, MESSAGES["chain"]))

    return findings


def _gather_condition(
    masked: list[tuple[int, str, str]],
    position: int,
) -> tuple[str | None, str]:
    """
    Return a conditional's test, masked and original, joined across lines.

    The test runs from after the keyword to 'then' or 'do'. A line continued
    with '\\' joins the next, and so does a line ending in an operator. A line
    with neither ends the test, so 'then' or 'do' must come next.
    """

    parts: list[str] = []
    sources: list[str] = []
    continued = True

    for later, (_, line, code) in enumerate(masked[position:]):
        if later == 0:
            keyword = re.match(r"^\s*(?:if|elif|while|until)\b", code)
            start = keyword.end() if keyword else 0
            code, line = code[start:], line[start:]
        elif code.strip() in ("then", "do"):
            return " ".join(parts), " ".join(sources)
        elif not continued:
            return None, ""

        then = THEN.search(code)

        if then is not None:
            parts.append(code[: then.start()])
            sources.append(line[: then.start()])

            return " ".join(parts), " ".join(sources)

        parts.append(code.removesuffix("\\"))
        sources.append(line[: len(code)].removesuffix("\\"))
        continued = later == 0 or code.endswith(("\\", "&&", "||"))

    return None, ""


def _split_chain(condition: str, source: str) -> list[tuple[str, str]]:
    """
    Split a masked test at its top-level '&&' and '||' operators.

    Returns each member's masked and original text, stripped.
    """

    members: list[tuple[str, str]] = []
    depth = 0
    start = 0
    index = 0

    while index < len(condition):
        pair = condition[index : index + 2]

        if pair in ("[[", "(("):
            depth += 1
            index += 2

            continue

        if pair in ("]]", "))") and depth:
            depth -= 1
            index += 2

            continue

        if pair in ("&&", "||") and not depth:
            members.append(
                (condition[start:index].strip(), source[start:index].strip()),
            )
            start = index + 2
            index += 2

            continue

        index += 1

    members.append((condition[start:].strip(), source[start:].strip()))

    return members


def _mergeable(code: str, source: str) -> bool:
    """
    Return whether one chain member can join a merged '[[ ]]' test.
    """

    if code.startswith("[[") and code.endswith("]]"):
        return code.count("[[") == 1 and code.count("]]") == 1

    if code.startswith("((") and code.endswith("))"):
        return PLAIN_COMPARISON.match(source[2:-2]) is not None

    return False


def _indent_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report indentation departures inside multi-line '[[ ]]' and '(( ))' tests.

    The first operand sits one level past the opener's line and each
    operator-led line one level further; a parenthesized group that opens at a
    line's end lays out its own operands and operators the same way from its
    line, and its ')' stands at that line's indentation. A line that begins
    with a comparison operator sits one level past the line before it, and the
    closer stands at the opener's indentation. Any other line inside a test,
    such as one inside a multi-line command substitution, is left to review.
    """

    findings: list[tuple[int, str, str]] = []
    token = ""
    bases: list[int] = []
    first = False
    previous = 0

    for number, _, code in masked:
        stripped = code.strip()
        level = len(code) - len(code.lstrip(" "))

        if not token:
            unclosed = _unclosed_opener(code)

            if unclosed is not None and not code[unclosed[0] + 2 :].strip():
                token = unclosed[1]
                bases = [level]
                first = True
                previous = level

            continue

        if not stripped:
            continue

        closer = _find_closer(code, token, 0)

        if closer is not None and not code[:closer].strip():
            if level != bases[0]:
                findings.append(
                    (number, FACET_INDENT, MESSAGES["indent_closer"]),
                )

            token = ""

            continue

        grouped = len(bases) > 1

        if stripped == ")" and grouped:
            if level != bases[-1]:
                findings.append(
                    (number, FACET_INDENT, MESSAGES["indent_group"]),
                )

            bases.pop()
            previous = level

            continue

        if COMPARISON_START.match(stripped):
            want, key = previous + INDENT_STEP, "indent_comparison"
        elif stripped.startswith(("&&", "||")):
            want = bases[-1] + 2 * INDENT_STEP
            key = "indent_group" if grouped else "indent_operator"
        elif first:
            want = bases[-1] + INDENT_STEP
            key = "indent_group" if grouped else "indent_operand"
        else:
            want, key = level, ""

        if key and level != want:
            findings.append((number, FACET_INDENT, MESSAGES[key]))

        if not COMPARISON_START.match(stripped):
            previous = level
            first = False

        if stripped.endswith("(") and not stripped.endswith("$("):
            bases.append(level)
            first = True

    return findings
