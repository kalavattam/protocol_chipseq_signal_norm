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
# Match an assignment from an unquoted '$(' or backtick substitution.
NAME_CAPTURE = r"(?:local\s+)?[A-Za-z_]\w*=(?:\$\(|`)"
KEYWORD_CAPTURE = re.compile(
    rf"^\s*(?:if|elif|while|until)\s+(?:!\s*)?{NAME_CAPTURE}",
)
BARE_CAPTURE = re.compile(rf"^\s*(?:!\s*)?{NAME_CAPTURE}")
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
FACET_OPERAND = "test_operand"
FACET_KEYWORD_INDENT = "keyword_indent"
INDENT_STEP = 4
BARE_KEYWORD = re.compile(r"^(?P<indent> *)(?P<keyword>if|elif|while|until)$")
KEYWORD_TEST = re.compile(r"^\s*(?:if|elif|while|until)\s+(?P<test>\S.*)$")
FOR_ALONE = re.compile(r"^(?P<indent> *)for\s+\w+\s+in\s*\\$")
PREFIX_ASSIGNMENT = re.compile(r"^(?:!\s+)?[A-Za-z_]\w*=\S*\s*\\$")
KEYWORD_END = {"if": "then", "elif": "then", "while": "do", "until": "do"}
WORD_END = " \t;&|<>"
CLOSER_REST = re.compile(r'^[)}\]]+"?(?:\s*$|\s+(?:\d*[<>]|\\$|\|))')
# Match what may stand before a multi-line test's opener when the test is
# the whole condition: its keyword, '!', or both.
TEST_HEAD = re.compile(r"(?:(?:if|elif|while|until)(?:\s+!)?|!)?")
MESSAGES = {
    "keyword": (
        "put a conditional keyword alone on its line, with no '\\' after it"
    ),
    "bang": (
        "never end a line with '!'; put it at the start of the tested "
        "command's line"
    ),
    "capture": 'quote a command substitution assigned in a test as "$(...)"',
    "group": (
        "open a brace group or subshell on the line under a bare 'if', not on "
        "the 'if' line"
    ),
    "opener": "end a multi-line test's opening line with its opener",
    "member": (
        "hoist a chain member too long for one line into a variable before "
        "the test"
    ),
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
    "operand": "put one operand on each line of a multi-line test",
    "keyword_spans": (
        "put a conditional keyword alone on its line when its test spans lines"
    ),
    "keyword_end": "put 'then' or 'do' alone at its keyword's indentation",
    "chain_first": "indent a chain's first member one level past its keyword",
    "chain_operator": (
        "indent an operator-led chain member two levels past its keyword"
    ),
    "chain_spans": (
        "write a chain whose member spans lines in the block form, each "
        "member a block"
    ),
    "chain_backslash": (
        "end each chain member line but the last with '\\', and the last "
        "without one"
    ),
    "block_operator": (
        "put a block form's bare '&&' or '||' at its keyword's indentation"
    ),
    "invocation": (
        "indent a tested command, with its prefix assignments, one level past "
        "its keyword"
    ),
    "argument": (
        "indent a tested command's first continuation line one level past it, "
        "and none less"
    ),
    "group_closer": (
        "put a group's closer alone at its opener line's indentation, any "
        "redirection after it"
    ),
    "for_item_indent": "indent a multi-line 'for' header's items one level",
    "for_do_indent": "put 'do' at its 'for' header's indentation",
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

    return _mask_lines(lines)[0]


def find_string_continuations(lines: list[tuple[int, str]]) -> set[int]:
    """
    Return the numbers of lines that begin inside a quoted string.

    Such a line continues a string that an earlier line opened, so its leading
    whitespace is data, not code indentation. A line that begins inside a
    command substitution is code, even within double quotes.

    Parameters
    ----------
    lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.

    Returns
    -------
    numbers : set[int]
        The line numbers whose first character lies inside a string.
    """

    return _mask_lines(lines)[1]


def _mask_lines(
    lines: list[tuple[int, str]],
) -> tuple[list[tuple[int, str, str]], set[int]]:
    """
    Return the masked lines and the numbers of lines that begin in a string.
    """

    masked: list[tuple[int, str, str]] = []
    continued: set[int] = set()
    stack: list[str] = []

    for number, line in lines:
        out: list[str] = []
        index = 0

        if stack and stack[-1] not in CODE_STATES:
            continued.add(number)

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

    return masked, continued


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
    findings.extend(_operand_findings(masked))
    findings.extend(_keyword_indent_findings(masked))
    findings.extend(_for_indent_findings(masked))

    return sorted(findings)


def _keyword_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report the departures shown on or under a conditional keyword's line.

    These are 'if \\', a line ending in '!', a group opened on the 'if' line,
    and a tested assignment from an unquoted command substitution, on the
    keyword's line or on the line under a bare keyword.
    """

    findings: list[tuple[int, str, str]] = []
    previous = ""

    for number, _, code in masked:
        if KEYWORD_ALONE.match(code):
            findings.append((number, FACET_KEYWORD, MESSAGES["keyword"]))
        elif KEYWORD_BANG.match(code):
            findings.append((number, FACET_KEYWORD, MESSAGES["bang"]))
        elif KEYWORD_GROUP.match(code):
            findings.append((number, FACET_KEYWORD, MESSAGES["group"]))

        if KEYWORD_CAPTURE.match(code) or (
            BARE_KEYWORD.match(previous) and BARE_CAPTURE.match(code)
        ):
            findings.append((number, FACET_KEYWORD, MESSAGES["capture"]))

        if code.strip():
            previous = code

    return findings


def _test_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report layout departures in multi-line tests and '<' or '>' on numbers.

    A test opens at '[[' or a command-position '((' and closes at its own
    closer. Inside one that spans lines, the opening line ends with the opener,
    a line ends in '\\' only before a line that begins with a comparison
    operator, and the closer stands alone. Such a test is never a chain member:
    '&&' or '||' neither leads to its opener nor follows its closer.
    """

    findings: list[tuple[int, str, str]] = []
    open_token = ""
    open_number = 0
    is_member = False
    previous = ""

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

                after = code[closer + 2 :].strip()

                if is_member or after.startswith(("&&", "||", "\\")):
                    findings.append(
                        (open_number, FACET_LAYOUT, MESSAGES["member"]),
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
            if code.strip():
                previous = code.strip()

            continue

        column, token = unclosed
        rest = code[column + 2 :].strip()
        before = code[:column].strip()
        open_number = number
        is_member = not TEST_HEAD.fullmatch(before) or (
            not before and previous.endswith(("&&", "||"))
        )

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
    two plain operands, and at least one is a '[[ ]]' test. A negated member
    counts as the test it negates, since its '!' moves inside the merged test.
    """

    findings: list[tuple[int, str, str]] = []

    for position, (number, _, code) in enumerate(masked):
        keyword = re.match(r"^\s*(?:if|elif|while|until)\b", code)

        if keyword is None:
            continue

        condition, source = _gather_condition(masked, position)

        if condition is None:
            continue

        members = [
            _strip_bang(*member) for member in _split_chain(condition, source)
        ]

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


def _strip_bang(code: str, source: str) -> tuple[str, str]:
    """
    Return a chain member without its leading '!', masked and original.
    """

    if code.startswith("!"):
        return code[1:].lstrip(), source[1:].lstrip()

    return code, source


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


def _walk_constructs(code: str, stack: list[str], base: int) -> list[int]:
    """
    Track the constructs one masked line opens and closes.

    The stack holds 'sub' for '$(', 'paren' for any other '(', 'test' for '[[',
    'brace' for a '{' word, and 'case' for a 'case' word; a ')' that would
    close a 'case' entry ends a pattern and closes nothing. Returns the columns
    of each '&&' and '||' found while the stack holds exactly 'base' entries,
    none of them 'sub'.
    """

    operators: list[int] = []
    index = 0
    length = len(code)

    while index < length:
        char = code[index]
        pair = code[index : index + 2]
        at_word = index == 0 or code[index - 1] in " \t;&|(!"

        if char == "\\":
            index += 2

            continue

        if pair in ("&&", "||"):
            if len(stack) == base and "sub" not in stack:
                operators.append(index)

            index += 2

            continue

        if pair == "$(":
            stack.append("sub")
            index += 2

            continue

        if pair == "[[" and at_word and _ends_word(code, index + 2):
            stack.append("test")
            index += 2

            continue

        if pair == "]]" and stack and stack[-1] == "test":
            stack.pop()
            index += 2

            continue

        if char == "(":
            stack.append("paren")
        elif char == ")" and stack and stack[-1] in ("paren", "sub"):
            stack.pop()
        elif char == "{" and at_word and _ends_word(code, index + 1):
            stack.append("brace")
        elif char == "}" and at_word and stack and stack[-1] == "brace":
            stack.pop()
        elif at_word and _starts_keyword(code, index, "case"):
            stack.append("case")
        elif (
            at_word
            and _starts_keyword(code, index, "esac")
            and stack
            and stack[-1] == "case"
        ):
            stack.pop()

        index += 1

    return operators


def _starts_keyword(code: str, column: int, word: str) -> bool:
    """
    Return whether one whole word starts at one column of a masked line.
    """

    return code.startswith(word, column) and _ends_word(
        code,
        column + len(word),
    )


def _ends_word(code: str, column: int) -> bool:
    """
    Return whether a word ends at one column of a masked line.
    """

    return column >= len(code) or code[column] in WORD_END


def _indent(code: str) -> int:
    """
    Return the number of leading spaces on one line.
    """

    return len(code) - len(code.lstrip(" "))


def _operand_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report a line of a multi-line test that holds two operands.

    A line holds two operands when, after any leading operator, it holds an
    '&&' or '||' outside the groups and substitutions it opens itself, so a
    group written on one line is one operand. Lines inside a multi-line command
    substitution or group opened by an earlier line are left to their own
    lines: a group's lines are judged as a test's, and a substitution's lines
    are left to review.
    """

    findings: list[tuple[int, str, str]] = []
    token = ""
    stack: list[str] = []

    for number, _, code in masked:
        if not token:
            unclosed = _unclosed_opener(code)

            if unclosed is not None and not code[unclosed[0] + 2 :].strip():
                token = unclosed[1]
                stack = []

            continue

        if not code.strip():
            continue

        closer = _find_closer(code, token, 0)

        if closer is not None and not code[:closer].strip():
            token = ""

            continue

        substitution = "sub" in stack and not code.strip().startswith(")")
        stripped = code.lstrip(" ")
        lead = 2 if stripped.startswith(("&&", "||")) else 0
        base = stack.count("paren")
        operators = _walk_constructs(stripped[lead:], stack, base)

        if operators and not substitution:
            findings.append((number, FACET_OPERAND, MESSAGES["operand"]))

    return findings


def _keyword_indent_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report indentation departures under a bare 'if', 'elif', 'while', 'until'.

    The test runs to the 'then' or 'do' that stands at the keyword's depth. Its
    lines at that depth take one of three forms: a block form when a bare '&&'
    or '||' line separates its members, a chain when a member line begins with
    an operator, and otherwise a single command. Lines inside a group,
    substitution, or quoted string that an earlier line opened are not judged,
    except the line that closes a group opened at the test's depth.
    """

    findings: list[tuple[int, str, str]] = []

    for position, (number, _, code) in enumerate(masked):
        bare = BARE_KEYWORD.match(code)

        if bare is None:
            if _test_continues(code):
                findings.append(
                    (number, FACET_KEYWORD_INDENT, MESSAGES["keyword_spans"]),
                )

            continue

        level = len(bare.group("indent"))
        body, end = _gather_keyword_body(
            masked,
            position,
            KEYWORD_END[bare.group("keyword")],
        )

        if end is None:
            continue

        number, _, line = end

        if line.strip() not in ("then", "do") or _indent(line) != level:
            findings.append(
                (number, FACET_KEYWORD_INDENT, MESSAGES["keyword_end"]),
            )

        findings.extend(_closer_findings(body))
        top = [item for item in body if item[2] == 0]
        stripped = [item[1].strip() for item in top]

        if any(text in ("&&", "||") for text in stripped):
            findings.extend(_command_findings(top, level))
        elif any(text.startswith(("&&", "||")) for text in stripped):
            findings.extend(_chain_indent_findings(body, top, level))
        else:
            findings.extend(_command_findings(top, level))

        if body and body[-1][1].endswith("\\"):
            findings.append(
                (
                    body[-1][0],
                    FACET_KEYWORD_INDENT,
                    MESSAGES["chain_backslash"],
                ),
            )

    return findings


def _test_continues(code: str) -> bool:
    """
    Return whether a keyword line's test goes on past the line.

    The test goes on when the line ends in '\\' or leaves a group or
    substitution open, unless it ends with 'then' or 'do' or opens a multi-line
    '[[ ]]' or '(( ))' test, which has its own form.
    """

    keyword = KEYWORD_TEST.match(code)

    if keyword is None or _unclosed_opener(code) is not None:
        return False

    test = keyword.group("test").rstrip()

    if re.search(r"(?:^|;)\s*(?:then|do)$", test):
        return False

    stack: list[str] = []
    _walk_constructs(test, stack, -1)

    return bool(stack) or test.endswith("\\")


def _gather_keyword_body(
    masked: list[tuple[int, str, str]],
    position: int,
    word: str,
) -> tuple[list[tuple[int, str, int, int]], tuple[int, str, str] | None]:
    """
    Return the test lines under a bare keyword and the line that ends them.

    Each test line comes with its stack depth before and after it; a line that
    begins inside a quoted string has depth -1 at both ends. The ending line is
    the first, at the keyword's depth, that is 'then' or 'do' or ends with one
    after ';'.
    """

    body: list[tuple[int, str, int, int]] = []
    stack: list[str] = []
    ending = re.compile(rf"(?:^|;)\s*{word}$")

    for number, line, code in masked[position + 1 :]:
        stripped = code.strip()

        if not stripped:
            continue

        if code[:1] == "x" and line[:1].isspace():
            body.append((number, code, -1, -1))

            continue

        before = len(stack)
        trial = list(stack)
        _walk_constructs(code, trial, -1)

        if not trial and ending.search(stripped):
            return body, (number, line, code)

        stack[:] = trial
        body.append((number, code, before, len(stack)))

    return body, None


def _closer_findings(
    body: list[tuple[int, str, int, int]],
) -> list[tuple[int, str, str]]:
    """
    Report a closer of a group opened at the test's depth that strays.

    The line that returns the depth to zero, when it begins with ')' or '}',
    stands at the indentation of the line that opened the group and holds
    nothing after the closer but a quote, a redirection, a pipe, or '\\'.
    """

    findings: list[tuple[int, str, str]] = []
    opener = 0

    for number, code, before, after in body:
        if before == 0 and after > 0:
            opener = _indent(code)
        elif before > 0 and after == 0 and code.strip()[:1] in ")}":
            stripped = code.strip()

            if _indent(code) != opener or not CLOSER_REST.match(stripped):
                findings.append(
                    (number, FACET_KEYWORD_INDENT, MESSAGES["group_closer"]),
                )

    return findings


def _chain_indent_findings(
    body: list[tuple[int, str, int, int]],
    top: list[tuple[int, str, int, int]],
    level: int,
) -> list[tuple[int, str, str]]:
    """
    Report a chain's member indentation and a member that spans lines.

    A member whose test brackets span lines is left to test_layout, which tells
    the writer to hoist it; an arithmetic expansion is no such test.
    """

    findings: list[tuple[int, str, str]] = []
    quoted = {
        body[index - 1][0]
        for index in range(1, len(body))
        if body[index][2] == -1 and body[index - 1][2] == 0
    }

    for index, (number, code, _, after) in enumerate(top):
        stripped = code.strip()

        if index == 0:
            want, key = level + INDENT_STEP, "chain_first"
        elif stripped.startswith(("&&", "||")):
            want, key = level + 2 * INDENT_STEP, "chain_operator"
        else:
            want, key = -1, "chain_spans"

        if _indent(code) != want:
            findings.append((number, FACET_KEYWORD_INDENT, MESSAGES[key]))

        if (
            (after > 0 or number in quoted)
            and key != "chain_spans"
            and _unclosed_opener(code) is None
        ):
            findings.append(
                (number, FACET_KEYWORD_INDENT, MESSAGES["chain_spans"]),
            )

    findings.extend(
        (number, FACET_KEYWORD_INDENT, MESSAGES["chain_backslash"])
        for number, code, before, after in body[:-1]
        if before == 0
        and after == 0
        and number not in quoted
        and not code.endswith("\\")
    )

    return findings


def _command_findings(
    top: list[tuple[int, str, int, int]],
    level: int,
) -> list[tuple[int, str, str]]:
    """
    Report the indentation of tested commands and of the block form.

    Each block, or the single command, begins with its invocation one level
    past the keyword, after any prefix assignments on lines of their own at the
    same level. Its first continuation line sits one level past the invocation
    and none sits less. A bare '&&' or '||' stands at the keyword's
    indentation.
    """

    findings: list[tuple[int, str, str]] = []
    invocation = level + INDENT_STEP
    expect_invocation = True
    continuation = 0

    for number, code, _, _ in top:
        stripped = code.strip()

        if stripped in ("&&", "||"):
            if _indent(code) != level:
                findings.append(
                    (number, FACET_KEYWORD_INDENT, MESSAGES["block_operator"]),
                )

            expect_invocation = True

            continue

        if expect_invocation:
            if _indent(code) != invocation:
                findings.append(
                    (number, FACET_KEYWORD_INDENT, MESSAGES["invocation"]),
                )

            expect_invocation = bool(PREFIX_ASSIGNMENT.match(stripped))
            continuation = 0

            continue

        continuation += 1
        depth = _indent(code)

        if depth < invocation + INDENT_STEP or (
            continuation == 1 and depth != invocation + INDENT_STEP
        ):
            findings.append(
                (number, FACET_KEYWORD_INDENT, MESSAGES["argument"]),
            )

    return findings


def _for_indent_findings(
    masked: list[tuple[int, str, str]],
) -> list[tuple[int, str, str]]:
    """
    Report a multi-line 'for' header's item and 'do' indentation.

    Item lines at the header's depth sit one level past 'for', and 'do' at the
    'for' indentation.
    """

    findings: list[tuple[int, str, str]] = []

    for position, (_, _, code) in enumerate(masked):
        header = FOR_ALONE.match(code)

        if header is None:
            continue

        level = len(header.group("indent"))
        stack: list[str] = []
        items = True

        for number, _, line in masked[position + 1 :]:
            stripped = line.strip()

            if not stripped:
                continue

            if not stack and stripped == "do":
                if _indent(line) != level:
                    findings.append(
                        (number, FACET_FOR, MESSAGES["for_do_indent"]),
                    )

                break

            if not items:
                break

            if not stack and _indent(line) != level + INDENT_STEP:
                findings.append(
                    (number, FACET_FOR, MESSAGES["for_item_indent"]),
                )

            _walk_constructs(line, stack, -1)
            items = bool(stack) or line.endswith("\\")

    return findings
