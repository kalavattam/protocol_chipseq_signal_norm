#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: shell_source_form.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5).
#
# Distributed under the MIT license.


"""
Check a deliberately narrow subset of maintained Bash source form.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import re
import subprocess
from pathlib import Path

from dev.audit.shell_conditionals import (
    INDENT_STEP,
    find_conditional_findings,
    find_string_continuations,
    mask_code,
)
from dev.tools.comment_wrap_format import (
    WRAP_COLUMN,
    find_header_end,
    premature_breaks,
    shell_candidates,
)

RULE_ID = "SHELL.SOURCE.FORM"
RULE_COMMENT = "SHELL.COMMENT.FORM"

SUPERSEDED_COMMENT = re.compile(r"^\s*#(?:  (?=\S)|\+ )")
SUPERSEDED_MESSAGE = (
    "ordinary comment must begin with '# '; the '#  ' and '#+ ' forms are "
    "superseded"
)
LITERAL_TAB_MESSAGE = (
    "write a tab that is data as '\\t' with printf or $'\\t', or use '|' for "
    "a chosen separator"
)
INLINE_COMMENT_MESSAGE = (
    "inline comment needs at least two spaces before '#' and one space after"
)


def _superseded_comment_marker(
    line: str,
    index: int,
    header_end: int,
) -> bool:
    """
    Report whether one line uses a retired ordinary-comment marker.

    `SHELL.COMMENT.FORM` requires `# ` for every nonempty ordinary comment and
    records `#  ` and `#+ ` as superseded rather than as compatibility forms,
    so new and changed source may not use them. Shebangs, ShellCheck
    directives, and the bounded source header carry their own owned syntax and
    are excluded.

    Parameters
    ----------
    line : str
        One physical source line outside any heredoc body.
    index : int
        One-based line number, used to skip the bounded header.
    header_end : int
        The header's last row, from 'find_header_end', or 0 without one.

    Returns
    -------
    superseded : bool
        Whether the line begins with a retired ordinary-comment marker.
    """

    if index <= header_end or "shellcheck" in line:
        return False

    return SUPERSEDED_COMMENT.match(line) is not None


DIAGNOSTIC_RULE_ID = "SHELL.DIAGNOSTIC.FORM"
FUNCTION = re.compile(
    r"^\s*function\s+(?P<name>[A-Za-z_][A-Za-z0-9_]*)\(\)\s*\{",
)
DECLARATION = re.compile(
    r"^\s*(?:local|declare)(?:\s+-(?P<flags>[A-Za-z]+))?\s+(?P<words>.+)$",
)
DECLARED_NAME = re.compile(
    r"^(?P<name>[A-Za-z_][A-Za-z0-9_]*)(?:=(?P<value>.*))?$",
)
NAMEREF_PREFIX_MESSAGE = (
    "a nameref is not an array; name it without arr_ or map_"
)
SCALAR_PREFIX_MESSAGE = "a scalar takes no arr_ or map_ prefix"
ASSIGNMENT_MESSAGE = "recognized array assignment should use the arr_ prefix"
ARRAY_ASSIGNMENT = re.compile(
    r"(?:^|[;&|{]|\$\(|\b(?:then|do|else)\b)\s*"
    r"(?:(?P<command>local|declare|readonly)(?P<flags>(?:\s+-[A-Za-z]+)*)\s+)?"
    r"(?P<name>[A-Za-z_][A-Za-z0-9_]*)=\(",
)
ARRAY_READER = re.compile(
    r"(?<![\w./$-])(?P<command>read|mapfile|readarray)(?=\s)"
    r"(?P<arguments>[^<|;&)]*)",
)
READ_VALUE_OPTIONS = frozenset("adinNptu")
MAPFILE_VALUE_OPTIONS = frozenset("CcdnOsu")
ARRAY_FACET = "array_name"
VARIABLE_FACET = "variable_name"
FILE_FACET = "file_name"
VARIABLE_ASSIGNMENT = re.compile(
    r"(?:^|[;&|]|\{\s|\$\(|\b(?:then|do|else)\b)\s*"
    r"(?P<name>[A-Za-z_][A-Za-z0-9_]*)(?:\[[^\]]*\])?\+?=",
)
KEYWORD_DECLARATION = re.compile(
    r"(?:^|[;&|]|\{\s|\$\(|\b(?:then|do|else)\b)\s*"
    r"(?P<command>readonly|export)(?P<flags>(?:\s+-[A-Za-z]+)*)\s+"
    r"(?P<words>.+)$",
)
CAMEL_CASE = re.compile(r"[a-z][A-Z]|[A-Z][a-z]")
SCREAMING_CASE = re.compile(r"[A-Z][A-Z0-9]*(?:_[A-Z0-9]+)*")
FILE_NAME = re.compile(r"[a-z][a-z0-9]*(?:_[a-z0-9]+)*\.sh")
VARIABLE_MESSAGES = {
    "camel": "spell a variable name in snake_case, not camelCase",
    "readonly": "spell a readonly name in SCREAMING_SNAKE_CASE",
    "export": "spell an exported project name in SCREAMING_SNAKE_CASE",
}
FILE_MESSAGE = "name a Shell source file in lowercase snake_case"
FUNCTION_ORDER_FACET = "function_order"
FUNCTION_ORDER_MESSAGE = "define a function before its first top-level call"
CALL_START = (
    r"(?:^|[;&|{]|(?<!=)\(|!|"
    r"\b(?:then|do|else|if|elif|while|until)\b)\s*"
)
HEREDOC = re.compile(
    r"(?<!<)(?P<operator><<-?)(?!<)(?P<separator>[ \t]*)"
    r"(?:'(?P<single>[A-Za-z_][A-Za-z0-9_]*)'|"
    r'"(?P<double>[A-Za-z_][A-Za-z0-9_]*)"|'
    r"(?P<plain>[A-Za-z_][A-Za-z0-9_]*))",
)
HEREDOC_SEPARATOR_MESSAGE = (
    "heredoc operator and delimiter must be separated by exactly one space"
)
HERESTRING = re.compile(r"(?<!<)<<<(?!<)(?P<separator>[ \t]*)")
HERESTRING_MESSAGE = (
    "herestring operator and word must be separated by exactly one space"
)
FUNCTION_BARE = re.compile(
    r"^[ \t]*[A-Za-z_][A-Za-z0-9_]*[ \t]*\([ \t]*\)[ \t]*\{",
)
FUNCTION_KEYWORD = re.compile(
    r"^[ \t]*function[ \t]+[A-Za-z_][A-Za-z0-9_]*(?P<rest>.*)$",
)
FUNCTION_CANONICAL_REST = re.compile(r"^\(\) \{(?:$|[ \t])")
AWK_PARAMETERS = re.compile(r"^[ \t]*\([^)]")
FUNCTION_FORM_MESSAGE = "declare a Bash function as 'function name() {'"
CASE_OPEN = re.compile(r"^[ \t]*case[ \t].*[ \t]in[ \t]*(?:#.*)?$")
CASE_CLOSE = re.compile(r"^[ \t]*esac\b")
CASE_OPTION_ARM = re.compile(r"^[ \t]*\(?(?P<pattern>-[^()\s]*)\)")
BRACKET_PAIR = re.compile(r"\[(?:_-|-_)\]")
CASE_PAIR_MESSAGE = (
    "write an underscore and hyphen spelling pair as one '[_-]' pattern"
)
OPTION_GLOB = re.compile(r"[?*]")
# A bare catch-all arm reports an unknown option; it matches no near miss.
OPTION_CATCH_ALL = frozenset({"-*", "--*"})
CASE_GLOB_MESSAGE = "spell each option alternative in full, without '?' or '*'"
CASE_TERMINATOR = re.compile(r"(?:;;&?|;&)")
CASE_ARM_END = re.compile(r"(?:^|[^;]);(?:;&?|&)$")
CASE_INDENT_MESSAGES = {
    "pattern": "indent a case pattern one level inside its 'case'",
    "command": "indent a case arm's commands one level inside its pattern",
    "terminator": (
        "put a terminator alone on its line level with its arm's commands"
    ),
}
DRY_RUN_NAMES = frozenset({"dr", "dry", "dryrun"})
DRY_RUN_ARM = frozenset({"-dr", "--dry[_-]run"})
DRY_RUN_MESSAGE = "spell a dry-run option arm exactly '-dr|--dry[_-]run'"
RULE_LAYOUT = "SHELL.SOURCE.LAYOUT"
COMMAND_START = r"(?:^|[;&|({]|\bthen|\bdo|\belse)[ \t]*"
COMMAND_END = r"[ \t]*(?=$|[;&|)}<>#])"
ECHO_EMPTY = re.compile(
    COMMAND_START + r"(?P<echo>echo)[ \t]+(?:\"\"|'')" + COMMAND_END,
)
ECHO_EMPTY_MESSAGE = (
    "write one blank output line as a bare 'echo', not 'echo \"\"'"
)

MESSAGE_TYPE = r"[a-z][a-z0-9_]*(?:_[a-z0-9]+)*"
DIAGNOSTIC = re.compile(
    r'^(?P<indent>[ \t]*)echo[ \t]+"'
    rf"(?P<prefix>{MESSAGE_TYPE}\(.+\):)"
    r'(?P<message>.*)"(?P<tail>[ \t].*)?$',
)
CONTINUED_DIAGNOSTIC = re.compile(
    rf'^[ \t]+"(?P<prefix>{MESSAGE_TYPE}\(.+\):)'
    r'(?P<message>.*)"(?P<tail>[ \t].*)?$',
)
EMPTY_DIAGNOSTIC_CONTEXT = re.compile(
    rf'^[ \t]*echo[ \t]+"{MESSAGE_TYPE}\(\):',
)
SINGLE_QUOTED_DIAGNOSTIC = re.compile(
    rf"^[ \t]*echo[ \t]+'{MESSAGE_TYPE}\(.+\):",
)
DIAGNOSTIC_CONTINUATION = re.compile(
    r'^(?P<indent>[ \t]+)"(?P<message>.*)"(?P<tail>[ \t].*)?$',
)
DIAGNOSTIC_ECHO = re.compile(
    rf'(?<![\w-])echo[ \t]+"(?P<type>{MESSAGE_TYPE})\((?P<context>.*?)\):'
    r'(?:"(?=[ \t]|$)|[ \t])',
)
FUNC_ARGUMENT = re.compile(
    r"(?<![\w-])echo_(?:err|warn|note)_func[ \t]+"
    r'"?\$\{FUNCNAME(?:\[0\])?\}"?(?=[ \t]|$)',
)
FUNCTION_OPEN = re.compile(r"^(?P<indent>[ ]*)function[ ]+\w+\(\)[ ]*\{$")
CONTEXT_FACET = "diagnostic_context"
DIAGNOSTIC_FORM_FACET = "diagnostic_form"
STREAM_FACET = "diagnostic_stream"
STREAM_MESSAGE = "direct an error diagnostic to stderr with '>&2'"
TYPE_FACET = "diagnostic_type"
BASENAME_FACET = "context_basename"
BASENAME_MESSAGE = (
    "name the run script ${0##*/} with any leading '-' removed, not "
    '$(basename "${0}")'
)
# Match a word that is $0 or an expansion of it, such as '${0%.sh}'.
RUN_ZERO = r'"?\$(?:0(?!\w)|\{0(?=[^\w\[]))'
# Match 'basename' on $0, in '$(...)' or backticks, whatever options, option
# arguments, or suffix it takes.
RUN_BASENAME = re.compile(
    rf"(?:\$\(|`)[ \t]*basename(?:[ \t]+[^ \t()`]+)*?[ \t]+{RUN_ZERO}",
)
TYPE_MESSAGE = "write a diagnostic's message type in lowercase snake_case"
# Any word before '(...):' in an echo's first argument reads as a message type.
ANY_TYPE = re.compile(
    r'^[ \t]*echo[ \t]+"(?P<type>[A-Za-z_][A-Za-z0-9_]*)\([^"]*\):',
)
ON_BEHALF_TOKENS = (
    "::",
    "print_context_diag",
    "${FUNCNAME[1]",
    "${BASH_SOURCE[1]",
)
FUNC_ARGUMENT_FACET = "func_argument"
CONTEXT_FUNCTION_MESSAGE = (
    "a diagnostic inside a function names it as '<file>::<function>'"
)
CONTEXT_TOP_MESSAGE = "a diagnostic outside any function names its file alone"
FUNC_ARGUMENT_MESSAGE = (
    "call echo_err, echo_warn, or echo_note, which find the calling function, "
    "rather than a _func variant given ${FUNCNAME[0]}"
)
ECHO_CONTINUED = re.compile(r"^[ \t]*echo[ \t]+\\$")
SNAKE_CASE = re.compile(r"^_?[a-z][a-z0-9]*(?:_[a-z0-9]+)*$")
MAINTAINED_ROOTS = ("bin/", "dev/", "lib/bash/", "install/scripts/", "tests/")
POSIX_BOOTSTRAP = "install/scripts/install_envs_entrypoint.sh"
DIAGNOSTIC_INDENT_MESSAGE = (
    "diagnostic continuation must be indented one additional level"
)
DIAGNOSTIC_PREFIX_MESSAGE = (
    "diagnostic prefix must be the first quoted argument by itself"
)


def is_within_arithmetic(line: str, position: int) -> bool:
    """
    Report whether one position sits inside an arithmetic expansion.

    A '<<' inside '(( ))' is a shift operator, not a heredoc redirection, so
    the separator facet must not judge its spacing.
    """

    depth = 0
    index = 0

    while index < len(line) - 1:
        pair = line[index : index + 2]

        if pair == "((":
            depth += 1
            index += 2

            continue

        if pair == "))":
            depth = max(0, depth - 1)
            index += 2

            continue

        if index == position:
            return depth > 0

        index += 1

    return False


def read_context(line: str, position: int) -> str:
    """
    Return the Shell context of one position on a physical line.

    The scan reads the physical line from its start and keeps a stack of
    contexts. Single and double quotes open strings, and a backslash escapes
    the next character outside single quotes. Inside double quotes, '$(' and a
    backtick open code again, which ends at the matching ')' or backtick, so a
    command substitution inside a quoted assignment is code. An unquoted '#'
    that begins a word starts a comment. A string that opened on an earlier
    line is not seen, so a facet that uses this helper is bounded to operators
    whose line holds their quoting.

    Parameters
    ----------
    line : str
        One physical source line.
    position : int
        Zero-based column to classify.

    Returns
    -------
    context : str
        'single' or 'double' inside a quoted string, 'comment' inside a
        comment, and 'code' otherwise.
    """

    # Each context is its kind and, for code, its count of open parentheses.
    stack: list[list[object]] = [["code", 0]]
    index = 0

    while index < position:
        char = line[index]
        pair = line[index : index + 2]
        context = stack[-1]
        kind = context[0]

        if kind == "single":
            if char == "'":
                stack.pop()

            index += 1

            continue

        if char == "\\":
            index += 2

            continue

        if kind == "double":
            if char == '"':
                stack.pop()
            elif pair == "$(":
                stack.append(["substitution", 0])
                index += 1
            elif char == "`":
                stack.append(["backtick", 0])

            index += 1

            continue

        if kind == "backtick" and char == "`":
            stack.pop()
        elif char == "'":
            stack.append(["single", 0])
        elif char == '"':
            stack.append(["double", 0])
        elif pair == "$(":
            stack.append(["substitution", 0])
            index += 1
        elif char == "(":
            context[1] = int(context[1]) + 1
        elif char == ")" and kind == "substitution" and context[1] == 0:
            stack.pop()
        elif char == ")":
            context[1] = max(0, int(context[1]) - 1)
        elif char == "#" and (index == 0 or line[index - 1] in " \t;("):
            return "comment"

        index += 1

    kind = str(stack[-1][0])

    return kind if kind in {"single", "double"} else "code"


def find_comment_start(line: str) -> int | None:
    """
    Return the column where a physical line's comment begins, if any.

    Only an unquoted '#' that begins a word starts a comment, so a '#' inside a
    string or a parameter expansion such as '${#arr[@]}' does not.

    Parameters
    ----------
    line : str
        One physical source line.

    Returns
    -------
    column : int | None
        Zero-based column of the comment's '#', or None.
    """

    for index, char in enumerate(line):
        if char == "#" and read_context(line, index + 1) == "comment":
            return index

    return None


def _breaks_inline_spacing(line: str) -> bool:
    """
    Return whether a line's inline comment breaks the spacing rule.

    An inline comment follows code on its line. It needs at least two spaces
    before its '#', since two is a minimum and an aligned run may use more, and
    one space after the '#' when text follows.
    """

    comment = find_comment_start(line)

    if comment is None or not line[:comment].strip():
        return False

    code = line[:comment]
    gap = len(code) - len(code.rstrip(" "))
    after = line[comment + 1 : comment + 2]

    return gap < 2 or after not in {"", " "}


def _quoted_or_commented(line: str, position: int) -> bool:
    """
    Report whether one position sits in a quoted string or a comment.
    """

    return read_context(line, position) != "code"


def _breaks_function_form(line: str) -> bool:
    """
    Return whether a line declares a Bash function in another form.

    A declaration without the 'function' keyword, as in 'name() {', breaks the
    form, and so does a 'function' line that does not continue with '() {'. A
    'function' line whose parentheses hold a parameter list is an AWK function
    inside a quoted program, since a Bash function takes none.
    """

    if FUNCTION_BARE.match(line) is not None:
        return True

    keyword = FUNCTION_KEYWORD.match(line)

    if keyword is None:
        return False

    rest = keyword.group("rest")

    return not (
        FUNCTION_CANONICAL_REST.match(rest) or AWK_PARAMETERS.match(rest)
    )


def _case_pair_findings(
    lines: list[tuple[int, str]],
    path: str,
) -> list[Finding]:
    """
    Report split '_' and '-' spellings and '?' or '*' in option arms.

    'SHELL.SOURCE.FORM' asks for one bounded '[_-]' pattern, such as
    '--chunk[_-]size', instead of two alternatives or two arms of one 'case'
    statement that differ only by underscores and hyphens, or a '[_-]' form
    beside a spelling it already covers. Each 'case' keeps its own names, so
    nested and later statements are read apart. An alternative holding '?' or
    '*', other than a bare '-*' or '--*' catch-all, is reported too.

    Parameters
    ----------
    lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.
    path : str
        Repository-relative path for findings.

    Returns
    -------
    findings : list[Finding]
        Blocking 'case_pair' findings, at most one of each kind per arm line.
    """

    findings: list[Finding] = []
    blocks: list[dict[str, str]] = []

    for index, line in lines:
        if CASE_OPEN.match(line):
            blocks.append({})

            continue

        if CASE_CLOSE.match(line):
            if blocks:
                blocks.pop()

            continue

        arm = CASE_OPTION_ARM.match(line)

        if arm is None or not blocks:
            continue

        names = blocks[-1]
        paired = False
        spellings = arm.group("pattern").split("|")

        for spelling in spellings:
            key = BRACKET_PAIR.sub("-", spelling).replace("_", "-")
            paired = paired or names.get(key, spelling) != spelling
            names.setdefault(key, spelling)

        if paired:
            findings.append(
                Finding(RULE_ID, path, index, CASE_PAIR_MESSAGE, "case_pair"),
            )

        if any(
            spelling not in OPTION_CATCH_ALL and OPTION_GLOB.search(spelling)
            for spelling in spellings
        ):
            findings.append(
                Finding(RULE_ID, path, index, CASE_GLOB_MESSAGE, "case_pair"),
            )

    return findings


@dataclasses.dataclass
class _CaseFrame:
    """
    Hold one open 'case' statement's indentation and the state of its arm.

    The state is 'pattern' before an arm, 'continued' inside a pattern that
    ends in '\\', and 'body' inside an arm that spans lines.
    """

    indent: int
    state: str = "pattern"
    pattern: int = 0


def _judge_case_line(
    frame: _CaseFrame,
    stripped: str,
    indent: int,
) -> str | None:
    """
    Return the message key for one line of a 'case' statement, or None.

    The line also moves the statement's state on.
    """

    key: str | None = None

    if frame.state == "body":
        if CASE_TERMINATOR.fullmatch(stripped):
            frame.state = "pattern"

            return (
                None if indent == frame.pattern + INDENT_STEP else "terminator"
            )

        if indent < frame.pattern + INDENT_STEP:
            key = "command"

        if CASE_ARM_END.search(stripped):
            frame.state = "pattern"

        return key

    if frame.state == "pattern":
        if indent != frame.indent + INDENT_STEP:
            key = "pattern"

        frame.pattern = indent

    if stripped.endswith("\\"):
        frame.state = "continued"
    elif CASE_ARM_END.search(stripped):
        frame.state = "pattern"
    else:
        frame.state = "body"

    return key


def _case_indent_findings(
    lines: list[tuple[int, str]],
    continued: set[int],
    path: str,
) -> list[Finding]:
    """
    Report a case pattern, arm line, or terminator off its level.

    'SHELL.SOURCE.FORM' indents a pattern one level inside its 'case' and an
    arm's commands one level inside the pattern, with a terminator alone on its
    line level with them (ruled 2026-12-01). Only a statement whose 'in' ends
    its line is read, and each nested statement is read apart. A pattern
    continued with '\\', a comment, and a line that begins inside a quoted
    string are not judged.

    Parameters
    ----------
    lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.
    continued : set[int]
        Numbers of lines that begin inside a quoted string.
    path : str
        Repository-relative path for findings.

    Returns
    -------
    findings : list[Finding]
        Blocking 'case_indent' findings, at most one per line.
    """

    findings: list[Finding] = []
    frames: list[_CaseFrame] = []

    for index, line in lines:
        comment = find_comment_start(line)
        code = (line if comment is None else line[:comment]).rstrip()
        stripped = code.strip()

        if index in continued or not stripped:
            continue

        if frames and CASE_CLOSE.match(code):
            frames.pop()

            continue

        indent = len(code) - len(code.lstrip(" "))

        if frames:
            key = _judge_case_line(frames[-1], stripped, indent)

            if key is not None:
                findings.append(
                    Finding(
                        RULE_ID,
                        path,
                        index,
                        CASE_INDENT_MESSAGES[key],
                        "case_indent",
                    ),
                )

        if CASE_OPEN.match(line):
            frames.append(_CaseFrame(indent))

    return findings


def _names_dry_run(spelling: str) -> bool:
    """
    Return whether one case-arm alternative spells the dry-run option.
    """

    letters = re.sub(r"[-_]", "", BRACKET_PAIR.sub("", spelling))

    return letters.lower() in DRY_RUN_NAMES


def _dry_run_findings(
    lines: list[tuple[int, str]],
    path: str,
) -> list[Finding]:
    """
    Report option arms whose dry-run spellings are not '-dr|--dry[_-]run'.

    'HELP.ALIAS.PUBLIC' accepts exactly '-dr', '--dry_run', and '--dry-run',
    which a 'case' arm writes as '-dr|--dry[_-]run'. An alternative is a
    dry-run spelling when, with its hyphens, underscores, and '[_-]' removed
    and case ignored, it reads 'dr', 'dry', or 'dryrun', so '--dry' and a lone
    '--dry_run' are reported while '--dry_mode' is not.

    Parameters
    ----------
    lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.
    path : str
        Repository-relative path for findings.

    Returns
    -------
    findings : list[Finding]
        Blocking 'dry_run_spelling' findings, one per arm line.
    """

    findings: list[Finding] = []
    depth = 0

    for index, line in lines:
        if CASE_OPEN.match(line):
            depth += 1

            continue

        if CASE_CLOSE.match(line):
            depth -= 1

            continue

        arm = CASE_OPTION_ARM.match(line)

        if arm is None or not depth:
            continue

        spellings = {
            spelling
            for spelling in arm.group("pattern").split("|")
            if _names_dry_run(spelling)
        }

        if spellings and spellings != DRY_RUN_ARM:
            found = "|".join(sorted(spellings))
            findings.append(
                Finding(
                    RULE_ID,
                    path,
                    index,
                    f"{DRY_RUN_MESSAGE}; found '{found}'",
                    "dry_run_spelling",
                ),
            )

    return findings


def _literal_tab_findings(
    lines: list[str],
    code_lines: list[tuple[int, str]],
    continued: set[int],
    path: str,
) -> list[Finding]:
    """
    Report each line that holds a literal tab, heredoc bodies included.

    A tab in a code line's leading indentation is left to the indentation
    facet, so one tab yields one finding. A line that continues a quoted string
    is data, so a tab at its start is reported here.

    Parameters
    ----------
    lines : list[str]
        Physical Shell source lines.
    code_lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.
    continued : set[int]
        Line numbers that begin inside a quoted string.
    path : str
        Repository-relative path for findings.

    Returns
    -------
    findings : list[Finding]
        'literal_tab' findings, one per line.
    """

    code = {index for index, _ in code_lines} - continued
    findings: list[Finding] = []

    for index, line in enumerate(lines, 1):
        if "\t" not in line:
            continue

        leading = line[: len(line) - len(line.lstrip(" \t"))]

        if index in code and "\t" in leading:
            continue

        findings.append(
            Finding(RULE_ID, path, index, LITERAL_TAB_MESSAGE, "literal_tab"),
        )

    return findings


NUMBERED = re.compile(
    r"^# \d+[A-Za-z]?(?:\s*(?:and|,|to|-)\s*\d+[A-Za-z]?)*[.)]\s",
)
LIST_ITEM = re.compile(r"^#(?P<lead> +)(?:[-*+]|\d+[.)])(?P<gap> +)\S")
HANGING = re.compile(r"^#(?P<pad> {3,})\S")
CODE_LIKE = re.compile(
    r"^# +(?:if|elif|else|fi|for|do|done|while|case|esac|local|declare|echo"
    r"|printf|return|exit|function|then|source)\b|\$\{|\\$|;;$|^# +\w+=",
)
NUMBERED_MESSAGE = (
    "label a comment by what its block does, in prose; never number it"
)
HANGING_MESSAGE = (
    "indent a comment continuation no further than '# ', except under a list "
    "item's text"
)
# An inventory row is one word, optionally tagged with an uppercase '#TAG'. A
# first word holding a capital or a digit is a proper name that keeps its case.
INVENTORY_ROW = re.compile(r"# \S+(?: +#[A-Z]+)?")
PROPER_NAME = re.compile(r"[A-Z0-9]")
# A sentence may close inside parentheses or quotes, a decorative rule line or
# a row of '|'-separated labels is structure rather than prose.
TERMINAL = (".", "!", "?", ":", ".)", ".'", '."', "?)", "!)")
RULE_LINE = re.compile(r"[-=*~#]{3,}")
PROSE_CAPITAL_MESSAGE = "begin ordinary comment prose with a capital letter"
PROSE_STOP_MESSAGE = "end ordinary comment prose with terminal punctuation"
PROSE_DASH_MESSAGE = (
    "write a comma, colon, or parentheses, not ' -- ', as a dash"
)


def _comment_blocks(
    code_lines: list[tuple[int, str]],
    header_end: int,
) -> list[list[tuple[int, str]]]:
    """
    Return runs of adjacent full-line comments at one indentation.

    A run holds each line's number and its text from the '#' on. The header, a
    shebang, and ShellCheck directives are left out, and so is a line that
    begins inside a quoted string, which masked code shows as text.
    """

    blocks: list[list[tuple[int, str]]] = []
    previous = (-1, "")
    quoted = {index for index, _, code in mask_code(code_lines) if code}

    for index, line in code_lines:
        text = line.lstrip(" ")
        indent = line[: len(line) - len(text)]

        if (
            not text.startswith("#")
            or index in quoted
            or index <= header_end
            or text.startswith(("#!", "# shellcheck"))
        ):
            previous = (-1, "")

            continue

        if previous == (index - 1, indent) and blocks:
            blocks[-1].append((index, text.rstrip()))
        else:
            blocks.append([(index, text.rstrip())])

        previous = (index, indent)

    return blocks


def _comment_shape_findings(
    code_lines: list[tuple[int, str]],
    header_end: int,
    path: str,
) -> list[Finding]:
    """
    Report numbered comments, hanging indents, and comment prose candidates.

    A numbered comment is the first line of its block, so a wrapped line that
    happens to start with a number is not one. A hanging indent is a line with
    three or more spaces after '#' that no list item above it in the block
    aligns, since two spaces is the retired marker's own facet. Prose takes a
    capital on its first line, terminal punctuation on its last, and no ' -- '.
    A block in which any line reads as code, such as commented-out Shell, takes
    none of the hanging or prose checks, and neither does an inventory of
    one-word rows, each optionally tagged '#TAG', or one such row naming a
    function the file declares. A first word holding a capital or a digit is a
    proper name, such as 'siQ' or 'bwa-mem2', and keeps its case. All of these
    block.

    Parameters
    ----------
    code_lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.
    header_end : int
        The header's last row, or 0 without one.
    path : str
        Repository-relative path for findings.

    Returns
    -------
    findings : list[Finding]
        'SHELL.COMMENT.FORM' findings, each blocking.
    """

    findings: list[Finding] = []
    declared = {
        function.group("name")
        for _, line in code_lines
        if (function := FUNCTION.match(line)) is not None
    }

    for block in _comment_blocks(code_lines, header_end):
        first_index, first = block[0]
        last_index, last = block[-1]
        columns: set[int] = set()

        code_like = any(CODE_LIKE.search(text) for _, text in block)
        inventory = all(
            INVENTORY_ROW.fullmatch(text) for _, text in block
        ) and (len(block) > 1 or first[2:] in declared)

        if NUMBERED.match(first):
            findings.append(
                Finding(
                    RULE_COMMENT,
                    path,
                    first_index,
                    NUMBERED_MESSAGE,
                    "numbered_comment",
                ),
            )

        if code_like or inventory:
            continue

        for index, text in block:
            item = LIST_ITEM.match(text)

            if item is not None:
                columns.add(item.end() - 1)

            hanging = HANGING.match(text)

            if (
                hanging is not None
                and item is None
                and hanging.end() - 1 not in columns
            ):
                findings.append(
                    Finding(
                        RULE_COMMENT,
                        path,
                        index,
                        HANGING_MESSAGE,
                        "hanging_indent",
                    ),
                )

            if " -- " in re.sub(r"'[^']*'", "''", text):
                findings.append(
                    Finding(
                        RULE_COMMENT,
                        path,
                        index,
                        PROSE_DASH_MESSAGE,
                        "comment_prose",
                    ),
                )

        opening = first[2:3]

        if (
            first.startswith("# ")
            and opening.isalpha()
            and opening.islower()
            and "|" not in first
            and PROPER_NAME.search(first[2:].split(" ", 1)[0]) is None
        ):
            findings.append(
                Finding(
                    RULE_COMMENT,
                    path,
                    first_index,
                    PROSE_CAPITAL_MESSAGE,
                    "comment_prose",
                ),
            )

        if (
            last.startswith("# ")
            and not last.endswith(TERMINAL)
            and "|" not in last
            and RULE_LINE.search(last) is None
        ):
            findings.append(
                Finding(
                    RULE_COMMENT,
                    path,
                    last_index,
                    PROSE_STOP_MESSAGE,
                    "comment_prose",
                ),
            )

    return findings


def read_array_name(command: str, arguments: str) -> str | None:
    """
    Return the array that one 'read' or 'mapfile' call fills, if it names one.

    Parameters
    ----------
    command : str
        'read', 'mapfile', or 'readarray'.
    arguments : str
        The masked words after the command, up to a redirection, pipe, list
        operator, or closing parenthesis.

    Returns
    -------
    name : str | None
        The array name, or None when 'read' takes no '-a' or 'mapfile' fills
        Bash's default 'MAPFILE'.
    """

    words = arguments.split()
    value_options = (
        READ_VALUE_OPTIONS if command == "read" else MAPFILE_VALUE_OPTIONS
    )
    index = 0

    while index < len(words):
        word = words[index]

        if not word.startswith("-") or word == "-":
            return None if command == "read" else word

        for position, option in enumerate(word[1:], 2):
            if option not in value_options:
                continue

            value = word[position:]

            if option == "a" and command == "read":
                if value:
                    return value

                return words[index + 1] if index + 1 < len(words) else None

            if not value:
                index += 1

            break

        index += 1

    return None


def read_declared_names(words: str) -> list[tuple[str, str | None]]:
    """
    Return each name a 'local' or 'declare' line declares, with its value.

    Parameters
    ----------
    words : str
        The masked text after the command and its flags.

    Returns
    -------
    names : list[tuple[str, str | None]]
        Each declared name with the text after its '=', or None when it takes
        no value. A parenthesized value or substitution is read whole, so its
        words are not taken for names, and an unquoted ';', '|', or '&' ends
        the declaration.
    """

    names: list[tuple[str, str | None]] = []
    words_split: list[str] = []
    word = ""
    depth = 0

    for char in words:
        if depth == 0 and char in ";|&":
            break

        if char == "(":
            depth += 1
        elif char == ")":
            depth = max(depth - 1, 0)

        if char.isspace() and depth == 0:
            if word:
                words_split.append(word)

            word = ""
        else:
            word += char

    if word:
        words_split.append(word)

    for item in words_split:
        declared = DECLARED_NAME.match(item)

        if declared is None:
            break

        names.append((declared.group("name"), declared.group("value")))

    return names


def _array_name_findings(
    code_lines: list[tuple[int, str]],
    path: str,
) -> list[Finding]:
    """
    Report array names that lack 'arr_' or 'map_', and others that carry one.

    Every name on a 'local' or 'declare' line with '-a' or '-A' wants 'arr_' or
    'map_'. An assignment 'name=(', with or without 'local', 'declare', or
    'readonly', and the array that 'mapfile', 'readarray', or 'read -a' fills,
    each want 'arr_'; an assignment whose flags include '-a' or '-A' is left to
    the declaration, and so is one to a name the file declares with '-A' or
    '-n', which is associative or a reference. A nameref, and a declared scalar
    given a value, take neither prefix. Prefixes match in either letter case.
    Code is read masked, so a string, a comment, or an arithmetic test is never
    judged.
    """

    masked = mask_code(code_lines)
    associative: set[str] = set()
    references: set[str] = set()
    findings: list[Finding] = []

    for _, _, code in masked:
        declaration = DECLARATION.match(code)

        if declaration is None:
            continue

        flags = declaration.group("flags") or ""

        for name, _ in read_declared_names(declaration.group("words")):
            if "A" in flags:
                associative.add(name)

            if "n" in flags:
                references.add(name)

    for number, _, code in masked:
        declaration = DECLARATION.match(code)

        if declaration is not None:
            flags = declaration.group("flags") or ""
            names = read_declared_names(declaration.group("words"))

            for name, value in names:
                prefixed = name.lower().startswith(("arr_", "map_"))

                if re.search(r"[aA]", flags) is not None:
                    want = "map_" if "A" in flags else "arr_"

                    if not name.lower().startswith(want):
                        kind = "associative array" if "A" in flags else "array"
                        message = (
                            f"recognized {kind} declaration should use the "
                            f"{want} prefix"
                        )
                    else:
                        continue
                elif "n" in flags and prefixed:
                    message = NAMEREF_PREFIX_MESSAGE
                elif (
                    value is not None
                    and value.startswith("(")
                    and "n" not in flags
                    and name not in associative
                    and not name.lower().startswith("arr_")
                ):
                    message = ASSIGNMENT_MESSAGE
                elif (
                    prefixed
                    and value is not None
                    and not value.startswith("(")
                    and re.search(r"[^gilrtux]", flags) is None
                ):
                    message = SCALAR_PREFIX_MESSAGE
                else:
                    continue

                findings.append(
                    Finding(RULE_ID, path, number, message, ARRAY_FACET),
                )

        for assignment in ARRAY_ASSIGNMENT.finditer(code):
            name = assignment.group("name")
            flags = assignment.group("flags") or ""

            if (
                assignment.group("command") not in {"local", "declare"}
                and re.search(r"[aAn]", flags) is None
                and name not in associative
                and name not in references
                and not name.lower().startswith("arr_")
            ):
                findings.append(
                    Finding(
                        RULE_ID,
                        path,
                        number,
                        ASSIGNMENT_MESSAGE,
                        ARRAY_FACET,
                    ),
                )

        for reader in ARRAY_READER.finditer(code):
            command = reader.group("command")
            name = read_array_name(command, reader.group("arguments"))

            if name is not None and not name.lower().startswith("arr_"):
                source = "read -a" if command == "read" else command
                findings.append(
                    Finding(
                        RULE_ID,
                        path,
                        number,
                        f"recognized {source} array should use the arr_ "
                        "prefix",
                        ARRAY_FACET,
                    ),
                )

    return findings


def _read_named_names(code: str) -> list[tuple[str, str]]:
    """
    Return each name one masked code line declares or assigns, with flags.

    A 'readonly' name carries 'r' and an 'export' name 'x', beside the flags
    written; '-r' on a 'local' or 'declare' line is dropped, since a readonly
    local need not be a semantic constant. A function named after '-f' is left
    out, and each name is listed once, with the flags of its first appearance.
    """

    named: list[tuple[str, str]] = []
    declaration = DECLARATION.match(code)

    if declaration is not None:
        flags = (declaration.group("flags") or "").replace("r", "")
        named.extend(
            (name, flags)
            for name, _ in read_declared_names(declaration.group("words"))
        )

    keyword = KEYWORD_DECLARATION.search(code)

    if keyword is not None:
        letters = re.sub(r"[\s-]", "", keyword.group("flags") or "")

        if "f" not in letters:
            implied = "r" if keyword.group("command") == "readonly" else "x"
            named.extend(
                (name, implied + letters)
                for name, _ in read_declared_names(keyword.group("words"))
            )

    named.extend(
        (match.group("name"), "")
        for match in VARIABLE_ASSIGNMENT.finditer(code)
    )

    seen: set[str] = set()
    unique: list[tuple[str, str]] = []

    for name, flags in named:
        if name not in seen:
            seen.add(name)
            unique.append((name, flags))

    return unique


def _judge_variable_name(name: str, flags: str) -> str | None:
    """
    Return the message key for one declared or assigned name, or None.
    """

    if "r" in flags:
        return None if SCREAMING_CASE.fullmatch(name) else "readonly"

    if "x" in flags and name.lower() != name and name.upper() != name:
        return "export"

    return "camel" if CAMEL_CASE.search(name) else None


def _variable_name_findings(
    code_lines: list[tuple[int, str]],
    path: str,
) -> list[Finding]:
    """
    Report a camelCase name, or a readonly or exported name off its case.

    'SHELL.SOURCE.FORM' spells local and ordinary variables in 'snake_case',
    never camelCase, and readonly constants and exported contracts in
    'SCREAMING_SNAKE_CASE' (ruled 2026-12-02). Names on a 'local' or 'declare'
    line, after 'readonly' or 'export', and assigned at the start of a command
    are judged; '-r' on a 'local' or 'declare' line stays review-owned. An
    all-lowercase export may be an inherited variable, so only an exported name
    holding both letter cases is reported.

    Parameters
    ----------
    code_lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.
    path : str
        Repository-relative path for findings.

    Returns
    -------
    findings : list[Finding]
        Blocking 'variable_name' findings, at most one per line.
    """

    findings: list[Finding] = []

    for number, _, code in mask_code(code_lines):
        for name, flags in _read_named_names(code):
            key = _judge_variable_name(name, flags)

            if key is not None:
                findings.append(
                    Finding(
                        RULE_ID,
                        path,
                        number,
                        VARIABLE_MESSAGES[key],
                        VARIABLE_FACET,
                    ),
                )

                break

    return findings


def _function_order_findings(
    code_lines: list[tuple[int, str]],
    path: str,
) -> list[Finding]:
    """
    Report a top-level call to a function the file declares on a later line.

    'SHELL.SOURCE.FORM' puts lifecycle and public functions before their
    invocation. A line outside every function body, which opens with 'function
    name() {' and closes with '}' at its indentation, is top level; a call
    there counts at the start of a command, after a keyword or '!', and inside
    '$(...)'. A call inside a function body is left to review, since Bash
    resolves it only when the call runs.

    Parameters
    ----------
    code_lines : list[tuple[int, str]]
        One-based line numbers and lines outside heredoc bodies.
    path : str
        Repository-relative path for findings.

    Returns
    -------
    findings : list[Finding]
        Blocking 'function_order' findings, at most one per line.
    """

    masked = mask_code(code_lines)
    declared: dict[str, int] = {}

    for number, _, code in masked:
        function = FUNCTION.match(code)

        if function is not None:
            declared.setdefault(function.group("name"), number)

    if not declared:
        return []

    names = "|".join(
        re.escape(name) for name in sorted(declared, key=len, reverse=True)
    )
    call = re.compile(CALL_START + rf"(?P<name>{names})(?=$|[\s;&|)])")
    findings: list[Finding] = []
    indents: list[str] = []

    for number, _, code in masked:
        opening = FUNCTION_OPEN.match(code)

        if opening is not None:
            indents.append(opening.group("indent"))

            continue

        if indents and code == indents[-1] + "}":
            indents.pop()

            continue

        if indents or FUNCTION.match(code):
            continue

        if any(
            declared[match.group("name")] > number
            for match in call.finditer(code)
        ):
            findings.append(
                Finding(
                    RULE_ID,
                    path,
                    number,
                    FUNCTION_ORDER_MESSAGE,
                    FUNCTION_ORDER_FACET,
                ),
            )

    return findings


def _diagnostic_context_findings(
    code_lines: list[tuple[int, str]],
    path: str,
) -> list[Finding]:
    """
    Report diagnostic contexts that misname their function, and _func calls.

    A direct 'echo' diagnostic, its prefix alone or merged with its prose,
    inside a function body, which opens with 'function name() {' and closes
    with '}' at its indentation, names its function after '::', derives it with
    'print_context_diag', or, in a helper reporting on behalf of its caller,
    names the caller with 'FUNCNAME[1]' or 'BASH_SOURCE[1]' expansions; one
    outside any function names no function. A '_func' helper given
    '${FUNCNAME[0]}' names the caller the plain helper already finds. Each
    command is found in masked code, so a string or a comment is never judged.
    """

    findings: list[Finding] = []
    indents: list[str] = []

    for number, line, code in mask_code(code_lines):
        opening = FUNCTION_OPEN.match(code)

        if opening is not None:
            indents.append(opening.group("indent"))

            continue

        if indents and code == indents[-1] + "}":
            indents.pop()

            continue

        for echo in DIAGNOSTIC_ECHO.finditer(line):
            if code[echo.start() : echo.start() + 4] != "echo":
                continue

            context = echo.group("context")
            derived = any(token in context for token in ON_BEHALF_TOKENS)

            if RUN_BASENAME.search(context):
                findings.append(
                    Finding(
                        DIAGNOSTIC_RULE_ID,
                        path,
                        number,
                        BASENAME_MESSAGE,
                        BASENAME_FACET,
                    ),
                )

            if indents and not derived:
                message = CONTEXT_FUNCTION_MESSAGE
            elif not indents and "::" in context:
                message = CONTEXT_TOP_MESSAGE
            else:
                continue

            findings.append(
                Finding(
                    DIAGNOSTIC_RULE_ID,
                    path,
                    number,
                    message,
                    CONTEXT_FACET,
                ),
            )

        findings.extend(
            Finding(
                DIAGNOSTIC_RULE_ID,
                path,
                number,
                FUNC_ARGUMENT_MESSAGE,
                FUNC_ARGUMENT_FACET,
            )
            for call in FUNC_ARGUMENT.finditer(line)
            if code[call.start() : call.start() + 4] == "echo"
        )

    return findings


def _read_code_lines(lines: list[str]) -> list[tuple[int, str]]:
    """
    Return each line outside heredoc bodies with its one-based number.
    """

    code_lines: list[tuple[int, str]] = []
    delimiter: str | None = None

    for index, line in enumerate(lines, 1):
        if delimiter is not None:
            if line.strip() == delimiter:
                delimiter = None

            continue

        code_lines.append((index, line))
        heredoc = HEREDOC.search(line)

        if heredoc is not None:
            delimiter = read_heredoc_delimiter(heredoc)

    return code_lines


def read_heredoc_delimiter(match: re.Match[str]) -> str:
    """
    Return one heredoc's delimiter name, whatever quoting it carries.
    """

    return next(
        value
        for name in ("single", "double", "plain")
        if (value := match.group(name)) is not None
    )


# A facet blocks once maintained Shell reports none of it; every other facet
# stays an advisory inventory. Moving a facet here is a governed change that
# its owner section records.
BLOCKING_FACETS = frozenset(
    {
        "herestring_separator",
        "echo_empty",
        "function_form",
        "function_name",
        "indentation",
        "case_pair",
        "case_indent",
        "dry_run_spelling",
        "inline_comment",
        "literal_tab",
        "conditional_keyword",
        "leading_operator",
        "for_header",
        "test_layout",
        "number_comparison",
        "test_chain",
        "array_name",
        "variable_name",
        "file_name",
        "function_order",
        "diagnostic_context",
        "diagnostic_form",
        "diagnostic_stream",
        "diagnostic_type",
        "context_basename",
        "func_argument",
        "retired_marker",
        "comment_wrap",
        "numbered_comment",
        "hanging_indent",
        "comment_prose",
        "test_indent",
        "test_operand",
        "keyword_indent",
    },
)


@dataclasses.dataclass(frozen=True)
class Finding:
    """
    Represent one bounded Shell-source finding.

    A finding without a facet name comes from a facet that predates per-facet
    blocking and stays advisory.
    """

    rule_id: str
    path: str
    line: int
    message: str
    facet: str = ""

    @property
    def blocking(self) -> bool:
        """
        Report whether this finding's facet blocks.
        """

        return self.facet in BLOCKING_FACETS


def _append_diagnostic_finding(
    findings: list[Finding],
    path: str,
    line: int,
    message: str,
) -> None:
    """
    Append one diagnostic-form finding, under the 'diagnostic_form' facet.
    """

    findings.append(
        Finding(
            DIAGNOSTIC_RULE_ID,
            path,
            line,
            message,
            DIAGNOSTIC_FORM_FACET,
        ),
    )


def _check_split_diagnostic_echo(
    lines: list[str],
    index: int,
    path: str,
    findings: list[Finding],
) -> bool:
    """
    Check a diagnostic whose echo command precedes its first argument.
    """

    if not ECHO_CONTINUED.fullmatch(lines[index]) or index + 1 >= len(lines):
        return False

    argument = CONTINUED_DIAGNOSTIC.fullmatch(lines[index + 1])
    if argument is None:
        return True

    _append_diagnostic_finding(
        findings,
        path,
        index + 1,
        "diagnostic echo and prefix must share the first source line",
    )

    if argument.group("message"):
        _append_diagnostic_finding(
            findings,
            path,
            index + 2,
            "diagnostic prefix must be the first quoted argument by itself",
        )

    if len(lines[index + 1]) > 79:
        _append_diagnostic_finding(
            findings,
            path,
            index + 2,
            "recognized diagnostic source line exceeds 79 columns",
        )

    return True


def _check_invalid_diagnostic_prefix(
    line: str,
    line_number: int,
    path: str,
    findings: list[Finding],
) -> bool:
    """
    Check empty-context and single-quoted diagnostic prefixes.
    """

    if EMPTY_DIAGNOSTIC_CONTEXT.match(line):
        _append_diagnostic_finding(
            findings,
            path,
            line_number,
            "diagnostic script-or-function context must be nonempty",
        )

        return True

    if not SINGLE_QUOTED_DIAGNOSTIC.match(line):
        return False

    _append_diagnostic_finding(
        findings,
        path,
        line_number,
        "diagnostic prefix must use a double-quoted first argument",
    )

    return True


def _check_diagnostic_continuations(
    lines: list[str],
    index: int,
    diagnostic: re.Match[str],
    path: str,
    findings: list[Finding],
) -> int:
    """
    Check adjacent prose arguments and return the next source index.
    """

    line_number = index + 1
    expected_indent = len(diagnostic.group("indent")) + 4
    continuation = index + 1

    while continuation < len(lines):
        current = lines[continuation]
        current_number = continuation + 1

        if len(current) > 79:
            _append_diagnostic_finding(
                findings,
                path,
                current_number,
                "recognized diagnostic source line exceeds 79 columns",
            )

        argument = DIAGNOSTIC_CONTINUATION.fullmatch(current)

        if argument is None:
            _append_diagnostic_finding(
                findings,
                path,
                current_number,
                "diagnostic continuation must be an adjacent double-quoted "
                "argument",
            )

            return continuation

        if len(argument.group("indent")) != expected_indent:
            _append_diagnostic_finding(
                findings,
                path,
                current_number,
                DIAGNOSTIC_INDENT_MESSAGE,
            )

        message = argument.group("message")

        if not message or message != message.strip():
            _append_diagnostic_finding(
                findings,
                path,
                current_number,
                "diagnostic prose argument must be nonempty without edge "
                "whitespace",
            )

        tail = (argument.group("tail") or "").strip()

        if tail == "\\":
            continuation += 1

            continue

        if tail not in {"", ">&2"}:
            _append_diagnostic_finding(
                findings,
                path,
                current_number,
                "diagnostic final line has an unrecognized source suffix",
            )
        elif not tail and diagnostic.group("prefix").startswith("error("):
            findings.append(
                Finding(
                    DIAGNOSTIC_RULE_ID,
                    path,
                    line_number,
                    STREAM_MESSAGE,
                    STREAM_FACET,
                ),
            )

        return continuation + 1

    _append_diagnostic_finding(
        findings,
        path,
        line_number,
        "diagnostic continuation is incomplete",
    )

    return len(lines)


def check_diagnostic_forms(lines: list[str], path: str) -> list[Finding]:
    """
    Check fixture-defined direct-echo diagnostic source forms.

    Parameters
    ----------
    lines : list[str]
        Physical source lines used for location-aware checks.
    path : str
        Repository-relative path associated with the source.

    Returns
    -------
    findings : list[Finding]
        Shell diagnostic-form findings.
    """

    findings: list[Finding] = []
    heredoc_delimiter: str | None = None
    index = 0

    while index < len(lines):
        line = lines[index]

        if heredoc_delimiter is not None:
            if line.strip() == heredoc_delimiter:
                heredoc_delimiter = None

            index += 1

            continue

        heredoc = HEREDOC.search(line)

        if heredoc is not None:
            heredoc_delimiter = read_heredoc_delimiter(heredoc)
            index += 1

            continue

        typed = ANY_TYPE.match(line)

        if typed is not None and not re.fullmatch(
            MESSAGE_TYPE,
            typed.group("type"),
        ):
            findings.append(
                Finding(
                    DIAGNOSTIC_RULE_ID,
                    path,
                    index + 1,
                    TYPE_MESSAGE,
                    TYPE_FACET,
                ),
            )

        if _check_split_diagnostic_echo(lines, index, path, findings):
            index += 1

            continue

        if _check_invalid_diagnostic_prefix(
            line,
            index + 1,
            path,
            findings,
        ):
            index += 1

            continue

        diagnostic = DIAGNOSTIC.fullmatch(line)

        if diagnostic is None:
            index += 1

            continue

        line_number = index + 1

        if len(line) > 79:
            _append_diagnostic_finding(
                findings,
                path,
                line_number,
                "recognized diagnostic source line exceeds 79 columns",
            )

        if diagnostic.group("message"):
            _append_diagnostic_finding(
                findings,
                path,
                line_number,
                DIAGNOSTIC_PREFIX_MESSAGE,
            )
            index += 1

            continue

        if (diagnostic.group("tail") or "").strip() != "\\":
            _append_diagnostic_finding(
                findings,
                path,
                line_number,
                "diagnostic prefix line must continue to a quoted prose "
                "argument",
            )
            index += 1

            continue

        index = _check_diagnostic_continuations(
            lines,
            index,
            diagnostic,
            path,
            findings,
        )

    return findings


def check_text(text: str, path: str = "<memory>") -> list[Finding]:
    """
    Check recognized Bash declarations, indentation, and heredoc forms.

    Parameters
    ----------
    text : str
        Shell source to inspect without executing it.
    path : str
        Diagnostic path associated with the source text.

    Returns
    -------
    findings : list[Finding]
        Stable diagnostics for the deliberately bounded source grammar.
    """

    lines = text.splitlines()
    findings = check_diagnostic_forms(lines, path)
    code_lines = _read_code_lines(lines)

    if path.endswith(".sh") and not FILE_NAME.fullmatch(Path(path).name):
        findings.append(Finding(RULE_ID, path, 1, FILE_MESSAGE, FILE_FACET))

    # The POSIX bootstrap is sh, not Bash; only the case-arm rules bind it.
    if path == POSIX_BOOTSTRAP:
        return (
            findings
            + _case_pair_findings(code_lines, path)
            + _dry_run_findings(code_lines, path)
        )

    heredoc_delimiter: str | None = None
    header_end = find_header_end(lines)
    continued = find_string_continuations(code_lines)

    for index, line in enumerate(lines, 1):
        if heredoc_delimiter is not None:
            if line.strip() == heredoc_delimiter:
                heredoc_delimiter = None

            continue

        if _superseded_comment_marker(line, index, header_end):
            findings.append(
                Finding(
                    RULE_COMMENT,
                    path,
                    index,
                    SUPERSEDED_MESSAGE,
                    "retired_marker",
                ),
            )

        if _breaks_inline_spacing(line):
            findings.append(
                Finding(
                    RULE_COMMENT,
                    path,
                    index,
                    INLINE_COMMENT_MESSAGE,
                    "inline_comment",
                ),
            )

        # A line that continues a quoted string is data, with no indentation.
        leading = (
            ""
            if index in continued
            else line[: len(line) - len(line.lstrip(" \t"))]
        )

        if "\t" in leading:
            findings.append(
                Finding(
                    RULE_ID,
                    path,
                    index,
                    "leading indentation contains a tab",
                    "indentation",
                ),
            )
        elif (
            leading
            and len(leading) % 4
            and not line.lstrip().startswith(("#", ")"))
        ):
            findings.append(
                Finding(
                    RULE_ID,
                    path,
                    index,
                    "recognized code indentation is not a four-space multiple",
                    "indentation",
                ),
            )

        function = FUNCTION.match(line)

        if function is not None and not SNAKE_CASE.fullmatch(
            function.group("name"),
        ):
            findings.append(
                Finding(
                    RULE_ID,
                    path,
                    index,
                    "recognized function name is not snake_case",
                    "function_name",
                ),
            )

        if _breaks_function_form(line):
            findings.append(
                Finding(
                    RULE_ID,
                    path,
                    index,
                    FUNCTION_FORM_MESSAGE,
                    "function_form",
                ),
            )

        findings.extend(
            Finding(
                RULE_ID,
                path,
                index,
                HERESTRING_MESSAGE,
                "herestring_separator",
            )
            for herestring in HERESTRING.finditer(line)
            if herestring.group("separator") != " "
            and not _quoted_or_commented(line, herestring.start())
        )

        findings.extend(
            Finding(RULE_LAYOUT, path, index, ECHO_EMPTY_MESSAGE, "echo_empty")
            for empty in ECHO_EMPTY.finditer(line)
            if read_context(line, empty.start("echo")) == "code"
        )

        heredoc = HEREDOC.search(line)

        if heredoc is not None:
            delimiter = read_heredoc_delimiter(heredoc)
            heredoc_delimiter = delimiter

            if heredoc.group("separator") != " " and not is_within_arithmetic(
                line,
                heredoc.start("operator"),
            ):
                findings.append(
                    Finding(
                        RULE_ID,
                        path,
                        index,
                        HEREDOC_SEPARATOR_MESSAGE,
                    ),
                )

            if delimiter == "EOF":
                findings.append(
                    Finding(
                        RULE_ID,
                        path,
                        index,
                        (
                            "ordinary Shell-text heredoc should use EOM "
                            "instead of EOF"
                        ),
                    ),
                )

    for index, word in premature_breaks(lines, shell_candidates(lines)):
        findings.append(
            Finding(
                RULE_COMMENT,
                path,
                index,
                f"comment breaks before '{word}', which fits through column "
                f"{WRAP_COLUMN}; fill ordinary comment prose greedily",
                "comment_wrap",
            ),
        )

    findings.extend(_case_pair_findings(code_lines, path))
    findings.extend(_dry_run_findings(code_lines, path))
    findings.extend(_case_indent_findings(code_lines, continued, path))
    findings.extend(_literal_tab_findings(lines, code_lines, continued, path))
    findings.extend(_comment_shape_findings(code_lines, header_end, path))
    findings.extend(_array_name_findings(code_lines, path))
    findings.extend(_variable_name_findings(code_lines, path))
    findings.extend(_function_order_findings(code_lines, path))
    findings.extend(_diagnostic_context_findings(code_lines, path))
    findings.extend(
        Finding(RULE_ID, path, index, message, facet)
        for index, facet, message in find_conditional_findings(code_lines)
    )

    return findings


def maintained_paths(root: Path) -> list[str]:
    """
    Return current maintained Shell paths without generated evidence.
    """

    result = subprocess.run(
        [
            "git",
            "ls-files",
            "-z",
            "--cached",
            "--others",
            "--exclude-standard",
            "--",
            "*.sh",
        ],
        cwd=root,
        check=True,
        capture_output=True,
    )

    return sorted(
        path
        for item in result.stdout.split(b"\0")
        if item
        and (path := item.decode("utf-8")).startswith(MAINTAINED_ROOTS)
        and (root / path).is_file()
    )


def scan_paths(
    root: Path,
    paths: list[str] | None = None,
) -> tuple[list[str], list[Finding]]:
    """
    Check explicit paths or current maintained Bash source.

    Parameters
    ----------
    root : Path
        Repository root.
    paths : list[str] | None
        Explicit repository-relative paths, or None to discover them.

    Returns
    -------
    inspected, findings : tuple[list[str], list[Finding]]
        The paths read and checked, in order, and their findings.
    """

    root = root.resolve()
    selected = paths if paths is not None else maintained_paths(root)
    inspected: list[str] = []
    findings: list[Finding] = []

    for path in sorted(set(selected)):
        source = root / path

        if not source.is_file():
            continue

        findings.extend(check_text(source.read_text(encoding="utf-8"), path))
        inspected.append(path)

    return inspected, findings


def scan(root: Path, paths: list[str] | None = None) -> list[Finding]:
    """
    Check explicit paths or current maintained Bash source.
    """

    return scan_paths(root, paths)[1]


def main(argv: list[str] | None = None) -> int:
    """
    Report bounded Shell source-form findings.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    status : int
        Zero when selected Shell source forms pass and one otherwise; with
        '--counts', one only when a blocking facet has a finding.
    """

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--json", action="store_true")
    parser.add_argument(
        "--counts",
        action="store_true",
        help=(
            "Print the inspected-file count and the finding count of each "
            "rule and facet as '|'-separated lines instead of the findings."
        ),
    )
    parser.add_argument("paths", nargs="*")
    args = parser.parse_args(argv)

    inspected, findings = scan_paths(args.root, args.paths or None)

    if args.counts:
        counts: dict[tuple[str, str, str], int] = {}

        for finding in findings:
            kind = "blocking" if finding.blocking else "advisory"
            key = (kind, finding.rule_id, finding.facet or "-")
            counts[key] = counts.get(key, 0) + 1

        print(f"inspected|{len(inspected)}")

        for (kind, rule_id, facet), number in sorted(counts.items()):
            print(f"{kind}|{rule_id}|{facet}|{number}")

        return 1 if any(finding.blocking for finding in findings) else 0
    elif args.json:
        print(
            json.dumps(
                [dataclasses.asdict(item) for item in findings],
                indent=2,
            ),
        )
    else:
        for finding in findings:
            print(
                f"{finding.rule_id}: {finding.path}:{finding.line}: "
                f"{finding.message}",
            )

    return 1 if findings else 0


if __name__ == "__main__":
    raise SystemExit(main())
