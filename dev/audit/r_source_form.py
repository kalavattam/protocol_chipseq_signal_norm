#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: r_source_form.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Check the bounded source form of maintained R files.

The checker masks strings and comments with a small R lexer, then checks
'R.NAMING.IDENTIFIERS' (assigned names and function parameters),
'R.COMMENT.DOCUMENTATION' (comment markers), and 'R.SOURCE.LAYOUT' (four-space
indentation, blank lines around multiline control flow, and the multiline call
form with no trailing comma). Grammatical role, S3 dispatch intent, and
readability stay with review.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import re
import subprocess
from pathlib import Path

RULE_NAMING = "R.NAMING.IDENTIFIERS"
RULE_COMMENT = "R.COMMENT.DOCUMENTATION"
RULE_LAYOUT = "R.SOURCE.LAYOUT"

# Every facet blocks once maintained R reports none of it, which holds while no
# maintained R source exists. Moving a facet out of this set is a governed
# change that the owner sections record.
BLOCKING_FACETS = frozenset(
    {
        "name_camel",
        "name_dot",
        "comment_marker",
        "indent",
        "control_boundary",
        "call_opener",
        "call_item",
        "call_closer",
        "trailing_comma",
    },
)

SNAKE = re.compile(r"^\.?[a-z][a-z0-9]*(?:_[a-z0-9]+)*$")
SCREAMING = re.compile(r"^[A-Z][A-Z0-9]*(?:_[A-Z0-9]+)*$")
UPPER_CAMEL = re.compile(r"^[A-Z][a-zA-Z0-9]*$")
CLASS_GENERATOR = re.compile(
    r"\b(?:setClass|setRefClass|R6Class|new_class)\s*\(",
)
ASSIGNMENT = re.compile(
    r"^(?P<indent>[ \t]*)(?P<name>[A-Za-z.][A-Za-z0-9._]*)[ \t]*(?:<<-|<-|=)"
    r"(?![=])[ \t]*(?P<value>.*)$",
)
FUNCTION = re.compile(r"\bfunction\s*\((?P<params>[^)]*)\)?")
CONTROL = re.compile(r"^[ \t]*(?:if|for|while|repeat)\b")
CALL_OPEN = re.compile(r"[A-Za-z0-9._]\($")


@dataclasses.dataclass(frozen=True)
class Finding:
    """
    Represent one R source-form finding.
    """

    rule_id: str
    path: str
    line: int
    message: str
    facet: str

    @property
    def blocking(self) -> bool:
        """
        Report whether this finding's facet blocks.
        """

        return self.facet in BLOCKING_FACETS


def mask(text: str) -> tuple[list[str], list[str]]:
    """
    Split R source into code with strings blanked and the comment of each line.

    Strings in single or double quotes, raw strings such as 'r"(...)"', and
    backquoted names become runs of spaces of the same width, so brackets and
    commas inside them are not code. A '#' outside a string starts a comment.

    Parameters
    ----------
    text : str
        R source.

    Returns
    -------
    code, comments : tuple[list[str], list[str]]
        Per physical line, the code with strings and the comment blanked, and
        the comment text from its '#', or an empty string.
    """

    code: list[str] = []
    comments: list[str] = []
    quote = ""
    raw_close = ""

    for line in text.splitlines():
        out: list[str] = []
        comment = ""
        index = 0

        while index < len(line):
            char = line[index]

            if raw_close:
                if line.startswith(raw_close, index):
                    out.append(" " * len(raw_close))
                    index += len(raw_close)
                    raw_close = ""

                    continue

                out.append(" ")
            elif quote:
                if char == "\\":
                    out.append("  ")
                    index += 2

                    continue

                if char == quote:
                    quote = ""

                out.append(" ")
            elif char in "rR" and re.match(
                r"[rR]([\"'])(-*)([(\[{])", line[index:]
            ):
                opener = re.match(r"[rR]([\"'])(-*)([(\[{])", line[index:])
                closer = {"(": ")", "[": "]", "{": "}"}[opener.group(3)]
                raw_close = closer + opener.group(2) + opener.group(1)
                out.append(" " * len(opener.group(0)))
                index += len(opener.group(0))

                continue
            elif char in "'\"`":
                quote = char
                out.append(" ")
            elif char == "#":
                comment = line[index:]
                out.append(" " * (len(line) - index))

                break
            else:
                out.append(char)

            index += 1

        code.append("".join(out))
        comments.append(comment)

    return code, comments


def _name_findings(
    name: str,
    value: str,
    line: int,
    path: str,
) -> list[Finding]:
    """
    Check one project-defined name against the R naming forms.
    """

    if SNAKE.match(name) or SCREAMING.match(name):
        return []

    if UPPER_CAMEL.match(name) and CLASS_GENERATOR.search(value):
        return []

    if "." in name.lstrip(".") and value.lstrip().startswith("function"):
        return [
            Finding(
                RULE_NAMING,
                path,
                line,
                f"'{name}' is a dotted function name; review whether it is an "
                "S3 method, whose 'generic.class' punctuation is required",
                "name_dot_method",
            ),
        ]

    if "." in name.lstrip("."):
        return [
            Finding(
                RULE_NAMING,
                path,
                line,
                f"'{name}' uses a dot; periods carry S3 dispatch meaning, so "
                "write snake_case unless this is an S3 method",
                "name_dot",
            ),
        ]

    return [
        Finding(
            RULE_NAMING,
            path,
            line,
            f"'{name}' is not snake_case; project-defined names are "
            "snake_case, SCREAMING_SNAKE_CASE constants, or UpperCamelCase "
            "class generators",
            "name_camel",
        ),
    ]


def check_naming(code: list[str], path: str) -> list[Finding]:
    """
    Check assigned names and function parameters.

    Parameters
    ----------
    code : list[str]
        Code lines with strings and comments blanked.
    path : str
        Repository-relative path reported with each finding.

    Returns
    -------
    findings : list[Finding]
        'R.NAMING.IDENTIFIERS' findings.
    """

    findings: list[Finding] = []

    for number, line in enumerate(code, 1):
        assignment = ASSIGNMENT.match(line)

        if assignment is not None and not line.rstrip().endswith(","):
            findings.extend(
                _name_findings(
                    assignment.group("name"),
                    assignment.group("value"),
                    number,
                    path,
                ),
            )

        for function in FUNCTION.finditer(line):
            for param in function.group("params").split(","):
                name = param.split("=", 1)[0].strip()

                if name and name != "...":
                    findings.extend(_name_findings(name, "", number, path))

    return findings


def check_comments(comments: list[str], path: str) -> list[Finding]:
    """
    Check comment markers: '# ', '#' alone, or roxygen2's "#' ".

    Parameters
    ----------
    comments : list[str]
        The comment of each line, from its '#', or an empty string.
    path : str
        Repository-relative path reported with each finding.

    Returns
    -------
    findings : list[Finding]
        'R.COMMENT.DOCUMENTATION' findings.
    """

    findings: list[Finding] = []

    for number, comment in enumerate(comments, 1):
        if not comment or (number == 1 and comment.startswith("#!")):
            continue

        if (
            comment == "#"
            or comment.startswith(("# ", "#' "))
            or comment == "#'"
        ):
            continue

        findings.append(
            Finding(
                RULE_COMMENT,
                path,
                number,
                "a comment begins with '# ', is '#' alone, or is roxygen2's "
                '"#\' "',
                "comment_marker",
            ),
        )

    return findings


def _block_end(code: list[str], start: int) -> int:
    """
    Return the index of the line where a construct opened at start closes.
    """

    depth = 0
    seen = False

    for index in range(start, len(code)):
        for char in code[index]:
            if char in "({[":
                depth += 1
                seen = True
            elif char in ")}]":
                depth -= 1

        if seen and depth <= 0:
            following = (
                code[index + 1].strip() if index + 1 < len(code) else ""
            )

            if not following.startswith("else"):
                return index

    return len(code) - 1


def check_layout(code: list[str], path: str) -> list[Finding]:
    """
    Check indentation, control-flow boundaries, and multiline calls.

    Indentation is a multiple of four spaces with no tab. A noncompact sibling
    'if', 'for', 'while', or 'repeat' has a blank line before and after it,
    unless it opens or closes the enclosing block. A call broken across lines
    ends its first line with the opening parenthesis, puts one argument on each
    line with no trailing comma, and puts ')' alone on the last line.

    Parameters
    ----------
    code : list[str]
        Code lines with strings and comments blanked.
    path : str
        Repository-relative path reported with each finding.

    Returns
    -------
    findings : list[Finding]
        'R.SOURCE.LAYOUT' findings.
    """

    findings: list[Finding] = []

    for number, line in enumerate(code, 1):
        leading = line[: len(line) - len(line.lstrip(" \t"))]

        if line.strip() and ("\t" in leading or len(leading) % 4):
            findings.append(
                Finding(
                    RULE_LAYOUT,
                    path,
                    number,
                    "indent R code by four spaces per level, with no tab",
                    "indent",
                ),
            )

    for index, line in enumerate(code):
        if not CONTROL.match(line):
            continue

        end = _block_end(code, index)

        if end == index:
            continue

        before = code[index - 1].strip() if index > 0 else ""
        after = code[end + 1].strip() if end + 1 < len(code) else ""

        if before and not before.endswith(("{", "(")):
            findings.append(
                Finding(
                    RULE_LAYOUT,
                    path,
                    index + 1,
                    "put a blank line before a multiline control-flow block",
                    "control_boundary",
                ),
            )

        if after and not after.startswith(("}", ")")):
            findings.append(
                Finding(
                    RULE_LAYOUT,
                    path,
                    end + 1,
                    "put a blank line after a multiline control-flow block",
                    "control_boundary",
                ),
            )

    findings.extend(_call_findings(code, path))

    return findings


def _call_findings(code: list[str], path: str) -> list[Finding]:
    """
    Check the form of each call that spans lines.
    """

    findings: list[Finding] = []
    stack: list[tuple[int, bool]] = []

    for index, line in enumerate(code):
        stripped = line.rstrip()

        for column, char in enumerate(line):
            if char == "(":
                call = column > 0 and re.match(
                    r"[A-Za-z0-9._]", line[column - 1]
                )
                stack.append((index, bool(call)))
            elif char == ")" and stack:
                opened, call = stack.pop()

                if not call or opened == index:
                    continue

                before = line[:column].rstrip()

                if before.strip():
                    findings.append(
                        Finding(
                            RULE_LAYOUT,
                            path,
                            index + 1,
                            "put the closing ')' of a multiline call alone on "
                            "its line",
                            "call_closer",
                        ),
                    )

                last = before if before.strip() else code[index - 1].rstrip()

                if last.endswith(","):
                    findings.append(
                        Finding(
                            RULE_LAYOUT,
                            path,
                            index,
                            "a multiline R call takes no trailing comma",
                            "trailing_comma",
                        ),
                    )

                if not code[opened].rstrip().endswith("("):
                    findings.append(
                        Finding(
                            RULE_LAYOUT,
                            path,
                            opened + 1,
                            "end the first line of a multiline call with its "
                            "opening '('",
                            "call_opener",
                        ),
                    )

        inside = stack and stack[-1][1] and stack[-1][0] < index

        if inside and _top_level_commas(stripped) > 1:
            findings.append(
                Finding(
                    RULE_LAYOUT,
                    path,
                    index + 1,
                    "put one argument on each line of a multiline call",
                    "call_item",
                ),
            )

    return findings


def _top_level_commas(line: str) -> int:
    """
    Count the commas of one line that sit outside its own brackets.
    """

    depth = 0
    count = 0

    for char in line:
        if char in "({[":
            depth += 1
        elif char in ")}]":
            depth = max(0, depth - 1)
        elif char == "," and depth == 0:
            count += 1

    return count + (0 if line.endswith(",") else 1)


def check_text(text: str, path: str) -> list[Finding]:
    """
    Check one R file.

    Parameters
    ----------
    text : str
        R source to inspect without running it.
    path : str
        Repository-relative path of the file.

    Returns
    -------
    findings : list[Finding]
        Naming, comment, and layout findings.
    """

    code, comments = mask(text)

    return (
        check_naming(code, path)
        + check_comments(comments, path)
        + check_layout(code, path)
    )


def maintained_paths(root: Path) -> list[str]:
    """
    Return tracked and nonignored untracked maintained R paths.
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
            "*.R",
            "*.r",
        ],
        cwd=root,
        check=True,
        capture_output=True,
    )

    return sorted(
        {
            path
            for item in result.stdout.split(b"\0")
            if item and (root / (path := item.decode("utf-8"))).is_file()
        },
    )


def scan(
    root: Path,
    paths: list[str] | None = None,
) -> tuple[int, list[Finding]]:
    """
    Check explicit paths, or every maintained R file.

    Parameters
    ----------
    root : Path
        Repository root.
    paths : list[str] | None
        Explicit repository-relative paths, or None to discover them.

    Returns
    -------
    inspected, findings : tuple[int, list[Finding]]
        Number of files read and checked, and their findings.
    """

    selected = paths if paths is not None else maintained_paths(root)
    findings: list[Finding] = []
    inspected = 0

    for path in sorted(set(selected)):
        source = root / path

        if not source.is_file():
            continue

        findings.extend(check_text(source.read_text(encoding="utf-8"), path))
        inspected += 1

    return inspected, findings


def main(argv: list[str] | None = None) -> int:
    """
    Report R source-form findings.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    status : int
        One when a blocking facet has a finding and zero otherwise.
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

    root = args.root.resolve()

    inspected, findings = scan(root, args.paths or None)

    if args.counts:
        counts: dict[tuple[str, str, str], int] = {}

        for finding in findings:
            kind = "blocking" if finding.blocking else "advisory"
            key = (kind, finding.rule_id, finding.facet)
            counts[key] = counts.get(key, 0) + 1

        print(f"inspected|{inspected}")

        for (kind, rule_id, facet), number in sorted(counts.items()):
            print(f"{kind}|{rule_id}|{facet}|{number}")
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

    return 1 if any(finding.blocking for finding in findings) else 0


if __name__ == "__main__":
    raise SystemExit(main())
