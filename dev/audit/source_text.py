#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: source_text.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Check natural-language characters and words in maintained source files.

The checker reads maintained Python, Shell, AWK, R, TOML, and JSON source and
sorts every position it reports into code or prose: Python by its tokenizer,
Shell by the Shell checker's quote and comment scanner, and AWK and R by their
'#' comments. 'SOURCE.COMPARISON.CONTEXT' asks for ASCII comparison operators
in executable and machine contexts and allows the mathematical symbols in
genuine mathematical prose, so a symbol in code blocks and one in a comment,
string, or docstring is an advisory review candidate. 'SOURCE.TEXT.TABS' allows
no literal tab, so each line holding one blocks, outside Shell, which the Shell
checker reports.
"""

from __future__ import annotations

import argparse
import dataclasses
import io
import json
import subprocess
import tokenize
from pathlib import Path

from dev.audit.shell_source_form import (
    HEREDOC,
    is_within_arithmetic,
    read_context,
    read_heredoc_delimiter,
)

RULE_COMPARISON = "SOURCE.COMPARISON.CONTEXT"
RULE_TABS = "SOURCE.TEXT.TABS"
TAB_MESSAGE = (
    "write a tab that is data as the language's escape, or use '|' for a "
    "chosen separator"
)
SYMBOLS = (chr(0x2265), chr(0x2264))
PATTERNS = ("*.py", "*.sh", "*.awk", "*.R", "*.toml", "*.json")

# A facet blocks once maintained source reports none of it; a review-candidate
# facet stays advisory, because a reader decides whether the text is prose.
BLOCKING_FACETS = frozenset({"comparison_code", "literal_tab"})


@dataclasses.dataclass(frozen=True)
class Finding:
    """
    Represent one source-text finding.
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


def _python_prose(text: str) -> set[tuple[int, int]]:
    """
    Return the (line, column) cells that Python comments and strings cover.
    """

    cells: set[tuple[int, int]] = set()

    try:
        tokens = list(tokenize.generate_tokens(io.StringIO(text).readline))
    except (tokenize.TokenError, SyntaxError):
        return cells

    lines = text.splitlines()

    for token in tokens:
        if token.type not in {tokenize.COMMENT, tokenize.STRING}:
            continue

        (row, col), (end_row, end_col) = token.start, token.end

        for number in range(row, end_row + 1):
            width = len(lines[number - 1]) if number - 1 < len(lines) else 0
            first = col if number == row else 0
            last = end_col if number == end_row else width
            cells.update((number, column) for column in range(first, last))

    return cells


def _is_prose(path: str, text: str) -> list[list[bool]]:
    """
    Return, for each line and column of one file, whether it is prose.

    Parameters
    ----------
    path : str
        Repository-relative path, whose suffix selects the language.
    text : str
        File contents.

    Returns
    -------
    prose : list[list[bool]]
        One row per physical line; a column is True inside a comment, string,
        docstring, or heredoc body, and False in code.
    """

    lines = text.splitlines()
    suffix = Path(path).suffix

    if suffix == ".py":
        cells = _python_prose(text)

        return [
            [(number, column) in cells for column in range(len(line))]
            for number, line in enumerate(lines, 1)
        ]

    if suffix in {".toml", ".json"}:
        return [[False] * len(line) for line in lines]

    if suffix in {".awk", ".R"}:
        rows: list[list[bool]] = []

        for line in lines:
            start = line.find("#")
            start = len(line) if start < 0 else start
            rows.append([column >= start for column in range(len(line))])

        return rows

    rows = []
    delimiter: str | None = None

    for line in lines:
        if delimiter is not None:
            rows.append([True] * len(line))

            if line.strip() == delimiter:
                delimiter = None

            continue

        rows.append(
            [
                read_context(line, column) != "code"
                for column in range(len(line))
            ],
        )
        heredoc = HEREDOC.search(line)

        if heredoc is not None and not is_within_arithmetic(
            line,
            heredoc.start("operator"),
        ):
            delimiter = read_heredoc_delimiter(heredoc)

    return rows


def check_comparison_text(text: str, path: str) -> list[Finding]:
    """
    Report each mathematical comparison symbol in one source file.

    Parameters
    ----------
    text : str
        Source to inspect without running it.
    path : str
        Repository-relative path of the file.

    Returns
    -------
    findings : list[Finding]
        A blocking finding for a symbol in code or machine configuration, and
        an advisory candidate for one in a comment, string, or docstring.
    """

    findings: list[Finding] = []

    if not any(symbol in text for symbol in SYMBOLS):
        return findings

    prose = _is_prose(path, text)

    for number, line in enumerate(text.splitlines(), 1):
        for column, char in enumerate(line):
            if char not in SYMBOLS:
                continue

            ascii_form = ">=" if char == SYMBOLS[0] else "<="

            if prose[number - 1][column]:
                findings.append(
                    Finding(
                        RULE_COMPARISON,
                        path,
                        number,
                        f"'{char}' in a comment, string, or docstring: keep "
                        f"it only in mathematical prose, and write "
                        f"'{ascii_form}' where the text explains code",
                        "comparison_prose",
                    ),
                )
            else:
                findings.append(
                    Finding(
                        RULE_COMPARISON,
                        path,
                        number,
                        f"'{char}' in code or machine text; write "
                        f"'{ascii_form}'",
                        "comparison_code",
                    ),
                )

    return findings


def check_tab_text(text: str, path: str) -> list[Finding]:
    """
    Report each line that holds a literal tab, outside Shell.

    'SOURCE.TEXT.TABS' allows no literal tab in maintained source. Shell is
    left to 'shell_source_form.py', which reports it under its own rule, so one
    tab yields one finding.

    Parameters
    ----------
    text : str
        Source to inspect without running it.
    path : str
        Repository-relative path of the file.

    Returns
    -------
    findings : list[Finding]
        A blocking finding for each line that holds a tab.
    """

    if path.endswith(".sh"):
        return []

    return [
        Finding(RULE_TABS, path, number, TAB_MESSAGE, "literal_tab")
        for number, line in enumerate(text.splitlines(), 1)
        if "\t" in line
    ]


def maintained_paths(root: Path) -> list[str]:
    """
    Return tracked and nonignored untracked maintained source paths.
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
            *PATTERNS,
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
    Check explicit paths, or every maintained source file.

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

        text = source.read_text(encoding="utf-8")
        findings.extend(check_comparison_text(text, path))
        findings.extend(check_tab_text(text, path))
        inspected += 1

    return inspected, findings


def main(argv: list[str] | None = None) -> int:
    """
    Report source-text findings.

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
