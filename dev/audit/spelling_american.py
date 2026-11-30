#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: spelling_american.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Report British spellings in maintained source and Markdown for review.

'SOURCE.SPELLING.AMERICAN' asks for American spelling in natural-language text
and in the names of new and changed identifiers. This checker reads each whole
word, the segments of a 'snake_case' name included, against an explicit list of
British spellings and their American forms in
'dev/config/british_spellings.toml'. A list, not a suffix rule, is what keeps
'otherwise', 'exercise', and 'analyses' from being reported. Every finding is
advisory: a protected interface spelling, a quotation, or a proper noun is a
reader's call.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import re
import subprocess
import tomllib
from pathlib import Path

RULE_ID = "SOURCE.SPELLING.AMERICAN"
FACET = "british_spelling"
PATTERNS = ("*.py", "*.sh", "*.awk", "*.R", "*.md")
WORD = re.compile(r"[A-Za-z]+")

CONFIG = (
    Path(__file__).resolve().parents[2]
    / "dev"
    / "config"
    / "british_spellings.toml"
)
ISE_SUFFIXES = ("e", "ed", "es", "ing", "er", "ers", "ation", "ations")


def build_spellings(config: Path = CONFIG) -> dict[str, str]:
    """
    Return every listed British spelling with its American form.

    The configuration lists whole words, and '-ise' stems whose verb, past,
    third-person, gerund, agent, and '-isation' forms each map to '-ize'.
    """

    data = tomllib.loads(config.read_text(encoding="utf-8"))
    spellings = dict(data["words"])

    for stem in data["ise"]["stems"]:
        for suffix in ISE_SUFFIXES:
            spellings[f"{stem}s{suffix}"] = f"{stem}z{suffix}"

    return spellings


SPELLINGS = build_spellings()


@dataclasses.dataclass(frozen=True)
class Finding:
    """
    Represent one British spelling found on one line.
    """

    rule_id: str
    path: str
    line: int
    message: str
    facet: str = FACET

    @property
    def blocking(self) -> bool:
        """
        Report that a spelling finding never blocks.
        """

        return False


def check_text(text: str, path: str = "<memory>") -> list[Finding]:
    """
    Report each listed British spelling, once per word and line.

    Parameters
    ----------
    text : str
        Source or Markdown text to read.
    path : str
        Repository-relative path for findings.

    Returns
    -------
    findings : list[Finding]
        Advisory findings naming the word and its American form.
    """

    findings: list[Finding] = []

    for index, line in enumerate(text.splitlines(), 1):
        seen: set[str] = set()

        for match in WORD.finditer(line):
            word = match.group().lower()
            american = SPELLINGS.get(word)

            if american is None or word in seen:
                continue

            seen.add(word)
            findings.append(
                Finding(
                    RULE_ID,
                    path,
                    index,
                    f"British spelling '{match.group()}'; American is "
                    f"'{american}'",
                ),
            )

    return findings


def maintained_paths(root: Path) -> list[str]:
    """
    Return tracked and nonignored untracked maintained paths in scope.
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
    Check explicit paths, or every maintained path in scope.

    Parameters
    ----------
    root : Path
        Repository root.
    paths : list[str] | None
        Explicit repository-relative paths, or None to discover them.

    Returns
    -------
    inspected, findings : tuple[int, list[Finding]]
        Number of files read and their findings.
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
    Report British spellings; the status is always zero.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    status : int
        Zero, since every finding is advisory.
    """

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--json", action="store_true")
    parser.add_argument(
        "--counts",
        action="store_true",
        help=(
            "Print the inspected-file count and the finding count as "
            "'|'-separated lines instead of the findings."
        ),
    )
    parser.add_argument("paths", nargs="*")
    args = parser.parse_args(argv)

    root = args.root.resolve()

    inspected, findings = scan(root, args.paths or None)

    if args.counts:
        print(f"inspected|{inspected}")

        if findings:
            print(f"advisory|{RULE_ID}|{FACET}|{len(findings)}")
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

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
