#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: awk_source_form.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Check the structural form of maintained AWK files and their Shell callers.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import re
import subprocess
from pathlib import Path

from dev.audit.shell_source_form import (
    HEREDOC,
    find_comment_start,
    is_within_arithmetic,
    read_heredoc_delimiter,
)

RULE_FILE = "AWK.FILE.FORM"

# Every facet blocks once maintained source reports none of it. Moving a facet
# out of this set, or adding one that starts advisory, is a governed change
# that the owner section records.
BLOCKING_FACETS = frozenset(
    {
        "shebang",
        "header",
        "caller",
    },
)

CODING_ROW = "# -*- coding: utf-8 -*-"
LICENSE_ROW = "# Distributed under the MIT license."
SHELL_ROOTS = ("bin/", "lib/bash/", "install/scripts/", "tests/")

# A call is 'awk' as a command word, with any options before '-f'. 'gawk -f' is
# not a call.
AWK_FILE_CALL = re.compile(
    r"(?:^|[\s;|&(`])awk(?:\s+-[^\s]+(?:\s+[^\s-][^\s]*)?)*?\s+-f\b",
)


@dataclasses.dataclass(frozen=True)
class Finding:
    """
    Represent one AWK source-form finding.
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


def _header_end(lines: list[str]) -> int:
    """
    Return the index of the first line after the opening comment block.
    """

    index = 0

    while index < len(lines) and lines[index].startswith("#"):
        index += 1

    return index


def _check_header(lines: list[str], path: str) -> list[Finding]:
    """
    Check the shebang and the source-header rows of one AWK file.

    An '.awk' file is never executed, so it has no shebang, and it carries the
    'SOURCE.HEADER.STRUCTURE' rows as '#' comments: the coding row first, the
    exact 'Script:' basename, the copyright and email rows, the license row
    last, and two blank lines before the body.

    Parameters
    ----------
    lines : list[str]
        Physical source lines of the file.
    path : str
        Repository-relative path, whose basename the 'Script:' row names.

    Returns
    -------
    findings : list[Finding]
        'AWK.FILE.FORM' shebang and header findings.
    """

    findings: list[Finding] = []

    if lines and lines[0].startswith("#!"):
        findings.append(
            Finding(
                RULE_FILE,
                path,
                1,
                "an .awk file is never executed and has no shebang",
                "shebang",
            ),
        )

    start = 1 if lines and lines[0].startswith("#!") else 0
    end = _header_end(lines[start:]) + start
    header = lines[start:end]
    basename = Path(path).name
    required = (
        (CODING_ROW, "the coding row"),
        (f"# Script: {basename}", f"the row '# Script: {basename}'"),
        ("# Copyright ", "the copyright row"),
        ("# Email: ", "the email row"),
        (LICENSE_ROW, "the license row"),
    )

    for prefix, label in required:
        if not any(row.startswith(prefix) for row in header):
            findings.append(
                Finding(
                    RULE_FILE,
                    path,
                    start + 1,
                    f"source header lacks {label}",
                    "header",
                ),
            )

    if header and (not header[0] == CODING_ROW or header[-1] != LICENSE_ROW):
        findings.append(
            Finding(
                RULE_FILE,
                path,
                start + 1,
                "source header must open with the coding row and close with "
                "the license row",
                "header",
            ),
        )

    blank_rows = 0

    while end + blank_rows < len(lines) and not lines[end + blank_rows]:
        blank_rows += 1

    if header and blank_rows != 2:
        findings.append(
            Finding(
                RULE_FILE,
                path,
                end + 1,
                "two blank lines must follow the source header",
                "header",
            ),
        )

    return findings


def check_awk_text(text: str, path: str) -> list[Finding]:
    """
    Check one AWK file's shebang and source header.

    Parameters
    ----------
    text : str
        AWK source to inspect without running it.
    path : str
        Repository-relative path of the file.

    Returns
    -------
    findings : list[Finding]
        'AWK.FILE.FORM' findings.
    """

    return _check_header(text.splitlines(), path)


def check_caller_text(text: str, path: str) -> list[Finding]:
    """
    Report Shell lines that run an AWK file with 'awk -f'.

    A caller runs an '.awk' file with 'gawk -f', so a missing 'gawk' fails
    loudly. Heredoc bodies are skipped, with heredocs recognized as the Shell
    checker recognizes them, so an arithmetic shift does not open one. The code
    of each line ends where an unquoted, word-starting '#' begins a comment. A
    call inside a quoted command string is still reported, since the string
    runs it.

    Parameters
    ----------
    text : str
        Shell source to inspect.
    path : str
        Repository-relative path of the file.

    Returns
    -------
    findings : list[Finding]
        'AWK.FILE.FORM' caller findings.
    """

    findings: list[Finding] = []
    delimiter: str | None = None

    for number, line in enumerate(text.splitlines(), 1):
        if delimiter is not None:
            if line.strip() == delimiter:
                delimiter = None

            continue

        heredoc = HEREDOC.search(line)

        if heredoc is not None and not is_within_arithmetic(
            line,
            heredoc.start("operator"),
        ):
            delimiter = read_heredoc_delimiter(heredoc)

        start = find_comment_start(line)
        code = line if start is None else line[:start]

        if not AWK_FILE_CALL.search(code):
            continue

        findings.append(
            Finding(
                RULE_FILE,
                path,
                number,
                "run an .awk file with 'gawk -f', not 'awk -f'",
                "caller",
            ),
        )

    return findings


def _git_paths(root: Path, pattern: str) -> list[str]:
    """
    Return tracked and nonignored untracked paths matching one pattern.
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
            pattern,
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
    Check explicit paths, or every maintained AWK file and Shell caller.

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

    if paths is None:
        awk_paths = _git_paths(root, "*.awk")
        shell_paths = [
            path
            for path in _git_paths(root, "*.sh")
            if path.startswith(SHELL_ROOTS)
        ]
        paths = awk_paths + shell_paths

    findings: list[Finding] = []
    inspected = 0

    for path in sorted(set(paths)):
        source = root / path

        if not source.is_file():
            continue

        text = source.read_text(encoding="utf-8")

        if path.endswith(".awk"):
            findings.extend(check_awk_text(text, path))
        else:
            findings.extend(check_caller_text(text, path))

        inspected += 1

    return inspected, findings


def main(argv: list[str] | None = None) -> int:
    """
    Report AWK file-form and caller findings.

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
