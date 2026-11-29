#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: commit_message.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Check commit messages against the commit rules of 'commits_and_issues.md'.

The checker reads one message file, as the 'commit-msg' hook passes it, or
every commit message in a revision range, as the history contract does. It
checks the subject form and length ('COMMIT.SUBJECT'), body layout and length
('COMMIT.BODY'), the trailer set and attribution form ('COMMIT.TRAILERS'), and
plain ASCII ('COMMIT.ASCII'). Whether the subject is imperative and whether the
body says what changed and why stay with review.
"""

from __future__ import annotations

import argparse
import dataclasses
import re
import subprocess
import sys
from pathlib import Path

SUBJECT_LIMIT = 72
PARAGRAPH_LIMIT = 3
WORD_LIMIT = 150
SCISSORS = re.compile(r"^# -+ >8 -+$")
SUBJECT = re.compile(
    r"^(?P<type>[a-z][a-z0-9]*)(?:\((?P<scope>[^()\s]+)\))?(?P<bang>!)?: "
    r"(?P<description>\S.*)$",
)
TRAILER_LIKE = re.compile(r"^(?P<key>[A-Za-z][A-Za-z-]*): \S")

# Keys Git and its users write as trailers. A block of 'Key: value' lines is a
# trailer block only when one of its keys is here, as Git requires a known key
# before it reads a final paragraph as trailers; any other 'Word: ' line, such
# as 'Note: ...', is prose. Keys outside the fixed set are listed so that they
# are rejected as trailers rather than read as prose.
TRAILER_KEYS = frozenset(
    {
        "acked-by",
        "assisted-by",
        "cc",
        "change-id",
        "claude-session",
        "closes",
        "co-authored-by",
        "fixes",
        "helped-by",
        "refs",
        "reported-by",
        "reviewed-by",
        "see-also",
        "signed-off-by",
        "suggested-by",
        "tested-by",
    },
)
TRAILERS = (
    re.compile(r"^Refs: #[0-9]+$"),
    re.compile(r"^Closes: #[0-9]+$"),
    re.compile(
        r"^Co-authored-by: [A-Z][A-Za-z ]+ \([a-z0-9][a-z0-9.-]*\) "
        r"<[^<>@\s]+@[^<>\s]+>$",
    ),
)

# A person may be credited as 'Co-authored-by: Name <email>'. A co-author
# line that names a model or an AI tool, or gives an agent email, must take
# the agent form above instead (ruled 2026-11-29).
PERSON_COAUTHOR = re.compile(
    r"^Co-authored-by: [^<>()\s][^<>()]*[^<>()\s] <[^<>@\s]+@[^<>\s]+>$",
)
AGENT_MARK = re.compile(
    r"(?i)\b(?:claude|codex|chatgpt|gpt|copilot|gemini|opus|sonnet|haiku)\b"
    r"|@(?:anthropic|openai)\.com>",
)


@dataclasses.dataclass(frozen=True)
class Finding:
    """
    Represent one commit-message finding.
    """

    rule_id: str
    line: int
    message: str


def strip_comments(text: str) -> str:
    """
    Remove what Git's default cleanup removes from an edited message.

    Git leaves its comment block in the file that 'commit-msg' reads when the
    message comes from an editor, and strips it afterward. Lines that begin
    with '#', and everything from the scissors line down, are removed here the
    same way. A message given with '-m' keeps its '#' lines in the commit, so
    the history check reads commits without this step.

    Parameters
    ----------
    text : str
        Message text as the hook receives it.

    Returns
    -------
    text : str
        Message text without comment lines.
    """

    kept: list[str] = []

    for line in text.splitlines():
        if SCISSORS.match(line):
            break

        if not line.startswith("#"):
            kept.append(line)

    return "\n".join(kept)


def _blocks(lines: list[str]) -> tuple[list[list[int]], list[int]]:
    """
    Split body line indexes into nonempty blocks and runs of empty lines.
    """

    blocks: list[list[int]] = []
    gaps: list[int] = []
    current: list[int] = []
    empty = 0

    for index, line in enumerate(lines):
        if line:
            if current or not blocks:
                current.append(index)
            else:
                current = [index]

            if empty and blocks and current == [index]:
                gaps.append(empty)

            empty = 0
        elif current:
            blocks.append(current)
            current = []
            empty = 1
        else:
            empty += 1

    if current:
        blocks.append(current)

    return blocks, gaps


def _is_trailer(line: str) -> bool:
    """
    Report whether one line is a 'Key: value' line with a known trailer key.
    """

    match = TRAILER_LIKE.match(line)

    return match is not None and match.group("key").lower() in TRAILER_KEYS


def _is_trailer_block(lines: list[str], block: list[int]) -> bool:
    """
    Report whether a block is trailers: all 'Key: value', one key known.
    """

    rows = [lines[index + 1] for index in block]

    return all(TRAILER_LIKE.match(row) for row in rows) and any(
        _is_trailer(row) for row in rows
    )


def check_message(text: str) -> list[Finding]:
    """
    Check one commit message.

    Parameters
    ----------
    text : str
        Message text after any comment cleanup.

    Returns
    -------
    findings : list[Finding]
        Commit-rule findings, each with its one-based message line.
    """

    lines = [line.rstrip() for line in text.strip("\n").split("\n")]
    findings: list[Finding] = []

    for number, line in enumerate(lines, 1):
        if any(ord(char) > 127 for char in line):
            findings.append(
                Finding(
                    "COMMIT.ASCII",
                    number,
                    "commit messages are plain ASCII; mark code with straight "
                    "single quotes",
                ),
            )

    subject = lines[0] if lines else ""
    form = SUBJECT.match(subject)

    if form is None:
        findings.append(
            Finding(
                "COMMIT.SUBJECT",
                1,
                "subject must take the form 'type(scope): description'",
            ),
        )

    if len(subject) > SUBJECT_LIMIT:
        findings.append(
            Finding(
                "COMMIT.SUBJECT",
                1,
                f"subject is {len(subject)} characters; the limit is "
                f"{SUBJECT_LIMIT}",
            ),
        )

    if len(lines) == 1:
        return findings

    if lines[1]:
        findings.append(
            Finding(
                "COMMIT.BODY",
                2,
                "one empty line must separate the subject from the body",
            ),
        )

    blocks, gaps = _blocks(lines[1:])
    trailer_block: list[int] = []

    if blocks and _is_trailer_block(lines, blocks[-1]):
        trailer_block = blocks.pop()

    # A trailer-only block before the last one splits the trailers, which sit
    # together; it is not a paragraph.
    while trailer_block and blocks and _is_trailer_block(lines, blocks[-1]):
        split = blocks.pop()
        findings.append(
            Finding(
                "COMMIT.BODY",
                split[-1] + 3,
                "trailers sit together, one per line, with no empty line "
                "between them",
            ),
        )
        trailer_block = split + trailer_block

    for gap in gaps:
        if gap > 1:
            findings.append(
                Finding(
                    "COMMIT.BODY",
                    1,
                    "paragraphs and trailers are separated by exactly one "
                    "empty line",
                ),
            )

    for block in blocks:
        trailer_rows = [
            index for index in block if _is_trailer(lines[index + 1])
        ]

        if (
            trailer_rows
            and block[-1] == trailer_rows[-1]
            and block is blocks[-1]
        ):
            findings.append(
                Finding(
                    "COMMIT.BODY",
                    trailer_rows[0] + 2,
                    "trailers are separated from the last paragraph by one "
                    "empty line",
                ),
            )
        elif len(block) > 1:
            findings.append(
                Finding(
                    "COMMIT.BODY",
                    block[1] + 2,
                    "a paragraph is one line; separate paragraphs with one "
                    "empty line",
                ),
            )

    breaking = form is not None and form.group("bang") is not None
    allowed = PARAGRAPH_LIMIT + (1 if breaking else 0)

    if len(blocks) > allowed:
        findings.append(
            Finding(
                "COMMIT.BODY",
                blocks[allowed][0] + 2,
                f"body has {len(blocks)} paragraphs; the limit is "
                f"{PARAGRAPH_LIMIT}, and a breaking change may add one",
            ),
        )

    counted = blocks[:PARAGRAPH_LIMIT]
    words = sum(
        len(lines[index + 1].split()) for block in counted for index in block
    )

    if words > WORD_LIMIT:
        findings.append(
            Finding(
                "COMMIT.BODY",
                2,
                f"body has {words} words; the limit is {WORD_LIMIT}",
            ),
        )

    for index in trailer_block:
        line = lines[index + 1]
        person = PERSON_COAUTHOR.match(line) and not AGENT_MARK.search(line)

        if not person and not any(pattern.match(line) for pattern in TRAILERS):
            findings.append(
                Finding(
                    "COMMIT.TRAILERS",
                    index + 2,
                    f"trailer '{line[:60]}' is not 'Refs: #N', 'Closes: #N', "
                    "or 'Co-authored-by: <Product> (<model id>) <email>'",
                ),
            )

    return findings


def range_messages(root: Path, revisions: str) -> list[tuple[str, str]]:
    """
    Return the hash and message of every commit in a revision range.

    Parameters
    ----------
    root : Path
        Repository root.
    revisions : str
        A revision range that 'git log' accepts, such as 'START..HEAD'.

    Returns
    -------
    messages : list[tuple[str, str]]
        Abbreviated hash and full message of each commit, oldest first.
    """

    result = subprocess.run(
        ["git", "log", "--reverse", "--format=%h%x00%B%x00", revisions],
        cwd=root,
        check=True,
        capture_output=True,
        text=True,
    )
    fields = result.stdout.split("\0")

    return [
        (fields[index].strip(), fields[index + 1])
        for index in range(0, len(fields) - 1, 2)
    ]


def main(argv: list[str] | None = None) -> int:
    """
    Check one message file or every commit in a range.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    status : int
        Zero when every checked message passes and one otherwise.
    """

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--file",
        type=Path,
        help=(
            "Check the message in this file, as the 'commit-msg' hook passes "
            "it, after removing Git's comment lines."
        ),
    )
    source.add_argument(
        "--range",
        dest="revisions",
        help="Check the message of every commit in this revision range.",
    )
    args = parser.parse_args(argv)

    if args.file is not None:
        text = strip_comments(args.file.read_text(encoding="utf-8"))
        messages = [("message", text)]
    else:
        messages = range_messages(args.root.resolve(), args.revisions)

    failed = 0

    for label, text in messages:
        findings = check_message(text)

        if findings:
            failed += 1

        for finding in findings:
            print(
                f"{finding.rule_id}: {label}:{finding.line}: "
                f"{finding.message}",
                file=sys.stderr,
            )

    if args.revisions is not None:
        print(f"inspected|{len(messages)}")
        print(f"failed|{failed}")

    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
