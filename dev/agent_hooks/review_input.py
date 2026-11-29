#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: review_input.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Print what the semantic review hook reviews for one Bash command.

Helper for the agent hook that 'semantic_review.md' instructs. The hook agent
passes three fields of its hook input as options: the transcript path, the tool
use ID, and the working directory. The helper reads the pending command from
the transcript by its ID, so the command text, which holds 'git commit', never
appears in the helper's own command line, where the hook's 'git commit' filter
would match it and start the hook again. It finds each 'git commit' in the
command and prints 'none' when no commit lands in a repository that the
'commit_gate' table of 'local.toml' lists, or when such a commit stages
nothing. An interactive session writes the pending tool use to its transcript
only after PreToolUse hooks run, so when the transcript lacks the command, the
helper takes the commit to run in each folder the agent passes with '--dir',
read from the command's 'cd' or 'git -C', or else in the working directory. A
failure, such as a Git call that fails or a module broken mid-edit, ends it
with a traceback, and the hook agent denies the commit, since the review did
not run. It decides whether a commit lands in a guarded repository with
'dev/agent_hooks/common.py', which imports only the standard library, and loads
the standards inventory only after that, so a module broken mid-edit fails only
a guarded commit, and an unguarded one still prints 'none'. Otherwise it prints
the staged diff, with each added and context line numbered as in the staged
file, and then the candidate rules: the owner rules whose classification is
'semantic-only' or 'advisory', from the standards that govern the staged files.
The rules come from the inventory that 'dev/audit/standards_registry.py' builds
from the standards; this module holds no rule of its own.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
from pathlib import Path, PurePosixPath

from dev.agent_hooks.common import (
    PROTOCOL_ROOT,
    find_repository,
    is_guarded,
    parse_commits,
    read_local_config,
)

CLASSIFICATIONS = ("semantic-only", "advisory")
HUNK = re.compile(
    r"^@@ -[0-9]+(?:,(?P<old>[0-9]+))? "
    r"\+(?P<start>[0-9]+)(?:,(?P<new>[0-9]+))? @@",
)

# The standards that govern a staged file, by suffix and by place. This routes
# files to documents, as the standards index's task router does; which rules
# apply comes from the documents themselves.
SOURCE_DOCUMENTS = ("source_layout.md", "help.md", "source_headers.md")
DOCUMENTS = {
    ".sh": ("shell.md", *SOURCE_DOCUMENTS),
    ".py": ("python.md", *SOURCE_DOCUMENTS),
    ".R": ("r.md", *SOURCE_DOCUMENTS),
    ".awk": ("awk.md", *SOURCE_DOCUMENTS),
    ".json": ("json.md",),
    ".md": ("markdown.md", "source_layout.md"),
}
PLACES = {"tests": ("testing.md",), "docs/standards": ("governance.md",)}


def select_documents(paths: list[str]) -> list[str]:
    """
    Return the standards documents that govern a set of staged paths.

    Parameters
    ----------
    paths : list[str]
        Staged paths relative to their repository root.

    Returns
    -------
    documents : list[str]
        Document names below 'docs/standards/', in first-seen order.
    """

    documents: list[str] = []

    for relative in paths:
        path = PurePosixPath(relative)
        found = list(DOCUMENTS.get(path.suffix, ()))

        for place, names in PLACES.items():
            if path.is_relative_to(place):
                found.extend(names)

        documents.extend(name for name in found if name not in documents)

    return documents


def number_diff(diff: str) -> str:
    """
    Return a unified diff with each new-side line numbered as in the new file.

    Parameters
    ----------
    diff : str
        Output of 'git diff'.

    Returns
    -------
    numbered : str
        The diff, with added and context lines led by their line number in the
        staged file and removed lines led by blanks.
    """

    rows: list[str] = []
    number = old_left = new_left = 0

    for line in diff.splitlines():
        if old_left or new_left:
            marker, text = line[:1], line[1:]

            if marker == "+":
                rows.append(f"{number:>6} +{text}")
                number += 1
                new_left -= 1
            elif marker == "-":
                rows.append(f"{'':>6} -{text}")
                old_left -= 1
            elif marker == "\\":
                rows.append(line)
            else:
                rows.append(f"{number:>6}  {text}")
                number += 1
                old_left -= 1
                new_left -= 1

            continue

        hunk = HUNK.match(line)

        if hunk is not None:
            number = int(hunk.group("start"))
            old_left = int(hunk.group("old") or 1)
            new_left = int(hunk.group("new") or 1)

        rows.append(line)

    return "\n".join(rows)


def find_heading_line(document: Path, section: str) -> int:
    """
    Return the one-based line of an owner section's heading, or 0.
    """

    heading = f"## {section}"

    for number, line in enumerate(
        document.read_text(encoding="utf-8").splitlines(),
        start=1,
    ):
        if line.rstrip() == heading:
            return number

    return 0


def list_candidate_rules(documents: list[str]) -> list[str]:
    """
    Return the candidate rules of some standards, one block of rows per rule.

    Parameters
    ----------
    documents : list[str]
        Document names below 'docs/standards/'.

    Returns
    -------
    rows : list[str]
        For each owner rule of those documents whose classification is
        'semantic-only' or 'advisory': its ID, classification, and owner
        heading as 'path:line', then its scope and semantic remainder.
    """

    # Imported here, once the commit's repository is known to be guarded, so a
    # checker or standard broken mid-edit cannot stop a commit in a repository
    # the hook does not guard.
    from dev.audit.standards_registry import list_owner_rules

    wanted = {f"docs/standards/{name}" for name in documents}
    rows: list[str] = []

    for owner in list_owner_rules(PROTOCOL_ROOT):
        document = str(owner["normative_document"])
        classification = str(owner["owner_classification"])

        if document not in wanted or classification not in CLASSIFICATIONS:
            continue

        line = find_heading_line(
            PROTOCOL_ROOT / document,
            str(owner["normative_section"]),
        )
        rows.extend(
            [
                f"{owner['rule_id']} ({classification}) {document}:{line}",
                f"  Scope: {owner['owner_scope']}",
                f"  Semantic remainder: {owner['semantic_remainder']}",
            ],
        )

    return rows


def read_staged_diff(root: Path) -> tuple[list[str], str]:
    """
    Return the staged paths that a commit adds or changes, and their diff.

    The paths are those that Git's '--diff-filter=ACMR' selects: added, copied,
    modified, or renamed. A failing Git call raises 'CalledProcessError', so a
    review that cannot read the staged state fails rather than passing.
    """

    command = ["git", "-C", str(root), "diff", "--cached", "--no-color"]
    command.extend(["--no-ext-diff", "--diff-filter=ACMR"])
    names = subprocess.run(
        [*command, "--name-only"],
        capture_output=True,
        text=True,
        check=True,
    )
    diff = subprocess.run(command, capture_output=True, text=True, check=True)
    paths = [line for line in names.stdout.splitlines() if line]

    return paths, diff.stdout


def find_command(transcript: Path, tool_use_id: str) -> str:
    """
    Return the Bash command of one tool use in a transcript, or an empty str.

    Parameters
    ----------
    transcript : Path
        Session transcript, one JSON record per line.
    tool_use_id : str
        ID of the pending tool use, which Claude Code has already written to
        the transcript when PreToolUse hooks run.

    Returns
    -------
    command : str
        The tool use's 'command' input, or an empty str when the transcript
        cannot be read or holds no such tool use.
    """

    try:
        lines = transcript.read_text(encoding="utf-8").splitlines()
    except OSError:
        return ""

    for line in lines:
        if tool_use_id not in line:
            continue

        try:
            record = json.loads(line)
        except ValueError:
            continue

        message = record.get("message") if isinstance(record, dict) else None
        content = message.get("content") if isinstance(message, dict) else None

        for item in content if isinstance(content, list) else []:
            if isinstance(item, dict) and item.get("id") == tool_use_id:
                return str((item.get("input") or {}).get("command", ""))

    return ""


def describe_review(
    command: str,
    cwd: str,
    config: dict[str, object],
) -> str:
    """
    Return what to review for one Bash command, or 'none'.

    Parameters
    ----------
    command : str
        The pending Bash command.
    cwd : str
        The session's working directory when the command was issued.
    config : dict[str, object]
        Private local configuration.

    Returns
    -------
    text : str
        'none', or the numbered staged diff of each guarded commit followed by
        the candidate rules for its files.
    """

    folders = [folder for folder, _ in parse_commits(command, cwd)]

    return describe_folders(folders, config)


def describe_folders(folders: list[Path], config: dict[str, object]) -> str:
    """
    Return what to review for commits in some folders, or 'none'.

    Parameters
    ----------
    folders : list[Path]
        The folder each commit runs in.
    config : dict[str, object]
        Private local configuration.

    Returns
    -------
    text : str
        'none', or the numbered staged diff of each guarded repository among
        the folders, followed by the candidate rules for its files.
    """

    blocks: list[str] = []
    paths: list[str] = []

    for folder in folders:
        repository = find_repository(folder)

        if repository is None:
            continue

        if not is_guarded(repository[1], config, "commit_gate"):
            continue

        staged, diff = read_staged_diff(repository[0])

        if not staged:
            continue

        paths.extend(staged)
        blocks.append(f"Staged diff in {repository[0]}:\n{number_diff(diff)}")

    if not blocks:
        return "none"

    documents = select_documents(paths)
    rules = list_candidate_rules(documents)
    header = "Candidate rules, from docs/standards/ " + ", ".join(documents)

    return "\n\n".join([*blocks, header + ":\n" + "\n".join(rules)])


def main(argv: list[str] | None = None) -> int:
    """
    Read one pending command and print what to review.

    The command comes from the transcript by its tool use ID. An interactive
    session writes the pending tool use to its transcript only after PreToolUse
    hooks run, so when the transcript lacks it, the commit is taken to run in
    each folder given with '--dir', which the hook agent reads from the
    command's 'cd' or 'git -C', relative to '--cwd', or in '--cwd' itself.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    status : int
        0 when the review input was printed; 1 when a '--dir' names no
        directory, as an unexpanded '${dir}' or a mistyped path does, since the
        commit's repository is then unknown. Any other failure ends in a
        traceback.
    """

    parser = argparse.ArgumentParser()
    parser.add_argument("--transcript_path", type=Path, required=True)
    parser.add_argument("--tool_use_id", required=True)
    parser.add_argument("--cwd", required=True)
    parser.add_argument("--dir", action="append", default=[])
    args = parser.parse_args(argv)
    command = find_command(args.transcript_path, args.tool_use_id)
    config = read_local_config()

    if command:
        print(describe_review(command, args.cwd, config))

        return 0

    folders = [
        (Path(args.cwd) / Path(name).expanduser()).resolve()
        for name in args.dir or ["."]
    ]
    missing = [
        name
        for name, folder in zip(args.dir, folders, strict=False)
        if not folder.is_dir()
    ]

    if missing:
        print(f"review failed: --dir '{missing[0]}' is not a directory")

        return 1

    print(describe_folders(folders, config))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
