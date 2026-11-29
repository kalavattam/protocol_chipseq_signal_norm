#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: hand_check_gate.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Block a commit until each staged file has hand-check rows for its rules.

PreToolUse hook for Bash. Some rules have no checker, so a person or agent
checks them by hand and records the result. A repository that adopts the gate
keeps two tracked files: 'dev/config/hand_check_rules.toml' names, for each
file suffix, the rule IDs checked by hand, and 'dev/config/hand_checks.csv'
holds one row per rule, file, and result, with the Git blob of the content the
row judged. For each 'git commit' in a command, the hook denies it unless every
staged file has, for every rule its suffix names, a row whose blob is the
staged blob and whose result is 'pass' or 'n/a'. A repository without the two
files has not adopted the gate, and the hook allows the commit.
"""

from __future__ import annotations

import csv
import subprocess
import tomllib
from pathlib import Path

from dev.agent_hooks.common import (
    deny,
    find_repository,
    parse_commits,
    read_input,
    staged_files,
)

RULES_FILE = Path("dev/config/hand_check_rules.toml")
TABLE_FILE = Path("dev/config/hand_checks.csv")
COLUMNS = ("path", "rule_id", "result", "blob", "checked_by", "date")
ACCEPTED = frozenset({"pass", "n/a"})
LIMIT = 20


def read_rules(root: Path) -> dict[str, list[str]] | None:
    """
    Return the hand-checked rule IDs by suffix, or None when not adopted.
    """

    try:
        data = tomllib.loads((root / RULES_FILE).read_text(encoding="utf-8"))
    except (OSError, tomllib.TOMLDecodeError):
        return None

    suffixes = data.get("suffix", {})

    return {
        str(suffix): [str(rule) for rule in table.get("rules", [])]
        for suffix, table in suffixes.items()
        if isinstance(table, dict)
    }


def read_table(root: Path) -> set[tuple[str, str, str]] | None:
    """
    Return the (path, rule, blob) keys of accepted rows, or None if absent.
    """

    try:
        with (root / TABLE_FILE).open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
    except OSError:
        return None

    return {
        (row["path"], row["rule_id"], row["blob"])
        for row in rows
        if row.get("result") in ACCEPTED
    }


def staged_blob(root: Path, relative: str) -> str:
    """
    Return the Git blob ID of one path's staged content.
    """

    result = subprocess.run(
        ["git", "-C", str(root), "rev-parse", f":{relative}"],
        capture_output=True,
        text=True,
    )

    return result.stdout.strip()


def missing_rows(root: Path) -> list[str] | None:
    """
    Return each staged file and rule that lacks an accepted current row.

    Parameters
    ----------
    root : Path
        Repository root.

    Returns
    -------
    missing : list[str] | None
        'path: rule' entries without a row for the staged blob, or None when
        the repository has not adopted the gate.
    """

    rules = read_rules(root)
    table = read_table(root)

    if rules is None or table is None:
        return None

    missing: list[str] = []

    for relative in staged_files(root):
        if Path(relative) in {RULES_FILE, TABLE_FILE}:
            continue

        blob = staged_blob(root, relative)

        missing.extend(
            f"{relative}: {rule}"
            for rule in rules.get(Path(relative).suffix, [])
            if (relative, rule, blob) not in table
        )

    return missing


def decide(data: dict[str, object]) -> str | None:
    """
    Return the reason to deny one Bash command, or None to allow it.
    """

    command = str((data.get("tool_input") or {}).get("command", ""))

    if "commit" not in command:
        return None

    missing: list[str] = []

    for folder, _ in parse_commits(command, str(data.get("cwd", ""))):
        repository = find_repository(folder)

        if repository is not None:
            missing.extend(missing_rows(repository[0]) or [])

    if not missing:
        return None

    return (
        "Record a hand check in "
        + str(TABLE_FILE)
        + " ('pass' or 'n/a', with the staged blob from 'git rev-parse "
        ":<path>') for each staged file and rule:\n"
        + "\n".join(missing[:LIMIT])
    )


def main() -> int:
    """
    Read the hook input and allow or deny the command.

    Returns
    -------
    status : int
        Always 0; a denial is printed as a PreToolUse decision.
    """

    reason = decide(read_input())

    return deny(reason) if reason else 0


if __name__ == "__main__":
    raise SystemExit(main())
