#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: commit_gate.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Block a commit whose staged files or message fail the repository checkers.

PreToolUse hook for Bash. For each 'git commit' in a command, it runs the
checkers that match each staged file's suffix and denies the command when any
reports a blocking finding, and it runs the commit-message checker on each
message it can read from '-m' or '-F'. The checkers read the working tree, so a
file staged and then edited again is judged as edited.

It enforces only in a repository whose main checkout's name matches a glob in
the 'commit_gate' table of 'local.toml', and passes every other repository
through; without that file or with an empty list it enforces nowhere.
"""

from __future__ import annotations

from dev.agent_hooks.common import (
    deny,
    find_repository,
    is_guarded,
    parse_commits,
    read_input,
    read_local_config,
    run_checkers,
    staged_files,
)
from dev.audit.commit_message import check_message

LIMIT = 20


def decide(data: dict[str, object], config: dict[str, object]) -> str | None:
    """
    Return the reason to deny one Bash command, or None to allow it.

    Parameters
    ----------
    data : dict[str, object]
        Hook input.
    config : dict[str, object]
        Private local configuration.

    Returns
    -------
    reason : str | None
        The blocking findings and message findings, or None.
    """

    command = str((data.get("tool_input") or {}).get("command", ""))

    if "commit" not in command:
        return None

    problems: list[str] = []

    for folder, messages in parse_commits(command, str(data.get("cwd", ""))):
        repository = find_repository(folder)

        if repository is None:
            continue

        if not is_guarded(repository[1], config, "commit_gate"):
            continue

        root = repository[0]

        for relative in staged_files(root):
            findings, blocking = run_checkers(root, relative)

            if blocking:
                problems.extend(
                    f"{relative}:{item['line']}: {item['rule']}: "
                    f"{item['message']}"
                    for item in findings
                )

        for text in messages:
            problems.extend(
                f"message:{item.line}: {item.rule_id}: {item.message}"
                for item in check_message(text)
            )

    if not problems:
        return None

    return "The commit fails the repository checkers:\n" + "\n".join(
        problems[:LIMIT],
    )


def main() -> int:
    """
    Read the hook input and allow or deny the command.

    Returns
    -------
    status : int
        Always 0; a denial is printed as a PreToolUse decision.
    """

    reason = decide(read_input(), read_local_config())

    return deny(reason) if reason else 0


if __name__ == "__main__":
    raise SystemExit(main())
