#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: read_gate.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Block an edit in a guarded repository until the session has read its rules.

PreToolUse hook for Edit, Write, and NotebookEdit. When the edited file lies in
a repository whose main checkout's name matches a glob in 'local.toml', the
hook reads the session transcript and denies the edit unless every file the
configuration names as required reading was opened with the Read tool. The
globs and the paths are private, so they live only in the ignored local file;
without it the hook allows every edit.
"""

from __future__ import annotations

import fnmatch
import json
from pathlib import Path

from dev.agent_hooks.common import (
    deny,
    find_repository,
    read_input,
    read_local_config,
)

EDIT_TOOLS = frozenset({"Edit", "Write", "NotebookEdit", "MultiEdit"})


def read_paths(transcript: Path) -> set[str]:
    """
    Return every file path the Read tool opened in one session transcript.

    Parameters
    ----------
    transcript : Path
        Session transcript in JSON Lines.

    Returns
    -------
    paths : set[str]
        Resolved paths passed to the Read tool.
    """

    paths: set[str] = set()

    try:
        lines = transcript.read_text(encoding="utf-8").splitlines()
    except OSError:
        return paths

    for line in lines:
        try:
            entry = json.loads(line)
        except ValueError:
            continue

        content = (entry.get("message") or {}).get("content")

        if not isinstance(content, list):
            continue

        for block in content:
            if (
                isinstance(block, dict)
                and block.get("type") == "tool_use"
                and block.get("name") == "Read"
            ):
                target = (block.get("input") or {}).get("file_path", "")
                paths.add(str(Path(target).expanduser().resolve()))

    return paths


def decide(data: dict[str, object], config: dict[str, object]) -> str | None:
    """
    Return the reason to deny one tool call, or None to allow it.

    Parameters
    ----------
    data : dict[str, object]
        Hook input.
    config : dict[str, object]
        Private local configuration.

    Returns
    -------
    reason : str | None
        Why the edit is denied, or None.
    """

    gate = config.get("read_gate")

    if data.get("tool_name") not in EDIT_TOOLS or not isinstance(gate, dict):
        return None

    file_path = str((data.get("tool_input") or {}).get("file_path", ""))
    repository = find_repository(Path(file_path)) if file_path else None

    if repository is None:
        return None

    name = repository[1]
    globs = [str(item) for item in gate.get("repositories", [])]

    if not any(fnmatch.fnmatch(name, pattern) for pattern in globs):
        return None

    required = [
        str(Path(str(item)).expanduser().resolve())
        for item in gate.get("required_reading", [])
    ]
    seen = read_paths(Path(str(data.get("transcript_path", ""))))
    missing = [path for path in required if path not in seen]

    if not missing:
        return None

    return (
        f"Read the required standards before editing in '{name}': open "
        + ", ".join(missing)
        + " with the Read tool, then retry."
    )


def main() -> int:
    """
    Read the hook input and allow or deny the edit.

    Returns
    -------
    status : int
        Always 0; a denial is printed as a PreToolUse decision.
    """

    reason = decide(read_input(), read_local_config())

    return deny(reason) if reason else 0


if __name__ == "__main__":
    raise SystemExit(main())
