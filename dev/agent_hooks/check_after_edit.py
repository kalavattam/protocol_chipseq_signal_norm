#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: check_after_edit.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Show the repository checkers' findings on the lines an edit wrote.

PostToolUse hook for Edit, Write, and NotebookEdit. It runs the checkers that
match the edited file's suffix and feeds back the findings on the lines the
edit wrote: every line for a Write, and the lines that hold an Edit's new text.
Findings on untouched lines are left out, so unmigrated neighbors stay quiet.
The hook cannot undo an edit; it only reports.
"""

from __future__ import annotations

from pathlib import Path

from dev.agent_hooks.common import (
    add_context,
    find_repository,
    read_input,
    run_checkers,
)

LIMIT = 30


def edited_lines(text: str, new_text: str | None) -> set[int] | None:
    """
    Return the one-based lines an edit wrote, or None for the whole file.

    The new text is located at its first occurrence, so text that also stands
    earlier in the file, or an Edit with 'replace_all', maps to the first place
    it occurs. A MultiEdit carries no single new text and is read as a
    whole-file write.

    Parameters
    ----------
    text : str
        File contents after the edit.
    new_text : str | None
        The Edit tool's new text, or None for a Write.

    Returns
    -------
    lines : set[int] | None
        Lines holding the new text, or None when every line is new.
    """

    if new_text is None:
        return None

    start = text.find(new_text)

    if start < 0 or not new_text:
        return set()

    first = text.count("\n", 0, start) + 1

    return set(range(first, first + new_text.count("\n") + 1))


def report(data: dict[str, object]) -> str | None:
    """
    Return the findings to show for one edit, or None.

    Parameters
    ----------
    data : dict[str, object]
        Hook input.

    Returns
    -------
    text : str | None
        Findings on the edited lines, or None when there are none.
    """

    tool_input = data.get("tool_input") or {}
    file_path = Path(str(tool_input.get("file_path", "")))
    repository = find_repository(file_path) if file_path.name else None

    if repository is None or not file_path.is_file():
        return None

    root = repository[0]
    relative = str(file_path.resolve().relative_to(root.resolve()))

    findings, _ = run_checkers(root, relative)

    new_text = tool_input.get("new_string")
    lines = edited_lines(
        file_path.read_text(encoding="utf-8"),
        None if new_text is None else str(new_text),
    )
    kept = [
        item
        for item in findings
        if lines is None or int(item["line"]) in lines
    ]

    if not kept:
        return None

    rows = [
        f"{item['rule']} line {item['line']}: {item['message']}"
        for item in kept[:LIMIT]
    ]

    return (
        f"Repository checkers report {len(kept)} finding(s) on the lines just "
        f"written in {relative}; fix them before handing over:\n"
        + "\n".join(rows)
    )


def main() -> int:
    """
    Read the hook input and report findings on the edited lines.

    Returns
    -------
    status : int
        Always 0; findings are printed as additional context.
    """

    data = read_input()
    text = report(data)

    if text is None:
        return 0

    return add_context("PostToolUse", text)


if __name__ == "__main__":
    raise SystemExit(main())
