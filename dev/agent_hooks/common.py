#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: common.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Share hook input, repository discovery, and checker calls among agent hooks.

An agent hook holds no rule of its own. It finds the repository a tool call
touches, runs this repository's checkers on the files involved, and reports
what they say. Private values, such as which repositories a hook guards and
which file an agent must read first, come from 'dev/agent_hooks/local.toml',
which Git ignores; 'local.example.toml' shows its form.

Claude Code runs each hook as a module from the protocol checkout, as in
'PYTHONPATH=<protocol checkout> python -B -P -m dev.agent_hooks.read_gate', so
the hooks import the checkers without changing 'sys.path'. The '-P' keeps the
session's working directory off the import path, where another 'dev' package
would shadow this one, and '-B' keeps them from writing bytecode into the
checkout.
"""

from __future__ import annotations

import fnmatch
import json
import re
import subprocess
import sys
import tomllib
from pathlib import Path
from typing import Any

PROTOCOL_ROOT = Path(__file__).resolve().parents[2]
LOCAL_CONFIG = PROTOCOL_ROOT / "dev" / "agent_hooks" / "local.toml"
FINDING = re.compile(
    r"^(?P<rule>[A-Z][A-Z0-9_]*(?:\.[A-Z0-9_]+)+): (?P<path>[^:]+):"
    r"(?P<line>[0-9]+)(?::[0-9]+)?: (?P<message>.*)$",
)

# Each checker that reads one file, by suffix. A checker reports one finding
# per line as 'RULE: path:line: message'. Its exit status means a blocking
# finding only under the options given here: 'markdown_policy' fails on
# deterministic findings, 'python_source_policy' on deterministic findings, and
# the awk, source-text, and R checkers on blocking facets. 'shell_source_form'
# exits 1 on any finding, so its blocking status comes from a second run with
# '--counts', which exits 1 only on a blocking facet.
CHECKERS = {
    ".md": (("dev.audit.markdown_policy", ("--fail-on", "deterministic")),),
    ".sh": (
        ("dev.audit.shell_source_form", ("--counts",)),
        ("dev.audit.awk_source_form", ()),
        ("dev.audit.source_text", ()),
    ),
    ".py": (
        ("dev.audit.python_source_policy", ()),
        ("dev.audit.source_text", ()),
    ),
    ".awk": (
        ("dev.audit.awk_source_form", ()),
        ("dev.audit.source_text", ()),
    ),
    ".R": (
        ("dev.audit.r_source_form", ()),
        ("dev.audit.source_text", ()),
    ),
    ".toml": (("dev.audit.source_text", ()),),
    ".json": (("dev.audit.source_text", ()),),
}


def read_input() -> dict[str, Any]:
    """
    Return the hook input that Claude Code writes to stdin, or an empty dict.
    """

    try:
        data = json.load(sys.stdin)
    except ValueError:
        return {}

    return data if isinstance(data, dict) else {}


def read_local_config(path: Path = LOCAL_CONFIG) -> dict[str, Any]:
    """
    Return the private local configuration, or an empty dict when absent.

    Parameters
    ----------
    path : Path
        Configuration file; Git ignores the default one.

    Returns
    -------
    config : dict[str, Any]
        Parsed TOML tables.
    """

    try:
        return tomllib.loads(path.read_text(encoding="utf-8"))
    except (OSError, tomllib.TOMLDecodeError):
        return {}


def is_guarded(name: str, config: dict[str, Any], hook: str) -> bool:
    """
    Return whether a hook's table in the local configuration lists a checkout.

    Parameters
    ----------
    name : str
        Name of the repository's main checkout, as 'find_repository' gives it.
    config : dict[str, Any]
        Private local configuration.
    hook : str
        Name of the hook's table, such as 'read_gate' or 'commit_gate'.

    Returns
    -------
    guarded : bool
        True when a glob in the table's 'repositories' matches the name; False
        without the table or with an empty list.
    """

    table = config.get(hook)

    if not isinstance(table, dict):
        return False

    globs = [str(item) for item in table.get("repositories", [])]

    return any(fnmatch.fnmatch(name, pattern) for pattern in globs)


def find_repository(path: Path) -> tuple[Path, str] | None:
    """
    Return the work-tree root holding a path and the main checkout's name.

    A worktree shares its main checkout's Git directory, so its name is the
    name of the directory that holds that shared '.git'.

    Parameters
    ----------
    path : Path
        A file or directory, which need not exist yet.

    Returns
    -------
    repository : tuple[Path, str] | None
        The work-tree root and the main checkout's directory name, or None
        outside any repository.
    """

    folder = path if path.is_dir() else path.parent

    while not folder.exists() and folder != folder.parent:
        folder = folder.parent

    top = subprocess.run(
        ["git", "-C", str(folder), "rev-parse", "--show-toplevel"],
        capture_output=True,
        text=True,
    )
    common = subprocess.run(
        ["git", "-C", str(folder), "rev-parse", "--git-common-dir"],
        capture_output=True,
        text=True,
    )

    if top.returncode != 0 or common.returncode != 0:
        return None

    root = Path(top.stdout.strip())
    common_dir = Path(common.stdout.strip())

    if not common_dir.is_absolute():
        common_dir = (folder / common_dir).resolve()

    return root, common_dir.parent.name


def _run_checker(
    module: str,
    root: Path,
    options: tuple[str, ...],
    relative: str,
) -> subprocess.CompletedProcess[str]:
    """
    Run one checker module on one file of a repository.

    '-B' keeps the checker from writing bytecode into the checkout, since a
    child process does not inherit the hook's own '-B'.
    """

    return subprocess.run(
        [
            sys.executable,
            "-B",
            "-m",
            module,
            "--root",
            str(root),
            *options,
            relative,
        ],
        cwd=PROTOCOL_ROOT,
        capture_output=True,
        text=True,
    )


def run_checkers(
    root: Path,
    relative: str,
) -> tuple[list[dict[str, str]], bool]:
    """
    Run this repository's checkers on one file of a repository.

    Parameters
    ----------
    root : Path
        Root of the repository that holds the file.
    relative : str
        Path of the file relative to that root.

    Returns
    -------
    findings, blocking : tuple[list[dict[str, str]], bool]
        Each finding's rule, line, and message, and whether any checker
        reported a blocking finding.
    """

    findings: list[dict[str, str]] = []
    blocking = False

    for module, options in CHECKERS.get(Path(relative).suffix, ()):
        counts = "--counts" in options
        status_options = options
        report_options = tuple(item for item in options if item != "--counts")

        result = _run_checker(module, root, report_options, relative)

        if counts:
            status = _run_checker(module, root, status_options, relative)
            blocking = blocking or status.returncode == 1
        else:
            blocking = blocking or result.returncode == 1

        for line in result.stdout.splitlines():
            match = FINDING.match(line)

            if match is not None:
                findings.append(match.groupdict())

    return findings, blocking


def deny(reason: str) -> int:
    """
    Print a PreToolUse decision that blocks the tool call, and return 0.
    """

    print(
        json.dumps(
            {
                "hookSpecificOutput": {
                    "hookEventName": "PreToolUse",
                    "permissionDecision": "deny",
                    "permissionDecisionReason": reason,
                },
            },
        ),
    )

    return 0


def add_context(event: str, text: str) -> int:
    """
    Print additional context for the agent after a tool call, and return 0.
    """

    print(
        json.dumps(
            {
                "hookSpecificOutput": {
                    "hookEventName": event,
                    "additionalContext": text,
                },
            },
        ),
    )

    return 0


def parse_commits(command: str, cwd: str) -> list[tuple[Path, list[str]]]:
    """
    Return the repository and message of each 'git commit' in a command.

    The command is split into simple commands at ';', '&&', '||', and '|'. A
    leading 'cd <dir>' moves the working directory for the commands after it,
    and 'git -C <dir>' moves it for one command. Messages come from '-m' and
    '--message' values, joined as Git joins them, and from a '-F' or '--file'
    path; a message the hook cannot read is left to the 'commit-msg' hook.

    Parameters
    ----------
    command : str
        The Bash tool's command.
    cwd : str
        The session's working directory.

    Returns
    -------
    commits : list[tuple[Path, list[str]]]
        Each commit's working directory and the messages found for it.
    """

    import shlex

    try:
        lexer = shlex.shlex(command, posix=True, punctuation_chars=";&|")
        lexer.whitespace_split = True
        tokens = list(lexer)
    except ValueError:
        return []

    commits: list[tuple[Path, list[str]]] = []
    folder = Path(cwd or ".")
    segment: list[str] = []

    for token in [*tokens, ";"]:
        if token not in {";", "&&", "||", "|", "&"}:
            segment.append(token)

            continue

        if segment[:1] == ["cd"] and len(segment) > 1:
            folder = (folder / Path(segment[1]).expanduser()).resolve()
        elif "git" in segment:
            start = segment.index("git")
            rest = segment[start + 1 :]
            target = folder

            while rest[:1] == ["-C"] and len(rest) > 1:
                target = (target / Path(rest[1]).expanduser()).resolve()
                rest = rest[2:]

            if rest[:1] == ["commit"]:
                commits.append((target, _messages(rest[1:], target)))

        segment = []

    return commits


def _messages(arguments: list[str], folder: Path) -> list[str]:
    """
    Return the message text one 'git commit' argument list carries.
    """

    parts: list[str] = []
    files: list[str] = []
    readable = True

    for index, token in enumerate(arguments):
        following = (
            arguments[index + 1] if index + 1 < len(arguments) else None
        )
        value: str | None = None

        if token in {"-m", "--message"} and following is not None:
            value = following
        elif token.startswith("--message="):
            value = token.split("=", 1)[1]

        if value is not None:
            text = _unwrap_heredoc(value)
            readable = readable and "$(" not in text and "`" not in text
            parts.append(text)
        elif token in {"-F", "--file"} and following not in {None, "-"}:
            files.append(str(following))

    messages = ["\n\n".join(parts)] if parts and readable else []

    for name in files:
        path = (folder / Path(name).expanduser()).resolve()

        try:
            messages.append(path.read_text(encoding="utf-8"))
        except OSError:
            continue

    return messages


def _unwrap_heredoc(value: str) -> str:
    """
    Return the body of a '$(cat <<EOF ... EOF)' message, or the value as is.

    A value that still holds a command substitution or a backtick after this
    step is one the hook cannot read, and the 'commit-msg' hook checks it.
    """

    match = re.match(
        r"^\s*\$\(cat <<-?\s*['\"]?(?P<tag>\w+)['\"]?\n(?P<body>.*)\n"
        r"\s*(?P=tag)\s*\n?\)\s*$",
        value,
        re.DOTALL,
    )

    return match.group("body") if match else value


def staged_files(folder: Path) -> list[str]:
    """
    Return the staged paths a commit adds, copies, modifies, or renames.
    """

    result = subprocess.run(
        [
            "git",
            "-C",
            str(folder),
            "diff",
            "--cached",
            "--name-only",
            "--diff-filter=ACMR",
        ],
        capture_output=True,
        text=True,
    )

    return [line for line in result.stdout.splitlines() if line]
