#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_agent_hooks.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Tests for the agent hooks in 'dev/agent_hooks/'.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
from dev.agent_hooks import (
    check_after_edit,
    commit_gate,
    common,
    hand_check_gate,
    read_gate,
)

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "agent_hooks"
CONFIG = common.read_local_config(FIXTURES / "config" / "local.toml")
EDITED = str(ROOT / "docs" / "standards" / "README.md")


def edit_input(transcript: str) -> dict[str, object]:
    """
    Return Edit hook input for a protocol file and one fixture transcript.
    """

    return {
        "tool_name": "Edit",
        "tool_input": {"file_path": EDITED},
        "transcript_path": str(FIXTURES / "transcript" / transcript),
    }


def test_read_gate_allows_after_the_required_read() -> None:
    """
    An edit passes once the transcript shows the required file was read.
    """

    assert read_gate.decide(edit_input("read.jsonl"), CONFIG) is None


def test_read_gate_denies_before_the_required_read() -> None:
    """
    An edit in a guarded repository is denied until the file is read.
    """

    reason = read_gate.decide(edit_input("unread.jsonl"), CONFIG)

    assert reason is not None
    assert "standards.md" in reason


def test_read_gate_allows_everything_without_local_config() -> None:
    """
    Without the private configuration the gate guards nothing.
    """

    assert read_gate.decide(edit_input("unread.jsonl"), {}) is None


def test_check_after_edit_reports_findings_on_written_lines() -> None:
    """
    A Write reports every finding; an Edit reports only its own lines.
    """

    path = str(FIXTURES / "repo" / "blocking" / "tool.sh")

    written = check_after_edit.report({"tool_input": {"file_path": path}})
    edited = check_after_edit.report(
        {
            "tool_input": {
                "file_path": path,
                "new_string": "#!/usr/bin/env bash",
            },
        },
    )

    assert written is not None
    assert "line 3" in written
    assert edited is None


@pytest.mark.parametrize(
    ("command", "folders", "messages"),
    [
        ("git commit -m 'fix(x): a' -m 'Why.'", ["."], ["fix(x): a\n\nWhy."]),
        ("cd sub && git commit -m 'fix(x): a'", ["sub"], ["fix(x): a"]),
        ("git -C other commit -F -", ["other"], []),
        ("git status && git log -1", [], []),
    ],
)
def test_parse_commits_finds_folders_and_messages(
    command: str,
    folders: list[str],
    messages: list[str],
    tmp_path: Path,
) -> None:
    """
    Commits are found after 'cd' and with '-C', with their '-m' text.
    """

    commits = common.parse_commits(command, str(tmp_path))

    assert [folder for folder, _ in commits] == [
        (tmp_path / name).resolve() for name in folders
    ]
    assert [text for _, found in commits for text in found] == messages


def stand_in(
    monkeypatch: pytest.MonkeyPatch,
    repo: Path,
    staged: list[str],
    name: str = "guarded",
) -> None:
    """
    Stand in for Git: the checkout a commit lands in and its staged files.
    """

    monkeypatch.setattr(commit_gate, "find_repository", lambda _: (repo, name))
    monkeypatch.setattr(commit_gate, "staged_files", lambda _: staged)


def test_commit_gate_denies_a_blocking_staged_file(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    A staged file with a blocking finding denies the commit.
    """

    repo = FIXTURES / "repo" / "blocking"
    stand_in(monkeypatch, repo, ["tool.sh"])

    reason = commit_gate.decide(
        {"tool_input": {"command": "git commit -m 'fix(x): a'"}},
        CONFIG,
    )

    assert reason is not None
    assert "tool.sh:3" in reason


@pytest.mark.parametrize(
    ("name", "config"),
    [("unguarded", CONFIG), ("guarded", {})],
)
def test_commit_gate_passes_a_repository_it_does_not_guard(
    name: str,
    config: dict[str, object],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    A blocking file passes in an unlisted repository or without configuration.
    """

    repo = FIXTURES / "repo" / "blocking"
    stand_in(monkeypatch, repo, ["tool.sh"], name)

    reason = commit_gate.decide(
        {"tool_input": {"command": "git commit -m 'Fix things.'"}},
        config,
    )

    assert reason is None


def test_commit_gate_denies_a_bad_message(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    A message that breaks the commit rules denies the commit.
    """

    repo = FIXTURES / "repo" / "hand_check"
    stand_in(monkeypatch, repo, [])

    reason = commit_gate.decide(
        {"tool_input": {"command": "git commit -m 'Fix things.'"}},
        CONFIG,
    )

    assert reason is not None
    assert "COMMIT.SUBJECT" in reason


def hash_object(path: Path) -> str:
    """
    Return the Git blob ID of one file's content.
    """

    result = subprocess.run(
        ["git", "hash-object", str(path)],
        capture_output=True,
        text=True,
        check=True,
    )

    return result.stdout.strip()


@pytest.mark.parametrize(
    ("staged", "missing"),
    [
        (["checked.sh"], []),
        (
            ["checked.sh", "unchecked.sh"],
            ["unchecked.sh: SOURCE.NAMING.SEMANTICS"],
        ),
    ],
)
def test_hand_check_gate_requires_a_row_for_the_staged_blob(
    staged: list[str],
    missing: list[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Each staged file needs an accepted row for its blob and each rule.
    """

    repo = FIXTURES / "repo" / "hand_check"
    monkeypatch.setattr(hand_check_gate, "staged_files", lambda _: staged)
    monkeypatch.setattr(
        hand_check_gate,
        "staged_blob",
        lambda root, relative: hash_object(root / relative),
    )

    assert hand_check_gate.missing_rows(repo) == missing


def test_hand_check_gate_ignores_a_repository_that_has_not_adopted_it(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Without the rule map and table, the gate does nothing.
    """

    monkeypatch.setattr(hand_check_gate, "staged_files", lambda _: ["x.sh"])

    assert hand_check_gate.missing_rows(FIXTURES / "repo" / "blocking") is None


def test_commit_gate_allows_a_file_with_advisory_findings_only(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    An advisory finding does not deny a commit; only a blocking one does.
    """

    repo = FIXTURES / "repo" / "advisory"
    stand_in(monkeypatch, repo, ["tool.sh"])

    findings, blocking = common.run_checkers(repo, "tool.sh")
    reason = commit_gate.decide(
        {"tool_input": {"command": "git commit -m 'fix(x): a'"}},
        CONFIG,
    )

    assert findings
    assert not blocking
    assert reason is None


@pytest.mark.parametrize(
    ("subject", "denied"),
    [("fix(x): keep the order", False), ("Fix things.", True)],
)
def test_commit_gate_reads_a_heredoc_message(
    subject: str,
    denied: bool,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    A '$(cat <<EOF ...)' message is read as its body, not as literal text.
    """

    repo = FIXTURES / "repo" / "hand_check"
    stand_in(monkeypatch, repo, [])
    command = f"git commit -m \"$(cat <<'EOF'\n{subject}\n\nWhy.\nEOF\n)\""

    reason = commit_gate.decide({"tool_input": {"command": command}}, CONFIG)

    assert (reason is not None) == denied


def test_commit_gate_leaves_an_unreadable_message_to_the_hook(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    A message built by another command substitution is not judged here.
    """

    repo = FIXTURES / "repo" / "hand_check"
    stand_in(monkeypatch, repo, [])
    command = 'git commit -m "$(git log -1 --format=%s)"'

    reason = commit_gate.decide({"tool_input": {"command": command}}, CONFIG)

    assert reason is None
