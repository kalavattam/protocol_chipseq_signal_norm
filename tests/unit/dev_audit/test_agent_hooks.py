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

import importlib
import json
import subprocess
import sys
from pathlib import Path

import pytest
from dev.agent_hooks import (
    check_after_edit,
    commit_gate,
    common,
    read_gate,
    review_input,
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

    repo = FIXTURES / "repo" / "advisory"
    stand_in(monkeypatch, repo, [])

    reason = commit_gate.decide(
        {"tool_input": {"command": "git commit -m 'Fix things.'"}},
        CONFIG,
    )

    assert reason is not None
    assert "COMMIT.SUBJECT" in reason


def test_commit_gate_allows_a_file_with_advisory_findings_only(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    An advisory finding does not deny a commit; only a blocking one does.
    """

    repo = FIXTURES / "repo" / "advisory"
    stand_in(monkeypatch, repo, ["notes.md"])

    findings, blocking = common.run_checkers(repo, "notes.md")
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

    repo = FIXTURES / "repo" / "advisory"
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

    repo = FIXTURES / "repo" / "advisory"
    stand_in(monkeypatch, repo, [])
    command = 'git commit -m "$(git log -1 --format=%s)"'

    reason = commit_gate.decide({"tool_input": {"command": command}}, CONFIG)

    assert reason is None


def test_review_input_numbers_the_new_side_of_a_diff() -> None:
    """
    Added and context lines carry their staged line numbers; removed do not.
    """

    diff = "\n".join(
        [
            "diff --git a/x.py b/x.py",
            "--- a/x.py",
            "+++ b/x.py",
            "@@ -4,3 +4,3 @@ def f():",
            " kept",
            "-gone",
            "+++new",
            " last",
            "@@ -9 +9 @@",
            "-old",
            "+new",
        ],
    )

    assert review_input.number_diff(diff).splitlines()[4:] == [
        "     4  kept",
        "       -gone",
        "     5 +++new",
        "     6  last",
        "@@ -9 +9 @@",
        "       -old",
        "     9 +new",
    ]


@pytest.mark.parametrize(
    ("paths", "documents"),
    [
        (
            ["tests/unit/x/test_a.py"],
            [
                "python.md",
                "source_layout.md",
                "help.md",
                "source_headers.md",
                "testing.md",
            ],
        ),
        (
            ["docs/standards/shell.md"],
            ["markdown.md", "source_layout.md", "governance.md"],
        ),
        (["notes.txt"], []),
    ],
)
def test_review_input_selects_the_standards_for_each_path(
    paths: list[str],
    documents: list[str],
) -> None:
    """
    A path's suffix and place select the standards that govern it.
    """

    assert review_input.select_documents(paths) == documents


@pytest.mark.parametrize(
    ("transcript", "tool_use_id", "command"),
    [
        ("commit.jsonl", "toolu_2", "git commit -m 'fix(x): a'"),
        ("commit.jsonl", "toolu_1", "git status"),
        ("commit.jsonl", "toolu_9", ""),
        ("absent.jsonl", "toolu_2", ""),
    ],
)
def test_review_input_finds_the_pending_command_by_its_id(
    transcript: str,
    tool_use_id: str,
    command: str,
) -> None:
    """
    The command comes from the tool use with the given ID, or is empty.
    """

    path = FIXTURES / "transcript" / transcript

    assert review_input.find_command(path, tool_use_id) == command


def stand_in_review(
    monkeypatch: pytest.MonkeyPatch,
    name: str,
    staged: list[str],
) -> None:
    """
    Stand in for Git: the checkout a commit lands in and its staged diff.
    """

    diff = "\n".join(
        [
            "diff --git a/tool.py b/tool.py",
            "--- a/tool.py",
            "+++ b/tool.py",
            "@@ -2,0 +3 @@",
            "+# 1. Step.",
        ],
    )
    repo = FIXTURES / "repo" / "advisory"

    monkeypatch.setattr(
        review_input,
        "find_repository",
        lambda _: (repo, name),
    )
    monkeypatch.setattr(
        review_input,
        "read_staged_diff",
        lambda _: (staged, diff if staged else ""),
    )


def test_review_input_lists_the_diff_and_the_candidate_rules(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    A guarded commit prints its numbered diff and its files' candidate rules.
    """

    stand_in_review(monkeypatch, "guarded", ["tool.py"])

    text = review_input.describe_review("git commit -m 'x'", ".", CONFIG)

    assert "     3 +# 1. Step." in text
    assert "SOURCE.COMMENT.ATTACHMENT (advisory) docs/standards/" in text
    assert "\n  Scope: Ordinary full-line, continuation," in text
    assert "\n  Semantic remainder: Classify comment role," in text
    assert "PY.API.PUBLIC (semantic-only) docs/standards/python.md:" in text
    assert "PY.CLI.MAIN (" not in text
    assert "SHELL.SOURCE.FORM (" not in text


@pytest.mark.parametrize(
    ("name", "staged"),
    [("unguarded", ["tool.py"]), ("guarded", [])],
)
def test_review_input_prints_none_with_nothing_to_review(
    name: str,
    staged: list[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    An unlisted repository, or a commit that stages nothing, prints 'none'.
    """

    stand_in_review(monkeypatch, name, staged)

    assert review_input.describe_review("git commit", ".", CONFIG) == "none"


def test_review_input_main_reads_the_command_from_the_transcript(
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    The command line names the transcript and ID, never the command itself.
    """

    monkeypatch.setattr(
        review_input,
        "describe_review",
        lambda command, cwd, _: f"{cwd}|{command}",
    )

    status = review_input.main(
        [
            "--transcript_path",
            str(FIXTURES / "transcript" / "commit.jsonl"),
            "--tool_use_id",
            "toolu_2",
            "--cwd",
            "/work",
        ],
    )

    assert status == 0
    assert capsys.readouterr().out == "/work|git commit -m 'fix(x): a'\n"


@pytest.mark.parametrize(
    ("options", "folders"),
    [
        ([], ["."]),
        (["--dir", "repo/advisory"], ["repo/advisory"]),
        (
            ["--dir", str(FIXTURES / "decoy"), "--dir", "repo/blocking"],
            ["decoy", "repo/blocking"],
        ),
    ],
)
def test_review_input_main_falls_back_to_the_named_folders(
    options: list[str],
    folders: list[str],
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Without the command in the transcript, the commit runs in each '--dir'.
    """

    monkeypatch.setattr(
        review_input,
        "describe_folders",
        lambda found, _: "|".join(str(item) for item in found),
    )

    status = review_input.main(
        [
            "--transcript_path",
            str(FIXTURES / "transcript" / "commit.jsonl"),
            "--tool_use_id",
            "toolu_9",
            "--cwd",
            str(FIXTURES),
            *options,
        ],
    )

    expected = "|".join(str((FIXTURES / item).resolve()) for item in folders)

    assert status == 0
    assert capsys.readouterr().out == expected + "\n"


@pytest.mark.parametrize(
    "name",
    [
        "${dir_repo}",
        "/nonexistent-review-root/repo",
        "repo/missing",
        "transcript/commit.jsonl",
    ],
)
def test_review_input_main_fails_for_a_dir_that_names_no_directory(
    name: str,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    An unexpanded, absent, mistyped, or file '--dir' fails before scoping.

    The commit's repository is unknown, so whether it is guarded is too: the
    helper fails without looking, and the commit is denied in every repository.
    """

    def describe_nothing(found: list[Path], _: object) -> str:
        raise AssertionError(found)

    monkeypatch.setattr(review_input, "describe_folders", describe_nothing)

    status = review_input.main(
        [
            "--transcript_path",
            str(FIXTURES / "transcript" / "commit.jsonl"),
            "--tool_use_id",
            "toolu_9",
            "--cwd",
            str(FIXTURES),
            "--dir",
            "repo/advisory",
            "--dir",
            name,
        ],
    )

    assert status == 1
    assert capsys.readouterr().out == (
        f"review failed: --dir '{name}' is not a directory\n"
    )


def test_review_input_fails_when_git_cannot_read_the_staged_state(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """
    A failing Git call raises, so the review fails rather than passing.

    Git stops searching for a repository at the ceiling, so the scratch folder
    is outside every work tree even when the temporary root lies inside one.
    """

    monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(tmp_path.parent))

    with pytest.raises(subprocess.CalledProcessError):
        review_input.read_staged_diff(tmp_path)


@pytest.mark.parametrize("failing", [1, 2])
def test_review_input_fails_when_either_git_call_fails(
    failing: int,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    The staged listing and the staged diff each raise when Git fails.
    """

    calls: list[list[str]] = []

    def run(
        command: list[str],
        **options: object,
    ) -> subprocess.CompletedProcess[str]:
        calls.append(command)

        if len(calls) == failing and options.get("check"):
            raise subprocess.CalledProcessError(128, command)

        return subprocess.CompletedProcess(command, 0, "x.py\n", "")

    monkeypatch.setattr(review_input.subprocess, "run", run)

    with pytest.raises(subprocess.CalledProcessError):
        review_input.read_staged_diff(Path("."))


def test_review_input_scopes_before_loading_the_standards(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    A broken standards import fails a guarded commit and spares the rest.
    """

    monkeypatch.setitem(sys.modules, "dev.audit.standards_registry", None)
    importlib.reload(review_input)

    try:
        stand_in_review(monkeypatch, "unguarded", ["tool.py"])
        unguarded = review_input.describe_review("git commit", ".", CONFIG)
        stand_in_review(monkeypatch, "guarded", ["tool.py"])

        with pytest.raises(ImportError):
            review_input.describe_review("git commit", ".", CONFIG)
    finally:
        monkeypatch.undo()
        importlib.reload(review_input)

    assert unguarded == "none"


def read_registration() -> dict[str, object]:
    """
    Return the README's settings entry with this checkout's paths filled in.
    """

    text = (ROOT / "dev" / "agent_hooks" / "README.md").read_text(
        encoding="utf-8",
    )
    block = text.split("```json\n", 1)[1].split("```", 1)[0]
    block = block.replace("<protocol>", str(ROOT))

    return json.loads(block.replace("<python>", sys.executable))


def test_registered_command_hooks_ignore_a_dev_package_in_the_cwd() -> None:
    """
    Each registered command hook runs from beside another 'dev' package.

    Claude Code runs a hook in the session's working directory, which may hold
    a 'dev' package of its own, such as a checkout of another branch.
    """

    events = read_registration()["hooks"]
    commands = [
        hook["command"]
        for groups in events.values()
        for group in groups
        for hook in group["hooks"]
        if hook["type"] == "command"
    ]

    for command in commands:
        result = subprocess.run(
            ["bash", "-c", command],
            cwd=FIXTURES / "decoy",
            input="{}",
            capture_output=True,
            text=True,
        )

        assert result.returncode == 0, (command, result.stderr)

    assert len(commands) == 3


def test_semantic_review_helper_command_matches_its_allow_rule() -> None:
    """
    The helper command the prompt gives starts with the allowed prefix.
    """

    prompt = (ROOT / "dev" / "agent_hooks" / "semantic_review.md").read_text(
        encoding="utf-8",
    )
    command = next(
        line.strip()
        for line in prompt.splitlines()
        if "-m dev.agent_hooks.review_input" in line
        and line.lstrip().startswith("PYTHONPATH=")
    )
    rule = next(
        item
        for item in read_registration()["permissions"]["allow"]
        if item.startswith("Bash(")
    )
    prefix = rule.removeprefix("Bash(").removesuffix(":*)")
    command = command.replace("<protocol>", str(ROOT))

    assert command.replace("<python>", sys.executable).startswith(prefix)


def test_semantic_review_helper_ignores_a_dev_package_in_the_cwd(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    The prompt's helper command runs from beside another 'dev' package.

    Git stops at the fixture root, so the decoy directory is outside every work
    tree and the commit lands in no guarded repository.
    """

    decoy = FIXTURES / "decoy"
    prompt = (ROOT / "dev" / "agent_hooks" / "semantic_review.md").read_text(
        encoding="utf-8",
    )
    command = next(
        line.strip()
        for line in prompt.splitlines()
        if line.lstrip().startswith("PYTHONPATH=")
    )
    values = {
        "<protocol>": str(ROOT),
        "<python>": sys.executable,
        "<transcript_path>": str(FIXTURES / "transcript" / "commit.jsonl"),
        "<tool_use_id>": "toolu_2",
        "<cwd>": str(decoy),
    }

    for placeholder, value in values.items():
        command = command.replace(placeholder, value)

    monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(FIXTURES))

    result = subprocess.run(
        ["bash", "-c", command],
        cwd=decoy,
        capture_output=True,
        text=True,
    )

    assert (result.returncode, result.stdout) == (0, "none\n"), result.stderr


def test_registered_hooks_write_no_bytecode() -> None:
    """
    Every registered Python call runs with '-B', so a hook leaves no cache.

    A hook that writes bytecode leaves '__pycache__' in this checkout after
    each run, which 'TEST.EVIDENCE' keeps out of maintained roots.
    """

    registration = read_registration()
    commands = [
        hook["command"]
        for groups in registration["hooks"].values()
        for group in groups
        for hook in group["hooks"]
        if hook["type"] == "command"
    ]
    rules = [
        item
        for item in registration["permissions"]["allow"]
        if item.startswith("Bash(")
    ]
    prompt = (ROOT / "dev" / "agent_hooks" / "semantic_review.md").read_text(
        encoding="utf-8",
    )
    helper = [
        line.strip()
        for line in prompt.splitlines()
        if line.lstrip().startswith("PYTHONPATH=")
    ]

    calls = commands + rules + helper

    assert len(calls) == 5
    assert all(" -B -P -m " in call for call in calls)


def test_checker_runner_passes_dash_b_to_each_checker(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Each checker a hook runs gets its own '-B', which a child does not inherit.

    Without it the checker writes bytecode into this checkout, which
    'TEST.EVIDENCE' keeps out of maintained roots.
    """

    calls: list[list[str]] = []

    def record(
        command: list[str],
        **_: object,
    ) -> subprocess.CompletedProcess[str]:
        calls.append(command)

        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(common.subprocess, "run", record)

    common._run_checker("dev.audit.markdown_policy", ROOT, (), "README.md")

    assert calls == [
        [
            sys.executable,
            "-B",
            "-m",
            "dev.audit.markdown_policy",
            "--root",
            str(ROOT),
            "README.md",
        ],
    ]
