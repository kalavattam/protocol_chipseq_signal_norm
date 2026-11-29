
# Agent hooks
These are Claude Code hooks that apply the repository's rules to an agent's edits and commits. Each hook holds no rule of its own: it runs the checkers in `dev/audit/` and reports or blocks on what they say.

| Hook                  | Event                                      | What it does                                                                                                                     |
| :---                  | :---                                       | :---                                                                                                                             |
| `read_gate.py`        | `PreToolUse` on Edit, Write, NotebookEdit  | Denies an edit in a guarded repository until the session has opened every required file with the Read tool                       |
| `check_after_edit.py` | `PostToolUse` on Edit, Write, NotebookEdit | Shows the checkers' findings on the lines the edit wrote                                                                         |
| `commit_gate.py`      | `PreToolUse` on Bash                       | Denies a `git commit` in a guarded repository whose staged files have blocking findings or whose message breaks the commit rules |
| `hand_check_gate.py`  | `PreToolUse` on Bash                       | Denies a `git commit` until each staged file has hand-check rows for the rules its suffix names                                  |

<br />

## Private values
Which repositories the read gate and the commit gate guard, and which files the read gate requires, are private, so they live in `dev/agent_hooks/local.toml`, which Git ignores. Copy `local.example.toml` to `local.toml` and fill it in. Each gate reads the `repositories` list in its own table, `[read_gate]` or `[commit_gate]`: globs matched against the name of a repository's main checkout, so a worktree counts as the repository it belongs to. A gate enforces only in a repository its list matches and passes every other repository through. Without `local.toml`, or with an empty list, a gate enforces nowhere. `check_after_edit.py` only shows findings, so it runs in every repository.

<br />

## Hand-check records
A repository adopts the hand-check gate with two tracked files. `dev/config/hand_check_rules.toml` names, for each file suffix, the rule IDs checked by hand, as `[suffix.".sh"]` with `rules = [...]`. `dev/config/hand_checks.csv` holds one row per rule, file, and result, with the columns `path`, `rule_id`, `result` (`pass`, `fail`, or `n/a`), `blob` (the Git blob of the content checked, from `git rev-parse :<path>` once staged), `checked_by`, and `date`. The table is public, so `checked_by` names a role or a tool, never a person. A row counts only while its blob matches the staged content, so any change to a file asks for a new check. A repository without both files has not adopted the gate.

<br />

## Registration
Registration is a person's step. Add the hooks to `~/.claude/settings.json`, replacing `<protocol>` with the absolute path of this checkout and `<python>` with the `env_protocol` Python:
```json
{
  "hooks": {
    "PreToolUse": [
      {
        "matcher": "Edit|Write|NotebookEdit",
        "hooks": [{"type": "command", "command": "PYTHONPATH=<protocol> <python> -m dev.agent_hooks.read_gate", "timeout": 30}]
      },
      {
        "matcher": "Bash",
        "hooks": [
          {"type": "command", "command": "PYTHONPATH=<protocol> <python> -m dev.agent_hooks.commit_gate", "timeout": 120},
          {"type": "command", "command": "PYTHONPATH=<protocol> <python> -m dev.agent_hooks.hand_check_gate", "timeout": 30}
        ]
      }
    ],
    "PostToolUse": [
      {
        "matcher": "Edit|Write|NotebookEdit",
        "hooks": [{"type": "command", "command": "PYTHONPATH=<protocol> <python> -m dev.agent_hooks.check_after_edit", "timeout": 120}]
      }
    ]
  }
}
```

The commit gate runs the checkers on the working tree, so a file staged and then edited again is judged as edited; the `commit-msg` hook and the repository's contracts check what was committed. Merge these entries with any hooks already registered rather than replacing them. Each hook reads the tool call from stdin and prints a decision or context as JSON; the tests in `tests/unit/dev_audit/test_agent_hooks.py` exercise every decision.
