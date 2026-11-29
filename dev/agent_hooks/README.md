
# Agent hooks
These are Claude Code hooks that apply the repository’s rules to an agent’s edits and commits. Each hook holds no rule of its own: the command hooks run the checkers in `dev/audit/` and report or block on what they say, and the agent hook reviews a commit against the rules the standards leave to judgment.

| Hook                  | Event                                      | What it does                                                                                                                                                |
| :---                  | :---                                       | :---                                                                                                                                                        |
| `read_gate.py`        | `PreToolUse` on Edit, Write, NotebookEdit  | Denies an edit in a guarded repository until the session has opened every required file with the Read tool                                                  |
| `check_after_edit.py` | `PostToolUse` on Edit, Write, NotebookEdit | Shows the checkers’ findings on the lines the edit wrote                                                                                                    |
| `commit_gate.py`      | `PreToolUse` on Bash                       | Denies a `git commit` in a guarded repository whose staged files have blocking findings or whose message breaks the commit rules                            |
| `semantic_review.md`  | `PreToolUse` on Bash, an agent hook        | Denies a `git commit` in a guarded repository whose added lines clearly break a rule no checker decides, citing the rule and line, or that it cannot review |

<br />

## Private values
Which repositories the read gate, the commit gate, and the semantic review guard, and which files the read gate requires, are private, so they live in `dev/agent_hooks/local.toml`, which Git ignores. Copy `local.example.toml` to `local.toml` and fill it in. The read gate reads the `repositories` list in `[read_gate]`, and the commit gate and the semantic review share the list in `[commit_gate]`: globs matched against the name of a repository’s main checkout, so a worktree counts as the repository it belongs to. A gate enforces only in a repository its list matches and passes every other repository through. Without `local.toml`, or with an empty list, a gate enforces nowhere. `check_after_edit.py` only shows findings, so it runs in every repository.

<br />

## Semantic review
`semantic_review.md` instructs a Claude Code agent hook (`"type": "agent"`) that reviews each commit in a repository the `[commit_gate]` list names. Its helper, `review_input.py`, reads the pending command from the session transcript by its tool use ID and prints `none` outside those repositories or when nothing is staged. When the transcript lacks the command, as it does in an interactive session, the helper takes the commit to run in the folder the agent names with `--dir`, read from the command’s `cd` or `git -C`, or else in the session’s working directory. That review depends on the agent naming each `cd` or `-C` target; a `--dir` that names no directory, such as an unexpanded `${dir_repo}` or a mistyped path, makes the helper print `review failed:` and exit 1, and the commit is denied as a review that did not run, since its repository is unknown. That denial holds in every repository, unguarded ones included, since the helper cannot tell where an unexpanded variable points; write the `cd` or `-C` target as a literal path, or commit from inside the repository. A failing Git call or a module broken mid-edit ends it with a traceback. Before any tool call, the agent allows a command that does not run `git commit`, so a command the filter lets through that only mentions the word costs one short agent turn and blocks nothing. Otherwise it prints the staged diff, each added line numbered as in the staged file, and the candidate rules: the owner rules classified `semantic-only` or `advisory` in the standards that govern the staged files, from the inventory `dev/audit/standards_registry.py` builds, with no rule list of its own. The agent denies a commit for a clear violation, each finding citing a rule ID and `path:line`, and returns nothing for a judgment call. In a guarded repository it also denies a commit when the review cannot run, with a reason saying so and asking for a retry once the files are consistent, since a review that did not run cannot show a commit is clean (ruled 2026-11-29). The helper decides whether a commit lands in a guarded repository with `common.py`, which imports only the standard library, before it loads the standards inventory, so a checker or standard broken mid-edit denies only guarded commits, and a commit in any other repository passes through, as the commit gate’s scope ruling requires. The agent reads `semantic_review.md` before it runs the helper, so a missing permission rule denies every commit; register both rules. Like the commit gate, it reviews what is staged when the command runs, so a commit that stages more itself, as with `-a` or named paths, is reviewed only for what was staged before.

Measured on 2026-11-29 with Claude Code 2.1.326, by `claude -p --settings` sessions in scratch repositories and, where marked, by interactive sessions in a scratch folder:
- The hook agent runs in “don’t ask” mode under the session’s permission rules, so it needs the two `allow` rules in the entry below. A Read rule names an absolute path with a leading `//`; one leading `/` is read relative to the settings file. With neither rule, its Read of `semantic_review.md` was refused, and with the Read rule alone, its run of the helper was; in both cases the hook denied the commit, saying the review did not run. So did a helper whose import failed. The Bash rule matches the helper command alone, so the prompt asks the agent to add nothing to it: an earlier wording that mentioned the exit status led the agent to append `; echo "EXIT:$?"`, and the rule then refused the call.
- `"if": "Bash(git commit:*)"` starts the hook for a command holding `git commit`, also inside a compound command, and also when `git commit` appears only in the text of a heredoc, so the helper never receives the command text. In an interactive session that filter missed `git -C <dir> commit` entirely, and the commit went in unreviewed; `"if": "Bash(*git*commit*)"` started the hook for a plain commit, `git -C <dir> commit`, and `cd <dir> && git commit`, and for none of `ls`, `git status`, `git log`, or `grep`, so the entry uses it.
- In `claude -p`, the pending tool use was in the transcript when PreToolUse hooks ran. In interactive sessions it was not: one session’s transcript received the line only after the hook had run, and another’s transcript file did not exist during the session. So the helper falls back to the agent’s `--dir`, or the working directory, as described above.
- Interactive, with the entry below: `ls`, `git status`, and `grep` started no review; a commit in an unguarded repository was reviewed and passed; in guarded repositories, a staged numbered comment was denied as `SOURCE.COMMENT.ATTACHMENT: value.py:11` through both `git -C <dir> commit` and `cd <dir> && git commit`, and a clean commit passed. The whole seven-command session took 106 s.
- PreToolUse hooks also fire on the hook agent’s own tool calls, whose input carries an `agent_id` beginning `hook-agent`.
- A staged numbered comment and a staged British spelling were denied, citing `SOURCE.COMMENT.ATTACHMENT` and `SOURCE.SPELLING.AMERICAN` at `value.py:11`, and a clean comment and one whose usefulness is a judgment call passed with no hook output. Each whole session took 16 to 33 s; one committing 2,990 added lines in 8 Python modules took 35 s, against the entry’s 300 s timeout.
- When the agent hook exceeds its timeout, Claude Code lets the command run: with a 5 s timeout, a commit went through before the agent made any tool call. A timeout therefore passes a commit unreviewed, which the hook cannot prevent, so the timeout must stay well above a measured run.

<br />

## Registration
Registration is a person’s step. Add the hooks and the semantic review’s two permission rules to `~/.claude/settings.json`, replacing `<protocol>` with the absolute path of this checkout and `<python>` with the `env_protocol` Python. Each hook runs in the session’s working directory, and `python -m` would import a `dev` package found there ahead of this checkout’s, such as that of a checkout of another branch without `dev/agent_hooks/`; `-P` keeps that directory off the import path (measured 2026-11-29). `-B` keeps each run from writing bytecode beside the modules it imports, which left `__pycache__` directories in this checkout after every hooked commit and failed `tests/contract/repository/test_python_state_isolation.sh`, since `TEST.EVIDENCE` keeps generated state out of maintained roots. The Read rule’s `/<protocol>` becomes `//` and the path, as the measured facts above explain:
```json
{
  "permissions": {
    "allow": [
      "Read(/<protocol>/**)",
      "Bash(PYTHONPATH=<protocol> <python> -B -P -m dev.agent_hooks.review_input:*)"
    ]
  },
  "hooks": {
    "PreToolUse": [
      {
        "matcher": "Edit|Write|NotebookEdit",
        "hooks": [{"type": "command", "command": "PYTHONPATH=<protocol> <python> -B -P -m dev.agent_hooks.read_gate", "timeout": 30}]
      },
      {
        "matcher": "Bash",
        "hooks": [
          {"type": "command", "command": "PYTHONPATH=<protocol> <python> -B -P -m dev.agent_hooks.commit_gate", "timeout": 120},
          {
            "type": "agent",
            "if": "Bash(*git*commit*)",
            "model": "claude-opus-5-5",
            "timeout": 300,
            "prompt": "Read <protocol>/dev/agent_hooks/semantic_review.md with the Read tool and follow it. The protocol checkout is <protocol> and its Python is <python>. If you cannot read it, return {\"ok\": false, \"reason\": \"The semantic review did not run: its instructions could not be read. Retry the commit once the files are consistent.\"}. The hook input is: $ARGUMENTS"
          }
        ]
      }
    ],
    "PostToolUse": [
      {
        "matcher": "Edit|Write|NotebookEdit",
        "hooks": [{"type": "command", "command": "PYTHONPATH=<protocol> <python> -B -P -m dev.agent_hooks.check_after_edit", "timeout": 120}]
      }
    ]
  }
}
```

The commit gate runs the checkers on the working tree, so a file staged and then edited again is judged as edited; the `commit-msg` hook and the repository’s contracts check what was committed. Merge these entries with any hooks already registered rather than replacing them. Each command hook reads the tool call from stdin and prints a decision or context as JSON. The tests in `tests/unit/dev_audit/test_agent_hooks.py` exercise every command hook’s decisions and the helper’s output; the agent’s own judgment is proved only by the measured sessions above.
