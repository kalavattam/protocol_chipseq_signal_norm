
# Agent-hook test fixtures
These fixtures are synthetic micro-fixtures for fast, deterministic tests of the agent hooks in `dev/agent_hooks/`, which call the repository checkers from Claude Code.

They are intentionally small and hand-checkable. Running `make.sh` regenerates the fixture set deterministically; the transcripts and configuration name absolute paths in the fixture root, so they follow the checkout.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/agent_hooks/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

The directories name the role each file plays: `transcript/` holds session transcripts, `config/` a local configuration and the file it names as required reading, `repo/` plain trees that stand in for repositories, whose staged files the tests name, and `decoy/` a working directory holding another `dev` package. The recipe writes and does nothing else; what each hook must decide is asserted in `tests/unit/dev_audit/test_agent_hooks.py`.

<br />

## Files
Readable provenance:
- `make.sh`

Generated transcripts:
- `transcript/read.jsonl`: the Read tool opened the required file
- `transcript/unread.jsonl`: the Read tool opened another file only
- `transcript/commit.jsonl`: a pending Bash tool use, `toolu_2`, that runs `git commit`, after an earlier tool use, `toolu_1`, and the record of its result, which names `toolu_1` too

Generated configuration:
- `config/local.toml`: the read gate’s configuration, guarding the checkout the recipe runs in, by its main directory’s name, and requiring `config/standards.md`; and the commit gate’s, guarding checkouts named by the glob `guarded*`, the name the tests give the trees in `repo/`
- `config/standards.md`: the required-reading file

Generated trees:
- `repo/blocking/tool.sh`: a Shell file that breaks the blocking herestring facet on line 3
- `repo/advisory/notes.md`: a Markdown file with only an advisory finding, standalone emphasis on line 5, which a reader judges

Generated working directory:
- `decoy/dev/__init__.py`: an empty `dev` package, which a hook run from `decoy/` must not import in place of this checkout’s

<br />

## Expected hook behavior
The read gate allows an edit after `read.jsonl` and denies it after `unread.jsonl`. The post-edit hook reports the line-3 finding of `tool.sh` for a Write and nothing for an Edit of line 1. The commit gate denies a commit staging `repo/blocking/tool.sh` and one whose message breaks the commit rules, including a message given as a `$(cat <<EOF ...)` heredoc, and allows one staging `repo/advisory/notes.md`. The semantic review’s helper reads the command of `toolu_2` from `commit.jsonl`, the command of `toolu_1` though a later record names that ID too, and an empty command for an ID the transcript lacks, for which the helper reports a review that did not run.

<br />

## Current and deferred test coverage
Current coverage in `tests/unit/dev_audit/test_agent_hooks.py`:
- each decision above, with Git’s staged listing replaced by test doubles for the plain trees;
- the semantic review helper’s diff numbering, standards selection, and output, with Git’s staged diff replaced by a test double; and
- the command parser’s handling of `cd`, `git -C`, and `-m`.

Deferred:
- an end-to-end run through Claude Code, which registration in `~/.claude/settings.json` makes possible; the semantic review’s agent was proved only by the measured sessions that `dev/agent_hooks/README.md` records.
