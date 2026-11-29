
# Commit-message test fixtures
These fixtures are synthetic micro-fixtures for fast, deterministic tests of `dev/audit/commit_message.py` and of `dev/hooks/commit-msg`, which hands a message to it. They exercise the commit rules of [`commits_and_issues.md`](../../../docs/standards/commits_and_issues.md): `COMMIT.SUBJECT`, `COMMIT.BODY`, `COMMIT.TRAILERS`, and `COMMIT.ASCII`.

They are intentionally small and hand-checkable. Running `make.sh` regenerates the fixture set deterministically.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/commit_message/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

Each directory names the verdict the checker must return for the message inside it. The recipe writes and does nothing else; which lines the checker must report is asserted in `tests/unit/dev_audit/test_commit_message.py`.

<br />

## Files
Readable provenance:
- `make.sh`

Generated messages the checker must accept:
- `accepted/subject_only.txt`: a subject alone
- `accepted/full.txt`: three one-line paragraphs and a trailer block with `Refs`, `Closes`, and agent attribution
- `accepted/breaking.txt`: a breaking change, marked by `!`, with a fourth paragraph on what users must do
- `accepted/edited.txt`: a message as an editor leaves it, with Git's comment block and a scissors line, which the hook strips
- `accepted/note_paragraph.txt`: a `Note: ` paragraph before the trailers, which is prose because `Note` is no trailer key
- `accepted/verified_body.txt`: a body that is only a `Verified: ` proof, which is prose rather than a trailer
- `accepted/person_coauthor.txt`: a person credited as co-author beside an agent in its own form

Generated messages the checker must reject, each for one rule on one line:
- `rejected/subject_long.txt`: a 73-character subject, `COMMIT.SUBJECT` on line 1
- `rejected/subject_form.txt`: a subject without `type(scope): `, `COMMIT.SUBJECT` on line 1
- `rejected/subject_gap.txt`: no empty line after the subject, `COMMIT.BODY` on line 2
- `rejected/paragraph_break.txt`: a paragraph broken across two lines, `COMMIT.BODY` on line 4
- `rejected/four_paragraphs.txt`: a fourth paragraph in a change that is not breaking, `COMMIT.BODY` on line 9
- `rejected/words.txt`: 151 words in three paragraphs, `COMMIT.BODY` on line 2
- `rejected/attribution.txt`: agent attribution without its model id, `COMMIT.TRAILERS` on line 5
- `rejected/agent_named.txt`: a co-author line that names a model but lacks the agent form, `COMMIT.TRAILERS` on line 5
- `rejected/paren_form.txt`: a model parenthetical in the wrong form, `COMMIT.TRAILERS` on line 5
- `rejected/agent_email.txt`: an agent email without a model id, `COMMIT.TRAILERS` on line 5
- `rejected/trailer_set.txt`: a trailer outside the fixed set, `COMMIT.TRAILERS` on line 5
- `rejected/split_trailers.txt`: trailers split by an empty line, `COMMIT.BODY` on line 6
- `rejected/curly_quote.txt`: a curly apostrophe, `COMMIT.ASCII` on line 3

<br />

## Expected checker behavior
The accepted messages produce no findings. Each rejected message produces exactly one finding, of the rule and on the line its description names.

Whether a subject is imperative, whether a body says what changed and why, and whether a trailer is truthful are deliberately outside what these fixtures decide.

<br />

## Current and deferred test coverage
Current coverage in `tests/unit/dev_audit/test_commit_message.py`:
- each accepted message reports no finding; and
- each rejected message reports its one finding.

Current coverage in `tests/contract/repository/test_commit_msg_hook.sh`:
- the hook accepts every accepted message and rejects every rejected one through `env_protocol`.

Deferred:
- a message given with `-m` that keeps a `#` line, which the history contract reads as committed.
