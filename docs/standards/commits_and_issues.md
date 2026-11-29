
# Commit-message and issue standard
This document owns how commit messages and issues are written. It states the rules of #105 word for word, with the dates #105 records for its rulings, except `ISSUE.PRACTICE` and sentences marked as not yet in #105, which were ruled on 2026-11-29. [`markdown.md`](markdown.md) owns the Markdown source form of issue bodies, and [`source_headers.md`](source_headers.md) owns the attribution that source headers carry.

<br />

### Enabling the commit-msg hook
Git does not copy hooks into a clone. Enable the hook once per clone with a link, `.git/hooks/commit-msg` to `../../dev/hooks/commit-msg`, made from the root of the clone’s main checkout. `git config core.hooksPath` is not used, because it would stop the Git LFS hooks in `.git/hooks` from running:
```bash
ln -s ../../dev/hooks/commit-msg .git/hooks/commit-msg
```

Every worktree of the clone shares that hooks directory. The hook needs `mamba` or `conda` in `PATH` and the `env_protocol` environment.

<br />

## Commit subject (`COMMIT.SUBJECT`)
**Classification:** `deterministic` for length and form, with a semantic remainder for wording.

**Scope:** The first line of every commit message on a maintained branch.

Subject: `type(scope): description`, at most 72 characters, which is where GitHub cuts a subject short. Use as many characters as clarity needs, up to that limit. `!` after the type or scope marks a breaking change. The description says what the commit does, in the imperative (`fix(trim): validate discovered SE output`), never a bare statement that could be read as the problem or the result. Ruled 2026-11-06.

**Automation:** `dev/audit/commit_message.py` checks it, and two places run that check. The `commit-msg` hook, `dev/hooks/commit-msg`, hands each new message to it in `env_protocol` after removing Git’s comment lines and rejects a commit that fails. `tests/contract/repository/test_commit_history.sh` runs it on every commit from the recorded start commit to `HEAD` and asserts the number read, so a message that bypassed the hook, with `--no-verify` or from a clone without the hook, still fails the suite. It checks the form and the 72-character limit. Registry coverage is `subset`.

**Semantic remainder:** Decide whether the description is imperative and says what the commit does rather than the problem or the result.

**Exceptions:** None.

<br />

## Commit body (`COMMIT.BODY`)
**Classification:** `deterministic` for layout and length, with a semantic remainder for content.

**Scope:** Every line after the subject of every commit message on a maintained branch, trailers excluded.

Body: optional when the subject says it all. Otherwise prose saying what changed and why (the diff shows how), one line per paragraph, no line breaks inside a paragraph. One empty line separates the subject from the body, each paragraph from the next, and the last paragraph from the trailers. Trailers are one per line, together, with no empty lines between them. Ruled 2026-11-05.

Length: at most 3 paragraphs and 150 words. A breaking change may add one paragraph on what users must do.

File-by-file lists, test logs, measurements beyond a one-sentence proof, and session narrative go in the issue, which the message cites with a trailer.

**Automation:** `dev/audit/commit_message.py` checks it, and two places run that check. The `commit-msg` hook, `dev/hooks/commit-msg`, hands each new message to it in `env_protocol` after removing Git’s comment lines and rejects a commit that fails. `tests/contract/repository/test_commit_history.sh` runs it on every commit from the recorded start commit to `HEAD` and asserts the number read, so a message that bypassed the hook, with `--no-verify` or from a clone without the hook, still fails the suite. It checks the empty lines, one line per paragraph, trailers together after one empty line, at most 3 paragraphs, or 4 when the subject carries `!`, and at most 150 words in the first 3. As Git does, it reads a final block of `Key: value` lines as trailers only when one key is a known trailer key, so a paragraph such as `Note: ...` is prose. Registry coverage is `subset`. A message given with `-m` keeps its `#` lines in the commit while the hook removes them, so the history contract, which reads commits as stored, is the backstop for that case.

**Semantic remainder:** Decide whether the body says what changed and why, whether a paragraph belongs in the issue instead, and whether an added paragraph tells users what a breaking change requires of them.

**Exceptions:** None.

<br />

## Commit trailers (`COMMIT.TRAILERS`)
**Classification:** `deterministic`.

**Scope:** The trailer block that ends a commit message.

Trailers, from a fixed set: `Refs: #N`, `Closes: #N`, and `Co-authored-by`. Agent attribution is `Co-authored-by: <Product> (<model id>) <email>`, for example `Co-authored-by: Claude Code (claude-opus-5-5) <noreply@anthropic.com>`, with no session details.

A commit may credit a person as co-author, `Co-authored-by: Name <email>`. The agent form above is required only when a `Co-authored-by` line names a model or an agent email. Ruled 2026-11-29, not yet in #105.

**Automation:** `dev/audit/commit_message.py` checks it, and two places run that check. The `commit-msg` hook, `dev/hooks/commit-msg`, hands each new message to it in `env_protocol` after removing Git’s comment lines and rejects a commit that fails. `tests/contract/repository/test_commit_history.sh` runs it on every commit from the recorded start commit to `HEAD` and asserts the number read, so a message that bypassed the hook, with `--no-verify` or from a clone without the hook, still fails the suite. It checks every line of the final trailer block against the fixed set and the attribution form, accepting a person’s `Co-authored-by: Name <email>` line that names no model or agent email. It reads “names a model” as naming one of Claude, Codex, ChatGPT, GPT, Copilot, Gemini, Opus, Sonnet, or Haiku, and an agent email as an `anthropic.com` or `openai.com` address. Registry coverage is `subset`: a person whose name holds one of those words is rejected, and that case needs an exception.

**Semantic remainder:** `None` for trailer form. Whether a trailer is truthful, as for an agent that contributed, is the author’s assertion.

**Exceptions:** None.

<br />

## Commit text (`COMMIT.ASCII`)
**Classification:** `deterministic`.

**Scope:** Every character of a commit message.

Plain ASCII: straight quotes and apostrophes, and code marked with straight single quotes (`'name'`), since backticks do not render in `git log`. Ruled 2026-11-04.

**Automation:** `dev/audit/commit_message.py` checks it, and two places run that check. The `commit-msg` hook, `dev/hooks/commit-msg`, hands each new message to it in `env_protocol` after removing Git’s comment lines and rejects a commit that fails. `tests/contract/repository/test_commit_history.sh` runs it on every commit from the recorded start commit to `HEAD` and asserts the number read, so a message that bypassed the hook, with `--no-verify` or from a clone without the hook, still fails the suite. It reports every character outside ASCII. Registry coverage is `exact`.

**Semantic remainder:** `None`.

**Exceptions:** None.

<br />

## Issue titles (`ISSUE.TITLE`)
**Classification:** `semantic-only`.

**Scope:** The title of every issue filed in the repository.

Title: the goal, in the imperative (“Run runtime tools from the pinned environment, not the system”). A title may state a defect instead only when a word marks it as wrong: “still”, “fails”, “never”, “breaks”, “can”, “nothing checks”. Never a bare statement or noun phrase, which can be read as either the goal or the problem. Ruled 2026-10-28. Every identifier, option, file, path, or source marker (`TODO`) is in backticks.

**Automation:** No checker exists. Review applies the rule before an issue is filed.

**Semantic remainder:** Decide whether a title states the goal in the imperative, or a defect marked as wrong, and whether every identifier is in backticks.

**Exceptions:** None.

<br />

## Issue bodies (`ISSUE.BODY`)
**Classification:** `semantic-only`.

**Scope:** The body and comments of every issue filed in the repository.

Body: context first (what is wrong or missing and why it matters, with measurements and the date they were taken), then tick boxes, each naming its proof, then related issues. One line per paragraph, as in `docs/standards/markdown.md`.

Lists: one item per line. Bullets for items in no particular order; numbers when order matters or items are referred to by number. Items that finish a lead-in sentence end in semicolons, the last in a period; items that are full sentences end in periods. Sub-points nest under their item.

Commit hashes are written bare, without backticks, so GitHub links them.

A box is ticked only when the commit that does its work is on `devel` on GitHub, and the box then names that commit.

A box never waits on someone outside the project, such as an upstream maintainer’s reply. Track that in a comment. Ruled 2026-10-29.

A wait that has been met is deleted, not reworded; corrections to facts are struck through with a dated note. Ruled 2026-10-27.

A decision recorded in an issue says when it was made (“Ruled 2026-11-04: …”).

Labels: one `theme:*` label, plus `needs:decision`, `blocked`, or `deferred` where they apply. A milestone is set when the version is known.

Prose uses curly quotes and apostrophes (“ ” ‘ ’). Straight quotes appear only in code: inside backticks, or quoted code where backticks cannot be used.

These rules also go into an issue template in `.github/ISSUE_TEMPLATE/`.

Agent attribution as the last line, `Assisted-by: <Product> (<model id>) <email>`, the same identity as in commits.

**Automation:** No checker exists. An issue-text checker for quotes in prose and the attribution form is planned.

**Semantic remainder:** Review the order of context, boxes, and related issues; whether each box names its proof; list form; whether a ticked box names a commit on `devel` on GitHub; labels and milestone; and quote use.

**Exceptions:** None.

<br />

## Issue and pull-request practice (`ISSUE.PRACTICE`)
**Classification:** `semantic-only`.

**Scope:** Pull-request titles, and issue drafts and the issues filed from them.

Added 2026-11-29, not yet in #105. A pull-request title is the commit subject exactly, with no backticks, since a squash merge makes the title the subject on `devel`.

A reproduction script goes inline in a `<details>` block whose `<summary>` names the file, wrapped to 79 columns, and is never attached, so that no reader has to download a script blind.

An issue the repository owner posts keeps one voice: first person “I” throughout, never “we”.

An issue draft carries a scope table, a “What changes” section (behavior, visible output, and the risk of a silent break), and a “Proof” section. It is drafted from the full source passage, not from a summary row, and holds only the work that was asked for; new scope goes to the repository owner as a question, not into the body. Before a draft is called ready, its labels and milestone are compared with those of the filed issues.

**Automation:** No checker exists. Review applies the rule before a draft is called ready and before a pull request is opened.

**Semantic remainder:** Review whether a pull-request title equals its commit subject, whether scripts are inline, the voice, the draft sections, the source passage, and the labels and milestone against the filed issues.

**Exceptions:** None.

<br />

## Public text (`TEXT.PUBLIC`)
**Classification:** `semantic-only`.

**Scope:** Commit messages and issue titles, bodies, and comments.

Public text names no private records or their identifiers, private paths, people, samples, or computing hosts.

**Automation:** No checker in the repository can hold the list of private terms, since publishing it would publish them. A check outside the repository, against a list Git ignores, supplies bounded evidence.

**Semantic remainder:** Review every message and issue text for private records, identifiers, paths, people, samples, and computing hosts before it is published.

**Exceptions:** None.
