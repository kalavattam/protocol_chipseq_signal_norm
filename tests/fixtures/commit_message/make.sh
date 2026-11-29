#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: make.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


# Require Bash >= 4.4 before doing any work.
if [[ -z "${BASH_VERSION:-}" ]]; then
    echo "error(make.sh):" \
        "this script must be run under Bash >= 4.4." >&2
    exit 1
elif ((
    BASH_VERSINFO[0] < 4
        || ( BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 4 )
)); then
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "this script requires Bash >= 4.4; current version is" \
        "'${BASH_VERSION}'." >&2
    exit 1
fi

# Run in safe mode, exiting on errors, unset variables, and pipe failures.
set -euo pipefail


# Resolve paths relative to 'tests/fixtures'.
dir_scr="$(cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd)"
dir_fix="${dir_scr}"

# Source shared fixture-generation helpers.
# shellcheck source=tests/support/fixture_helpers.sh
source "${dir_scr}/../../support/fixture_helpers.sh"

# Declare every generated path up front. The directory names the verdict the
# checker must return for the message inside it.
dir_acc="${dir_fix}/accepted"
dir_rej="${dir_fix}/rejected"

fil_acc_subject_only="${dir_acc}/subject_only.txt"
fil_acc_full="${dir_acc}/full.txt"
fil_acc_breaking="${dir_acc}/breaking.txt"
fil_acc_edited="${dir_acc}/edited.txt"
fil_acc_note_paragraph="${dir_acc}/note_paragraph.txt"
fil_acc_verified_body="${dir_acc}/verified_body.txt"
fil_acc_person_coauthor="${dir_acc}/person_coauthor.txt"
fil_rej_agent_named="${dir_rej}/agent_named.txt"
fil_rej_paren_form="${dir_rej}/paren_form.txt"
fil_rej_agent_email="${dir_rej}/agent_email.txt"
fil_rej_subject_long="${dir_rej}/subject_long.txt"
fil_rej_subject_form="${dir_rej}/subject_form.txt"
fil_rej_subject_gap="${dir_rej}/subject_gap.txt"
fil_rej_paragraph_break="${dir_rej}/paragraph_break.txt"
fil_rej_four_paragraphs="${dir_rej}/four_paragraphs.txt"
fil_rej_words="${dir_rej}/words.txt"
fil_rej_attribution="${dir_rej}/attribution.txt"
fil_rej_trailer_set="${dir_rej}/trailer_set.txt"
fil_rej_split_trailers="${dir_rej}/split_trailers.txt"
fil_rej_curly_quote="${dir_rej}/curly_quote.txt"


# Remove stale outputs so regeneration is idempotent.
rm_files "${dir_fix}" \
    "${fil_acc_subject_only}" \
    "${fil_acc_full}" \
    "${fil_acc_breaking}" \
    "${fil_acc_edited}" \
    "${fil_acc_note_paragraph}" \
    "${fil_acc_verified_body}" \
    "${fil_acc_person_coauthor}" \
    "${fil_rej_agent_named}" \
    "${fil_rej_paren_form}" \
    "${fil_rej_agent_email}" \
    "${fil_rej_subject_long}" \
    "${fil_rej_subject_form}" \
    "${fil_rej_subject_gap}" \
    "${fil_rej_paragraph_break}" \
    "${fil_rej_four_paragraphs}" \
    "${fil_rej_words}" \
    "${fil_rej_attribution}" \
    "${fil_rej_trailer_set}" \
    "${fil_rej_split_trailers}" \
    "${fil_rej_curly_quote}"

mkdirs "${dir_acc}" "${dir_rej}"


# Author every message literally. The delimiter is quoted, so no '$' in a
# fixture body reaches the shell. This recipe only writes: which lines the
# checker must report is asserted in
# 'tests/unit/dev_audit/test_commit_message.py'.

# Accepted: A subject alone, when it says everything.
cat << 'EOM' > "${fil_acc_subject_only}"
fix(trim): validate discovered SE output
EOM

# Accepted: Three one-line paragraphs, then the trailer block with no empty
# line inside it.
cat << 'EOM' > "${fil_acc_full}"
feat(markdown): report headings that end in a full stop

What changed, in one line.

Why it changed, in one line.

A one-sentence proof.

Refs: #105
Closes: #46
Co-authored-by: Claude Code (claude-opus-5-5) <noreply@anthropic.com>
EOM

# Accepted: A breaking change, marked by '!', with a fourth paragraph on what
# users must do.
cat << 'EOM' > "${fil_acc_breaking}"
feat(cli)!: rename the dry-run option

What changed.

Why.

Proof.

Users must now type '--dry_run'.

Co-authored-by: Claude Code (claude-opus-5-5) <noreply@anthropic.com>
EOM

# Accepted: A message from an editor, with Git's comment block and a scissors
# line, which the hook strips.
cat << 'EOM' > "${fil_acc_edited}"
fix(hook): keep the comment block out of the check

Why it changed.

Co-authored-by: Claude Code (claude-opus-5-5) <noreply@anthropic.com>
# Please enter the commit message for your changes. Lines starting
# with '#' will be ignored, and an empty message aborts the commit.
# ------------------------ >8 ------------------------
Anything below the scissors line is ignored too, however long it runs past the subject limit.
EOM

# Accepted: A 'Note: ' paragraph before the trailers, which is prose, since
# 'Note' is no trailer key.
cat << 'EOM' > "${fil_acc_note_paragraph}"
fix(x): keep the old order

What changed.

Note: this keeps the old order.

Co-authored-by: Claude Code (claude-opus-5-5) <noreply@anthropic.com>
EOM

# Accepted: A body that is only a 'Verified: ' proof, which is prose, not a
# trailer.
cat << 'EOM' > "${fil_acc_verified_body}"
fix(x): rebuild the fixtures

Verified: all four recipes run twice with identical digests.
EOM

# Accepted: A person credited as co-author beside an agent in its own form.
cat << 'EOM' > "${fil_acc_person_coauthor}"
fix(x): pair on the parser

Why.

Co-authored-by: Ada Lovelace <ada@example.org>
Co-authored-by: Claude Code (claude-opus-5-5) <noreply@anthropic.com>
EOM

# Rejected: A co-author line that names a model but lacks the agent form:
# 'COMMIT.TRAILERS' on line 5.
cat << 'EOM' > "${fil_rej_agent_named}"
fix(x): do a thing

Why.

Co-authored-by: Claude <claude@example.org>
EOM

# Rejected: A model parenthetical in the wrong form: 'COMMIT.TRAILERS' on line
# 5.
cat << 'EOM' > "${fil_rej_paren_form}"
fix(x): do a thing

Why.

Co-authored-by: Codex (GPT 5.6) <codex@openai.com>
EOM

# Rejected: An agent email without a model id: 'COMMIT.TRAILERS' on line 5.
cat << 'EOM' > "${fil_rej_agent_email}"
fix(x): do a thing

Why.

Co-authored-by: Helper <codex@openai.com>
EOM

# Rejected: A subject of 73 characters: 'COMMIT.SUBJECT' on line 1.
cat << 'EOM' > "${fil_rej_subject_long}"
fix(scope): xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
EOM

# Rejected: A subject without 'type(scope): ': 'COMMIT.SUBJECT' on line 1.
cat << 'EOM' > "${fil_rej_subject_form}"
Fix the thing
EOM

# Rejected: No empty line after the subject: 'COMMIT.BODY' on line 2.
cat << 'EOM' > "${fil_rej_subject_gap}"
fix(x): do a thing
Why it changed.
EOM

# Rejected: A paragraph broken across two lines: 'COMMIT.BODY' on line 4.
cat << 'EOM' > "${fil_rej_paragraph_break}"
fix(x): do a thing

Why it changed, in a paragraph that
breaks across two lines.

Co-authored-by: Claude Code (claude-opus-5-5) <noreply@anthropic.com>
EOM

# Rejected: A fourth paragraph in a change that is not breaking: 'COMMIT.BODY'
# on line 9.
cat << 'EOM' > "${fil_rej_four_paragraphs}"
fix(x): do a thing

One.

Two.

Three.

Four.
EOM

# Rejected: 151 words in three paragraphs: 'COMMIT.BODY' on line 2.
cat << 'EOM' > "${fil_rej_words}"
fix(x): do a thing

Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here.

Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here.

Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. Each sentence in this paragraph adds exactly ten words here. One.
EOM

# Rejected: Agent attribution without the model id: 'COMMIT.TRAILERS' on line
# 5.
cat << 'EOM' > "${fil_rej_attribution}"
fix(x): do a thing

Why.

Co-authored-by: Claude Code <noreply@anthropic.com>
EOM

# Rejected: A trailer outside the fixed set: 'COMMIT.TRAILERS' on line 5.
cat << 'EOM' > "${fil_rej_trailer_set}"
fix(x): do a thing

Why.

Signed-off-by: Someone <someone@example.com>
Co-authored-by: Claude Code (claude-opus-5-5) <noreply@anthropic.com>
EOM

# Rejected: Trailers split by an empty line: 'COMMIT.BODY' on line 6.
cat << 'EOM' > "${fil_rej_split_trailers}"
fix(x): do a thing

Why.

Refs: #105

Co-authored-by: Claude Code (claude-opus-5-5) <noreply@anthropic.com>
EOM

# Rejected: A curly apostrophe: 'COMMIT.ASCII' on line 3.
cat << 'EOM' > "${fil_rej_curly_quote}"
fix(x): do a thing

The checker’s rule.
EOM


succeed "generated commit-message fixtures under ${dir_fix}"
