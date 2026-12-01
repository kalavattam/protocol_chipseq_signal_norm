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
# Declare every generated path up front. 'transcript/' holds session
# transcripts, 'config/' the hooks' local configuration and the file it names
# as required reading, 'repo/' two plain trees standing in for repositories
# whose staged files the tests name, one whose Shell file breaks a blocking
# facet and one whose Markdown file has only an advisory finding, and 'decoy/'
# a working directory holding another 'dev' package.
dir_tsc="${dir_fix}/transcript"
dir_cfg="${dir_fix}/config"
dir_bad="${dir_fix}/repo/blocking"
dir_adv="${dir_fix}/repo/advisory"
dir_dcy="${dir_fix}/decoy"

fil_read="${dir_tsc}/read.jsonl"
fil_unread="${dir_tsc}/unread.jsonl"
fil_commit="${dir_tsc}/commit.jsonl"
fil_cfg="${dir_cfg}/local.toml"
fil_std="${dir_cfg}/standards.md"
fil_bad="${dir_bad}/tool.sh"
fil_adv="${dir_adv}/notes.md"
fil_dcy="${dir_dcy}/dev/__init__.py"


# Remove stale outputs so regeneration is idempotent.
rm_files "${dir_fix}" \
    "${fil_read}" \
    "${fil_unread}" \
    "${fil_commit}" \
    "${fil_cfg}" \
    "${fil_std}" \
    "${fil_bad}" \
    "${fil_adv}" \
    "${fil_dcy}"

mkdirs "${dir_tsc}" "${dir_cfg}" "${dir_bad}" "${dir_adv}" "${dir_dcy}/dev"


# The required-reading file and the configuration that names it. The read gate
# guards the checkout the recipe runs in, by the name of the directory that
# holds its shared Git directory, so the fixture holds in any clone. The commit
# gate guards checkouts named by the glob 'guarded*', which the tests give the
# fixture trees in place of a real checkout's name.
dir_git="$(
    git -C "${dir_fix}" rev-parse --path-format=absolute --git-common-dir
)"
nam_repo="$(basename "$(dirname "${dir_git}")")"

printf '%s\n' '' '# Standards' 'Read this first.' > "${fil_std}"
printf '%s\n' \
    '[read_gate]' \
    "required_reading = [\"${fil_std}\"]" \
    "repositories = [\"${nam_repo}\"]" \
    '' \
    '[commit_gate]' \
    'repositories = ["guarded*"]' \
    > "${fil_cfg}"

# A transcript in which the Read tool opened the required file, and one in
# which it opened another file only.
tool_use='{"type": "tool_use", "name": "Read", "input": {"file_path": '
printf '%s\n' \
    "{\"message\": {\"content\": [${tool_use}\"${fil_std}\"}}]}}" \
    > "${fil_read}"
printf '%s\n' \
    "{\"message\": {\"content\": [${tool_use}\"${fil_cfg}\"}}]}}" \
    > "${fil_unread}"

# A transcript whose last record is a pending Bash tool use that runs 'git
# commit', as Claude Code writes it before PreToolUse hooks run, after an
# earlier tool use and the record of its result, which names that use's ID.
bash_use='{"message": {"content": [{"type": "tool_use", "name": "Bash", '
input_cmd='"input": {"command": '
cmd_commit="git commit -m 'fix(x): a'"
end_use='}}]}}'
tool_result='{"message": {"content": [{"type": "tool_result", "tool_use_id": '
printf '%s\n' \
    "${bash_use}\"id\": \"toolu_1\", ${input_cmd}\"git status\"${end_use}" \
    "${tool_result}\"toolu_1\", \"content\": \"clean\"}]}}" \
    "${bash_use}\"id\": \"toolu_2\", ${input_cmd}\"${cmd_commit}\"${end_use}" \
    > "${fil_commit}"

# A Shell file that breaks the blocking herestring facet on line 3.
printf '%s\n' '#!/usr/bin/env bash' '' 'read -r value <<<word' > "${fil_bad}"

# A Markdown file with only an advisory finding: standalone emphasis on line 5,
# which a reader judges, so it stays advisory as Shell facets come to block.
printf '%s\n' '' '# Notes' 'One paragraph.' '' '**Aside**' '' \
    'Another paragraph.' > "${fil_adv}"


# An empty 'dev' package, which a hook run from 'decoy/' must not import in
# place of this checkout's.
: > "${fil_dcy}"

succeed "generated agent-hook fixtures under ${dir_fix}"
