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
# as required reading, and 'repo/' two plain trees standing in for repositories
# whose staged files the tests name: one whose Shell file breaks a blocking
# facet, and one that adopts the hand-check gate.
dir_tsc="${dir_fix}/transcript"
dir_cfg="${dir_fix}/config"
dir_bad="${dir_fix}/repo/blocking"
dir_adv="${dir_fix}/repo/advisory"
dir_hnd="${dir_fix}/repo/hand_check"

fil_read="${dir_tsc}/read.jsonl"
fil_unread="${dir_tsc}/unread.jsonl"
fil_cfg="${dir_cfg}/local.toml"
fil_std="${dir_cfg}/standards.md"
fil_bad="${dir_bad}/tool.sh"
fil_adv="${dir_adv}/tool.sh"
fil_chk="${dir_hnd}/checked.sh"
fil_unc="${dir_hnd}/unchecked.sh"
fil_rul="${dir_hnd}/dev/config/hand_check_rules.toml"
fil_tab="${dir_hnd}/dev/config/hand_checks.csv"


# Remove stale outputs so regeneration is idempotent.
rm_files "${dir_fix}" \
    "${fil_read}" \
    "${fil_unread}" \
    "${fil_cfg}" \
    "${fil_std}" \
    "${fil_bad}" \
    "${fil_adv}" \
    "${fil_chk}" \
    "${fil_unc}" \
    "${fil_rul}" \
    "${fil_tab}"

mkdirs \
    "${dir_tsc}" "${dir_cfg}" "${dir_bad}" "${dir_adv}" "${dir_hnd}/dev/config"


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

# A Shell file that breaks the blocking herestring facet on line 3.
printf '%s\n' '#!/usr/bin/env bash' '' 'read -r value <<<word' > "${fil_bad}"

# A Shell file with only an advisory finding: two-space indentation on line 4.
printf '%s\n' '#!/usr/bin/env bash' '' 'if true; then' '  :' 'fi' \
    > "${fil_adv}"

# A tree that adopts the hand-check gate: Shell files need one rule checked by
# hand. 'checked.sh' has a passing row for its blob, and 'unchecked.sh' has
# none. The blob is derived from the authored file, as Git stages it.
printf '%s\n' '#!/usr/bin/env bash' '' 'echo checked' > "${fil_chk}"
printf '%s\n' '#!/usr/bin/env bash' '' 'echo unchecked' > "${fil_unc}"
printf '%s\n' '[suffix.".sh"]' 'rules = ["SOURCE.NAMING.SEMANTICS"]' \
    > "${fil_rul}"
blob="$(git hash-object "${fil_chk}")"
printf '%s\n' \
    'path,rule_id,result,blob,checked_by,date' \
    "checked.sh,SOURCE.NAMING.SEMANTICS,pass,${blob},reviewer,2026-11-29" \
    > "${fil_tab}"


succeed "generated agent-hook fixtures under ${dir_fix}"
