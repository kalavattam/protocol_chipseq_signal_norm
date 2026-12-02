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

# Declare every generated path up front. 'diff_pair/' holds one Shell file as
# it stood at its old path and as it stands at its new one.
dir_dif="${dir_fix}/diff_pair"

fil_bas="${dir_dif}/baseline.sh"
fil_cur="${dir_dif}/current.sh"

# Write 24 small functions and edit one near the middle. The file must run over
# 200 lines, the size at which difflib starts treating its most frequent lines,
# such as blank lines and 'fi', as junk.
n_fun=24
idx_edt=12


# Print function 'f<index>'. In its edited form, the form of the
# 'check_arr_files' fix, a status variable replaces the early 'return 1' and
# the final 'return 0'.
function print_function() {
    local idx="${1}"
    local edited="${2}"
    local on_empty="return 1"
    local on_end="return 0"

    echo "function f${idx}() {"

    if [[ "${edited}" -eq 1 ]]; then
        echo "    local status=0"
        on_empty="status=1"
        on_end="return \"\${status}\""
    fi

    echo "    local v${idx}=\"\${1:-}\""
    echo
    echo "    if [[ -z \"\${v${idx}}\" ]]; then"
    echo "        echo_err \"v${idx} is empty.\""
    echo "        ${on_empty}"
    echo "    fi"
    echo
    echo "    ${on_end}"
    echo "}"
    echo
    echo
}


# Print the whole file: a shebang, a blank line, and every function, with
# function '<edited>' in its edited form. An index of -1 edits none.
function print_file() {
    local count="${1}"
    local edited="${2}"
    local idx

    printf '%s\n\n' '#!/usr/bin/env bash'

    for (( idx = 0; idx < count; idx++ )); do
        print_function "${idx}" "$(( idx == edited ))"
    done
}


# Remove stale outputs so regeneration is idempotent.
rm_files \
    "${dir_fix}" \
    "${fil_bas}" \
    "${fil_cur}"

mkdirs "${dir_dif}"

print_file "${n_fun}" -1 > "${fil_bas}"
print_file "${n_fun}" "${idx_edt}" > "${fil_cur}"


succeed "generated changed-block fixtures under ${dir_fix}"
