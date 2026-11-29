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
# checker must return for the file inside it.
dir_acc="${dir_fix}/accepted"
dir_rej="${dir_fix}/rejected"

fil_acc_py="${dir_acc}/comparison.py"
fil_rej_py="${dir_rej}/comparison.py"
fil_rej_sh="${dir_rej}/comparison.sh"
fil_rej_awk="${dir_rej}/comparison.awk"
fil_rej_toml="${dir_rej}/comparison.toml"
fil_acc_tab_py="${dir_acc}/tabs.py"
fil_rej_tab_py="${dir_rej}/tabs.py"
fil_rej_tab_awk="${dir_rej}/tabs.awk"
fil_rej_tab_r="${dir_rej}/tabs.R"
fil_rej_tab_toml="${dir_rej}/tabs.toml"
fil_rej_tab_sh="${dir_rej}/tabs.sh"


# Remove stale outputs so regeneration is idempotent.
rm_files "${dir_fix}" \
    "${fil_acc_py}" \
    "${fil_rej_py}" \
    "${fil_rej_sh}" \
    "${fil_rej_awk}" \
    "${fil_rej_toml}" \
    "${fil_acc_tab_py}" \
    "${fil_rej_tab_py}" \
    "${fil_rej_tab_awk}" \
    "${fil_rej_tab_r}" \
    "${fil_rej_tab_toml}" \
    "${fil_rej_tab_sh}"

mkdirs "${dir_acc}" "${dir_rej}"


# The recipe writes the two mathematical comparison symbols from their UTF-8
# bytes, so its own source holds none and stays clean under the checker. Which
# lines the checker must report is asserted in
# 'tests/unit/dev_audit/test_source_text.py'.
ge=$'\xe2\x89\xa5'
le=$'\xe2\x89\xa4'

# Accepted: ASCII comparison operators in code, a comment, and a docstring.
printf '%s\n' \
    '"""' \
    'Keep values at least the minimum, as x >= min.' \
    '"""' \
    '' \
    'keep = value >= minimum  # Values >= the minimum stay.' \
    > "${fil_acc_py}"

# Rejected: a symbol in Python code on line 5, both symbols in a comment on
# line 6, and one in a docstring on line 2.
printf '%s\n' \
    '"""' \
    "Keep values x ${ge} min." \
    '"""' \
    '' \
    "keep = value ${ge} minimum" \
    "# Values ${ge} the minimum and ${le} the maximum stay." \
    > "${fil_rej_py}"

# Rejected: a symbol in Shell code on line 3, and one each in a quoted string
# on line 4, a comment on line 5, and a heredoc body on line 7.
printf '%s\n' \
    '#!/usr/bin/env bash' \
    '' \
    "(( n ${le} 5 )) && echo small" \
    "echo \"x ${ge} 1\"" \
    "# n ${le} 5 is small." \
    "cat << 'EOS'" \
    "x ${ge} 1" \
    'EOS' \
    > "${fil_rej_sh}"

# Rejected: a symbol in AWK code on line 1 and one in a comment on line 2.
printf '%s\n' \
    "\$2 ${ge} min { print }" \
    "# Keep rows with a second field ${ge} min." \
    > "${fil_rej_awk}"

# Rejected: a symbol in machine configuration on line 1.
printf '%s\n' \
    "threshold = \"${ge} 5\"" \
    > "${fil_rej_toml}"


# Literal tabs, written through '$tab' so the recipe holds none. Accepted: a
# Python tab written as an escape. Rejected: a tab in a Python string on line
# 1, an AWK program on line 1, an R comment on line 1, a TOML value on line 1,
# and a Shell string on line 3, which 'source_text.py' leaves to the Shell
# checker.
tab=$'\t'
printf '%s\n' 'row = "a\tb"' > "${fil_acc_tab_py}"
printf '%s\n' "row = \"a${tab}b\"" > "${fil_rej_tab_py}"
printf '%s\n' "{ print \$1 \"${tab}\" \$2 }" > "${fil_rej_tab_awk}"
printf '%s\n' "#${tab}A comment with a tab." > "${fil_rej_tab_r}"
printf '%s\n' "sep = \"${tab}\"" > "${fil_rej_tab_toml}"
printf '%s\n' '#!/usr/bin/env bash' '' "row=\"a${tab}b\"" \
    > "${fil_rej_tab_sh}"


succeed "generated source-text fixtures under ${dir_fix}"
