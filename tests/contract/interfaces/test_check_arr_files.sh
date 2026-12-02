#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_check_arr_files.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="file group checks"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../support/test_helpers.sh"

# Source the helper under test.
# shellcheck source=lib/bash/core/check_inputs.sh
source "${ROOT_REPO}/lib/bash/core/check_inputs.sh"


dir_fix="${ROOT_REPO}/tests/fixtures/utilities"
fil_smp="${dir_fix}/text/sample.txt"
fil_emp="${dir_fix}/log/empty.log"
fil_mis="${dir_fix}/text/missing.txt"

tmp="${TEST_DIR_TMP}/check_arr_files"

print_section "${TEST_NAME}"

require_files_nonempty "${fil_smp}" || {
    # shellcheck disable=SC2119
    finish
    exit $?
}

[[ -f "${fil_emp}" ]] || {
    record_fail "missing fixture ${fil_emp}"
    # shellcheck disable=SC2119
    finish
    exit $?
}

mkdir -p "${tmp}"


# A nonempty regular file passes without a diagnostic.
rc=0
check_arr_files "sample" "${fil_smp}" 2> "${tmp}/ok.err" || rc=$?

if [[ "${rc}" -eq 0 && ! -s "${tmp}/ok.err" ]]; then
    record_pass "check_arr_files accepts a nonempty regular file"
else
    record_fail \
        "check_arr_files refused a nonempty regular file (exit ${rc}):" \
        "$(< "${tmp}/ok.err")"
fi

# An empty regular file fails, and is named.
rc=0
check_arr_files "sample" "${fil_emp}" 2> "${tmp}/emp.err" || rc=$?

if [[
    "${rc}" -eq 1
        && "$(< "${tmp}/emp.err")" \
            == *"'sample' file is empty: '${fil_emp}'."*
]]; then
    record_pass "check_arr_files refuses an empty file by name"
else
    record_fail \
        "check_arr_files did not refuse an empty file (exit ${rc}):" \
        "$(< "${tmp}/emp.err")"
fi

# A nonempty directory is not a regular file, so it fails.
rc=0
check_arr_files "sample" "${dir_fix}/text" 2> "${tmp}/dir.err" || rc=$?

if [[
    "${rc}" -eq 1
        && "$(< "${tmp}/dir.err")" \
            == *"does not exist as a regular file: '${dir_fix}/text'."*
]]; then
    record_pass "check_arr_files refuses a nonempty directory"
else
    record_fail \
        "check_arr_files did not refuse a directory (exit ${rc}):" \
        "$(< "${tmp}/dir.err")"
fi

# A missing file and an empty file in one call are both named, so the check
# does not stop at the first one that fails.
rc=0
check_arr_files "sample" "${fil_mis}" "${fil_smp}" "${fil_emp}" \
    2> "${tmp}/both.err" \
    || rc=$?

if [[
    "${rc}" -eq 1
        && "$(< "${tmp}/both.err")" \
            == *"does not exist as a regular file: '${fil_mis}'."*
        && "$(< "${tmp}/both.err")" \
            == *"'sample' file is empty: '${fil_emp}'."*
]]; then
    record_pass "check_arr_files names every missing or empty file"
else
    record_fail \
        "check_arr_files did not name both bad files (exit ${rc}):" \
        "$(< "${tmp}/both.err")"
fi


# shellcheck disable=SC2119
finish
