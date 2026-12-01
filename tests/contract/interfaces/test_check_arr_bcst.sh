#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_check_arr_bcst.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="array broadcast length checks"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"

# Source the helpers under test.
# shellcheck source=lib/bash/core/check_inputs.sh
source "${ROOT_REPO}/lib/bash/core/check_inputs.sh"


tmp="${TEST_DIR_TMP}/check_arr_bcst"

print_section "${TEST_NAME}"

mkdir -p "${tmp}"


# 'check_arr_len_bcst' accepts lengths 0, 1, and 'n_req' and refuses any other
# length by name.
# shellcheck disable=SC2034  # Read by name by the helper under test.
arr_len_0=()
# shellcheck disable=SC2034  # Read by name by the helper under test.
arr_len_1=( a )
# shellcheck disable=SC2034  # Read by name by the helper under test.
arr_len_3=( a b c )
# shellcheck disable=SC2034  # Read by name by the helper under test.
arr_len_2=( a b )

rc=0
check_arr_len_bcst 3 arr_len_0 arr_len_1 arr_len_3 2> "${tmp}/ok.err" || rc=$?

if [[ "${rc}" -eq 0 && ! -s "${tmp}/ok.err" ]]; then
    record_pass "check_arr_len_bcst accepts lengths 0, 1, and n_req"
else
    record_fail "check_arr_len_bcst refused lengths 0, 1, or 3 (exit ${rc})"
fi

rc=0
check_arr_len_bcst 3 arr_len_1 arr_len_2 2> "${tmp}/bad.err" || rc=$?

if [[
    "${rc}" -eq 1
        && "$(< "${tmp}/bad.err")" \
            == *"array 'arr_len_2' has length '2', but expected 0, 1, or 3."*
]]; then
    record_pass "check_arr_len_bcst refuses length 2 against n_req 3"
else
    record_fail \
        "check_arr_len_bcst did not refuse length 2 (exit ${rc}):" \
        "$(< "${tmp}/bad.err")"
fi


# 'expand_arr_bcst' refuses a wrong length and repeats a single value to
# 'n_req', leaving an empty array empty.
arr_one=( x )
arr_none=()
# shellcheck disable=SC2034  # Read by name by the helper under test.
arr_two=( a b )

rc=0
expand_arr_bcst 3 arr_one arr_two 2> "${tmp}/exp_bad.err" || rc=$?

if [[ "${rc}" -eq 1 && "${#arr_one[@]}" -eq 1 ]]; then
    record_pass "expand_arr_bcst refuses length 2 before expanding anything"
else
    record_fail \
        "expand_arr_bcst did not refuse length 2 (exit ${rc}," \
        "arr_one has ${#arr_one[@]} elements)"
fi

rc=0
expand_arr_bcst 3 arr_one arr_none 2> "${tmp}/exp_ok.err" || rc=$?

if [[
    "${rc}" -eq 0
        && "${arr_one[*]}" == "x x x"
        && "${#arr_none[@]}" -eq 0
]]; then
    record_pass "expand_arr_bcst repeats one value to n_req and keeps empty"
else
    record_fail \
        "expand_arr_bcst gave '${arr_one[*]}' and ${#arr_none[@]} elements" \
        "(exit ${rc})"
fi

finish
