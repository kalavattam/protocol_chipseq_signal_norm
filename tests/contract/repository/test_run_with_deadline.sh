#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_run_with_deadline.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="run with deadline"

# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"

print_section "${TEST_NAME}"

# A command that outlives its deadline ends with status 124, with its children,
# well before the children would have finished on their own.
rc=0
sec_beg="${SECONDS}"
TEST_DEADLINE=1 \
run_with_deadline \
    xargs -P 2 -n 1 sleep <<< "37 37" 2> /dev/null || rc=$?
sec_run=$(( SECONDS - sec_beg ))
n_left="$(pgrep -f -x 'sleep 37' | wc -l | tr -d ' ' || true)"

if [[ "${rc}" -eq 124 && "${sec_run}" -lt 20 && "${n_left}" -eq 0 ]]; then
    record_pass "a stalled process tree ends with status 124 and no survivors"
else
    record_fail \
        "a stalled process tree gave status ${rc} after ${sec_run} s with" \
        "${n_left} 'sleep' processes left; expected 124, under 20 s, and 0"
fi

# A command that finishes in time keeps its own status, with or without a
# deadline.
rc=0
TEST_DEADLINE=10 \
run_with_deadline \
    false || rc=$?

if [[ "${rc}" -eq 1 ]]; then
    record_pass "a command inside its deadline keeps its exit status"
else
    record_fail "a command inside its deadline gave status ${rc}, expected 1"
fi

rc=0
run_with_deadline false || rc=$?

if [[ "${rc}" -eq 1 ]]; then
    record_pass "a command with no deadline runs directly"
else
    record_fail "a command with no deadline gave status ${rc}, expected 1"
fi

finish
