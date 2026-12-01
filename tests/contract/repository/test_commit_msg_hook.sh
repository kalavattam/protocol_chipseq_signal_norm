#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_commit_msg_hook.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1

TEST_NAME="commit-msg hook"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


readonly HOOK="${ROOT_REPO}/dev/hooks/commit-msg"
readonly DIR_FIX="${ROOT_REPO}/tests/fixtures/commit_message"

cd "${ROOT_REPO}"

print_section "${TEST_NAME}"

# The hook hands the message to 'env_protocol' through Mamba or Conda, so a
# host with neither cannot run it.
if
    ! command -v mamba > /dev/null 2>&1 \
        && ! command -v conda > /dev/null 2>&1
then
    record_skip "commit-msg hook: neither 'mamba' nor 'conda' is in PATH"
    finish
    exit 0
fi

n_seen=0

# Run the hook on every fixture message: each accepted one must pass and each
# rejected one must fail.
for verdict in accepted rejected; do
    for fil_msg in "${DIR_FIX}/${verdict}"/*.txt; do
        [[ -f "${fil_msg}" ]] || continue

        n_seen=$(( n_seen + 1 ))
        rc=0
        sh "${HOOK}" "${fil_msg}" > /dev/null 2>&1 || rc=$?

        if [[
            ( "${verdict}" == "accepted" && "${rc}" -eq 0 )
                || ( "${verdict}" == "rejected" && "${rc}" -eq 1 )
        ]]; then
            record_pass "commit-msg ${verdict}: ${fil_msg##*/} (status ${rc})"
        else
            record_fail "commit-msg ${verdict}: ${fil_msg##*/} (status ${rc})"
        fi
    done
done

# Twenty messages are authored in the recipe; fewer means the glob or the
# recipe went wrong and the loop above checked less than it claims.
if [[ "${n_seen}" -eq 20 ]]; then
    record_pass "commit-msg hook ran on all 20 fixture messages"
else
    record_fail "commit-msg hook ran on ${n_seen} fixture messages, not 20"
fi

finish
