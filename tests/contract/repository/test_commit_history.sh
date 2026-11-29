#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_commit_history.sh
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

TEST_NAME="commit-message history"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


# The first commit the rules of 'docs/standards/commits_and_issues.md' hold
# for: every commit from it to 'HEAD' must pass, so a message that bypassed the
# hook still fails here. After the history rewrite of #107 the check starts
# from the root.
readonly START="f6157ac"
readonly OUT_DIR="${TEST_DIR_OUT}/current_inventory"
readonly COUNTS="${OUT_DIR}/commit_history_counts.txt"
readonly LOG="${OUT_DIR}/commit_history_findings.txt"

mkdir -p "${OUT_DIR}"
cd "${ROOT_REPO}"

print_section "${TEST_NAME}"

if ! git merge-base --is-ancestor "${START}" HEAD 2> /dev/null; then
    record_fail "start commit ${START} is not an ancestor of HEAD"
    finish
    exit 1
fi

rc=0
"${TEST_PYTHON}" -m dev.audit.commit_message --root . \
    --range "${START}^..HEAD" \
    > "${COUNTS}" 2> "${LOG}" \
    || rc=$?

n_want="$(git rev-list --count "${START}^..HEAD")"
n_seen=""
n_failed=""

while IFS='|' read -r kind number; do
    case "${kind}" in
        inspected)
            n_seen="${number}"
            ;;

        failed)
            n_failed="${number}"
            ;;
    esac
done < "${COUNTS}"

# The checker must have read every commit in the range, or a range that
# silently matched nothing would pass.
if [[ "${n_seen}" == "${n_want}" && "${n_want}" -gt 0 ]]; then
    record_pass "checked all ${n_want} commits from ${START} to HEAD"
else
    record_fail "checked '${n_seen}' commits; the range holds ${n_want}"
fi

if [[ "${rc}" -eq 0 && "${n_failed}" == "0" ]]; then
    record_pass "every commit message from ${START} to HEAD passes"
else
    record_fail \
        "${n_failed:-?} commit message(s) fail; see $(print_relpath "${LOG}")"
fi

finish
