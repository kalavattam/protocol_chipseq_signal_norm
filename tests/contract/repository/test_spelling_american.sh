#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_spelling_american.sh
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

TEST_NAME="American spelling inventory"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


readonly OUT_DIR="${TEST_DIR_OUT}/current_inventory"
readonly COUNTS="${OUT_DIR}/spelling_american_counts.txt"

mkdir -p "${OUT_DIR}"
cd "${ROOT_REPO}"

print_section "${TEST_NAME}"

if
    ! "${TEST_PYTHON}" -m dev.audit.spelling_american --root . --counts \
        > "${COUNTS}"
then
    record_fail "the spelling checker failed to run"
    finish
    exit $?
fi

# The checker must have read every maintained file in its scope, counted the
# same way from Git, so a discovery change cannot pass as a clean inventory.
n_want=0

while IFS= read -r -d '' path; do
    [[ -f "${path}" ]] && n_want=$(( n_want + 1 ))
done < <(
    git ls-files -z --cached --others --exclude-standard -- \
        '*.py' '*.sh' '*.awk' '*.R' '*.md' \
        | sort -zu
)

n_seen=""
n_find=0

while IFS='|' read -r kind field _ n_rule; do
    case "${kind}" in
        inspected)
            n_seen="${field}"
            ;;

        advisory)
            n_find="${n_rule}"
            ;;
    esac
done < "${COUNTS}"

if [[ "${n_seen}" == "${n_want}" && "${n_want}" -gt 0 ]]; then
    record_pass "spelling checker inspected all ${n_want} maintained files"
else
    record_fail \
        "spelling checker inspected '${n_seen}' files; Git lists ${n_want}"
fi

# Every finding is a candidate a reader decides, so the count only warns.
if [[ "${n_find}" -gt 0 ]]; then
    record_warn \
        "SOURCE.SPELLING.AMERICAN: ${n_find} advisory British spelling(s)"
fi

finish
