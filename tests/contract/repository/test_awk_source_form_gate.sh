#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_awk_source_form_gate.sh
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

TEST_NAME="AWK source-form gate"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


readonly OUT_DIR="${TEST_DIR_OUT}/current_inventory"
readonly COUNTS="${OUT_DIR}/awk_source_form_counts.txt"

mkdir -p "${OUT_DIR}"
cd "${ROOT_REPO}"

print_section "${TEST_NAME}"

# Status 1 means a blocking finding, which the counts below report; any other
# nonzero status means the checker itself failed.
rc=0
"${TEST_PYTHON}" -m dev.audit.awk_source_form --root . --counts \
    > "${COUNTS}" \
    || rc=$?

if (( rc > 1 )); then
    record_fail "AWK source-form checker failed with status ${rc}"
fi

# The checker must have inspected every maintained AWK file and every
# maintained Shell file that could call one: a discovery change that silently
# drops files would otherwise pass as clean. Count the same scope independently
# from Git.
n_want=0

while IFS= read -r -d '' path; do
    [[ -f "${path}" ]] || continue

    case "${path}" in
        *.awk | bin/*.sh | lib/bash/*.sh | install/scripts/*.sh | tests/*.sh)
            n_want=$(( n_want + 1 ))
            ;;
    esac
done < <(
    git ls-files -z --cached --others --exclude-standard -- '*.sh' '*.awk' \
        | sort -zu
)

n_seen=""
arr_warn=()

while IFS='|' read -r kind rule_id facet n_rule; do
    case "${kind}" in
        inspected)
            n_seen="${rule_id}"
            ;;

        blocking)
            record_fail "${rule_id} ${facet}: ${n_rule} blocking finding(s)"
            ;;

        advisory)
            arr_warn+=( "${rule_id} ${facet}: ${n_rule} advisory finding(s)" )
            ;;
    esac
done < "${COUNTS}"

if [[ "${n_seen}" == "${n_want}" && "${n_want}" -gt 0 ]]; then
    record_pass "AWK checker inspected all ${n_want} maintained files"
else
    record_fail \
        "AWK checker inspected '${n_seen}' files; Git lists ${n_want}"
fi

# Each advisory facet with findings left warns once with its count, so the
# migration's progress shows without one warning per finding. A facet whose
# count reaches zero moves to the blocking set.
for msg in "${arr_warn[@]}"; do
    record_warn "${msg}"
done

finish
