#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_help_alias_inventory.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="help alias inventory"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


# The paths the protected inventory covers. Its producer reads only the current
# diff when given no paths, so the set is recorded here and passed explicitly.
# A wider set is a later decision; changing it changes the committed file too.
arr_pth=(
    bin/execute_calculate_scaling_factor.sh
    bin/execute_compute_signal.sh
    bin/submit_calculate_scaling_factor.sh
    bin/submit_compute_signal.sh
    install/scripts/install_envs_entrypoint.sh
    lib/bash/help/help_compress_remove_files.sh
    lib/bash/help/help_execute_calculate_scaling_factor.sh
    lib/bash/help/help_install_envs.sh
    lib/bash/help/help_submit_calculate_scaling_factor.sh
    tests/support/fixture_helpers.sh
    tests/support/test_helpers.sh
)
n_row=153

fil_inv="${ROOT_REPO}/dev/audit/help_alias_inventory.json"
dir_log="${TEST_DIR_LOG}/help_alias_inventory"
fil_new="${dir_log}/inventory.json"
log_run="${dir_log}/producer.log"

mkdir -p "${dir_log}"

print_section "${TEST_NAME}"

# Regenerate the inventory into scratch from the recorded paths.
if
    ! (
        cd "${ROOT_REPO}"
        PYTHONDONTWRITEBYTECODE=1 "${TEST_PYTHON}" -m dev.audit.help_aliases \
            --root "${ROOT_REPO}" \
            --inventory-output "${fil_new}" \
            "${arr_pth[@]}"
    ) > "${log_run}" 2>&1
then
    record_fail "the alias inventory producer failed; see ${log_run}"
    finish
    exit $?
fi

# The regenerated inventory covers every recorded path and the expected rows,
# so a byte match below cannot pass on an empty or partial run.
n_pth_new="$(grep -o '"path": "[^"]*"' "${fil_new}" | sort -u | wc -l)"
n_row_new="$(grep -c '"logical_option":' "${fil_new}" || true)"

if [[
    "${n_pth_new}" -eq "${#arr_pth[@]}"
        && "${n_row_new}" -eq "${n_row}"
]]; then
    record_pass \
        "regenerated inventory has ${n_row} rows over ${#arr_pth[@]} paths"
else
    record_fail \
        "regenerated inventory has ${n_row_new} rows over ${n_pth_new}" \
        "paths, expected ${n_row} over ${#arr_pth[@]}"
fi

if cmp -s "${fil_inv}" "${fil_new}"; then
    record_pass "committed alias inventory matches its producer byte for byte"
else
    record_fail \
        "committed alias inventory differs from its producer; regenerate it" \
        "with 'python -m dev.audit.help_aliases --inventory-output' on the" \
        "recorded paths"
    diff -u "${fil_inv}" "${fil_new}" | sed -n '1,40p' >&2 || true
fi

finish
