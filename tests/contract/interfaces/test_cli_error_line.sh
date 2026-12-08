#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_cli_error_line.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="CLI error line"

# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../support/test_helpers.sh"


# Run a console command that must refuse a missing input, and check that it
# exits 2 with one 'error(<cmd>.py::main): ' line naming what is missing.
function assert_error_line() {
    local cmd="${1:?}"
    local needle="${2:?}"
    local fil_err="${dir_tmp}/${cmd}.err"
    local rc=0
    local n_line=""
    local line=""
    shift 2

    PYTHONPATH="${ROOT_REPO}/src" "${cmd}" "$@" \
        > /dev/null \
        2> "${fil_err}" \
        || rc=$?
    n_line="$(wc -l < "${fil_err}")"
    line="$(head -n 1 "${fil_err}")"

    if [[
        "${rc}" -eq 2
            && "${n_line}" -eq 1
            && "${line}" == "error(${cmd}.py::main): "*
            && "${line}" == *"${needle}"*
    ]]; then
        record_pass "${cmd}: status 2 and one prefixed error line"
    else
        record_fail "${cmd}: status ${rc}, ${n_line// /} line(s): ${line}"
    fi
}


dir_tmp="${TEST_DIR_TMP}/cli_error_line"
mis="${dir_tmp}/missing"


print_section "${TEST_NAME}"

mkdir -p "${dir_tmp}"

assert_error_line add_coeffs_namespaced "${mis}.tsv" "${mis}.tsv"
assert_error_line calculate_scaling_factor_siqchip "'--mass_ip'" --eqn 5nd
assert_error_line calculate_scaling_factor_spike "'--main_ip'" \
    --coef fractional
assert_error_line compute_input_floor "${mis}.bam" \
    --mode frag --fil_in "${mis}.bam" --siz_bin 10 --siz_gen 1000
assert_error_line compute_pseudo "${mis}.bedGraph" \
    --fil_A "${mis}.bedGraph"
assert_error_line compute_pseudo_deeptools "${mis}.bedGraph" \
    --fil_A "${mis}.bedGraph"
assert_error_line compute_signal "${mis}.bam" \
    --fil_in "${mis}.bam" --fil_out "${dir_tmp}/signal.bedGraph.gz"
assert_error_line compute_signal_ratio "${mis}_A.bedGraph" \
    --fil_A "${mis}_A.bedGraph" \
    --fil_B "${mis}_B.bedGraph" \
    --fil_out "${dir_tmp}/ratio.bedGraph.gz"
assert_error_line merge_bins_bdg "${mis}.bedGraph" \
    --fil_in "${mis}.bedGraph" --fil_out "${dir_tmp}/merged.bedGraph"
assert_error_line parse_metadata_siqchip "${mis}.yaml" \
    --cfg "${mis}.yaml" --validate_cfg
assert_error_line relativize_scaling_factors "${mis}.tsv" \
    --fil_in "${mis}.tsv"
assert_error_line sum_bdg "${mis}.bedGraph" "${mis}.bedGraph"

finish "$@"
