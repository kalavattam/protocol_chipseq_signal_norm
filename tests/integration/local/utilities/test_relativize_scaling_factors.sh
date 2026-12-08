#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_relativize_scaling_factors.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.5, GPT-5.6);
# - Anthropic Claude Code (Opus 5.5).
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="relativize scaling factors"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../../support/test_helpers.sh"


function run_relativize_success() {
    local label="${1:-success}"
    local log="${2:-}"
    local tbl="${3:-}"
    shift 3

    if
        PYTHONPATH="${ROOT_REPO}/src" \
        run_capture \
            "relativize scaling factors ${label}" \
            "${log}" \
            "${arr_py_cmd[@]}" "${scr_rel}" --fil_in "${tbl}" "$@"
    then
        record_pass "relativize scaling factors ${label} exits 0"
    else
        record_fail \
            "relativize scaling factors ${label} failed; see" \
            "$(print_relpath "${log}")"
    fi
}


function run_relativize_failure() {
    local label="${1:-failure}"
    local log="${2:-}"
    local tbl="${3:-}"
    local patn="${4:-Error}"
    shift 4

    if
        ! PYTHONPATH="${ROOT_REPO}/src" \
        run_capture \
            "relativize scaling factors ${label}" \
            "${log}" \
            "${arr_py_cmd[@]}" "${scr_rel}" --fil_in "${tbl}" "$@"
    then
        assert_pattern_found \
            "${log}" \
            "${patn}" \
            "relativize scaling factors ${label}"
    else
        record_fail "relativize scaling factors ${label} unexpectedly passed"
    fi
}


scr_rel="${ROOT_REPO}/src/protocol_chipseq_signal_norm/cli/relativize_scaling_factors.py"

dir_tmp="${TEST_DIR_TMP}/relativize_scaling_factors"
dir_log="${TEST_DIR_LOG}/relativize_scaling_factors"

dir_fix="${ROOT_REPO}/tests/fixtures/calculate_scaling_factor/table/relativize"
tbl_spike="${dir_fix}/spike.tsv"
tbl_spike_gz="${dir_fix}/spike.tsv.gz"
tbl_siq="${dir_fix}/siq.tsv"
tbl_no_scl="${dir_fix}/missing_scaling.tsv"
tbl_no_sample="${dir_fix}/missing_sample.tsv"
tbl_ragged="${dir_fix}/ragged.tsv"
tbl_input_only="${dir_fix}/input_only.tsv"
tbl_quote="${dir_fix}/quote_sample.tsv"
tbl_has_scaled="${dir_fix}/has_scaled.tsv"

exp_spike="${dir_tmp}/spike.expected.tsv"
exp_spike_input="${dir_tmp}/spike_input.expected.tsv"
exp_siq="${dir_tmp}/siq.expected.tsv"
exp_quote="${dir_tmp}/quote_sample.expected.tsv"

pfx_err="error(relativize_scaling_factors.py::main): "

out_spike_no_input="${dir_log}/spike_no_input.tsv"
out_spike_gzip="${dir_log}/spike_gzip.tsv"
out_spike_with_input="${dir_log}/spike_with_input.tsv"
out_siq_preferred="${dir_log}/siq_preferred.tsv"
out_quote_sample="${dir_log}/quote_sample.tsv"

log_missing_scaling_column="${dir_log}/missing_scaling_column.err"
log_missing_sample_column="${dir_log}/missing_sample_column.err"
log_ragged_row="${dir_log}/ragged_row.err"
log_input_only="${dir_log}/input_only.err"
log_has_scaled="${dir_log}/has_scaled.err"


print_section "${TEST_NAME}"

rm -rf "${dir_tmp}"
mkdir -p "${dir_tmp}" "${dir_log}"

require_files_nonempty \
    "${scr_rel}" \
    "${tbl_spike}" \
    "${tbl_spike_gz}" \
    "${tbl_siq}" \
    "${tbl_no_scl}" \
    "${tbl_no_sample}" \
    "${tbl_ragged}" \
    "${tbl_input_only}" \
    "${tbl_quote}" \
    "${tbl_has_scaled}" || {
    finish
    exit $?
}

if [[ -n "${PYTHON:-}" ]]; then
    arr_py_cmd=( "${PYTHON}" )
elif py="$(find_python)"; then
    arr_py_cmd=( "${py}" )
else
    record_fail "python is available for relativize_scaling_factors.py"
    finish
    exit $?
fi

{
    printf 'sample\tspike\tscaled\tother\n'
    printf 'IP_a\t2\t0.5\ta\n'
    printf 'IP_b\t4\t1\tb\n'
    printf 'in_a\t10\t1\tc\n'
} > "${exp_spike}"

{
    printf 'sample\tspike\tscaled\tother\n'
    printf 'IP_a\t2\t0.5\ta\n'
    printf 'IP_b\t4\t1\tb\n'
    printf 'in_a\t10\t2.5\tc\n'
} > "${exp_spike_input}"

{
    printf 'sample\tsiq\tscaled\tspike\n'
    printf 'IP_a\t3\t0.5\t100\n'
    printf 'IP_b\t6\t1\t200\n'
} > "${exp_siq}"

{
    printf 'sample\tspike\tscaled\n'
    printf 'IP_a\t2\t0.5\n'
    printf '"IP_b\t4\t1\n'
} > "${exp_quote}"


run_relativize_success \
    spike_no_input \
    "${out_spike_no_input}" \
    "${tbl_spike}"

assert_files_equal \
    "${out_spike_no_input}" \
    "${exp_spike}" \
    "relativize scaling factors spike_no_input has expected TSV"

# A gzip copy of the same table gives the same output.
run_relativize_success \
    spike_gzip \
    "${out_spike_gzip}" \
    "${tbl_spike_gz}"

assert_files_equal \
    "${out_spike_gzip}" \
    "${exp_spike}" \
    "relativize scaling factors spike_gzip has expected TSV"

run_relativize_success \
    spike_with_input \
    "${out_spike_with_input}" \
    "${tbl_spike}" \
    --input

assert_files_equal \
    "${out_spike_with_input}" \
    "${exp_spike_input}" \
    "relativize scaling factors spike_with_input has expected TSV"

run_relativize_success \
    siq_preferred \
    "${out_siq_preferred}" \
    "${tbl_siq}"

assert_files_equal \
    "${out_siq_preferred}" \
    "${exp_siq}" \
    "relativize scaling factors siq_preferred has expected TSV"

run_relativize_failure \
    missing_scaling_column \
    "${log_missing_scaling_column}" \
    "${tbl_no_scl}" \
    "No supported scaling-factor column"

run_relativize_failure \
    missing_sample_column \
    "${log_missing_sample_column}" \
    "${tbl_no_sample}" \
    "missing required column 'sample'"

run_relativize_failure \
    ragged_row \
    "${log_ragged_row}" \
    "${tbl_ragged}" \
    "has 2 fields"

assert_file_exact_line \
    "${log_ragged_row}" \
    "${pfx_err}line 3 in '${tbl_ragged}' has 2 fields; the header has 3." \
    "relativize scaling factors ragged_row names the line"

assert_pattern_absent \
    "${log_ragged_row}" \
    "Traceback" \
    "relativize scaling factors ragged_row prints no traceback"

run_relativize_failure \
    input_only \
    "${log_input_only}" \
    "${tbl_input_only}" \
    "no IP samples"

assert_file_exact_line \
    "${log_input_only}" \
    "${pfx_err}Input TSV contains no IP samples to define scaling." \
    "relativize scaling factors input_only names the gap"

# A quote mark is part of a value, so the writer leaves it bare.
run_relativize_success \
    quote_sample \
    "${out_quote_sample}" \
    "${tbl_quote}"

assert_files_equal \
    "${out_quote_sample}" \
    "${exp_quote}" \
    "relativize scaling factors quote_sample writes the quote mark bare"

run_relativize_failure \
    has_scaled \
    "${log_has_scaled}" \
    "${tbl_has_scaled}" \
    "duplicate column names"

assert_file_exact_line \
    "${log_has_scaled}" \
    "${pfx_err}Output TSV has duplicate column names: '-'." \
    "relativize scaling factors has_scaled refuses a second scaled column"

assert_pattern_absent \
    "${log_has_scaled}" \
    "Traceback" \
    "relativize scaling factors has_scaled prints no traceback"


finish
