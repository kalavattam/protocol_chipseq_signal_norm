#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_cli_text_streams.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="CLI text streams"

# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../support/test_helpers.sh"


# Run a console command with one environment setting and a file on standard
# input. Leaves the status in 'rc', and the streams in 'fil_out' and 'fil_err'.
function run_cli_stream() {
    local setting="${1:?}"
    local fil_std="${2:?}"
    shift 2

    rc=0
    env "${setting}" PYTHONPATH="${ROOT_REPO}/src" "$@" \
        < "${fil_std}" \
        > "${fil_out}" \
        2> "${fil_err}" \
        || rc=$?
}


# Check that the last run ended with status 2, nothing on standard output, and
# one 'error(<cmd>.py::main): ' line that holds the given text.
function assert_refused() {
    local label="${1:?}"
    local cmd="${2:?}"
    local needle="${3:?}"
    local line=""
    local n_line=""

    n_line="$(wc -l < "${fil_err}")"
    line="$(head -n 1 "${fil_err}")"

    if [[
        "${rc}" -eq 2
            && "${n_line}" -eq 1
            && ! -s "${fil_out}"
            && "${line}" == "error(${cmd}.py::main): "*
            && "${line}" == *"${needle}"*
    ]]; then
        record_pass "${label}: status 2 and one error line"
    else
        record_fail "${label}: status ${rc}, ${n_line// /} line(s): ${line}"
    fi
}


# Check that the last run ended with status 0 and no message, and that a file
# holds the expected bytes.
function assert_written() {
    local label="${1:?}"
    local fil_exp="${2:?}"
    local fil_obs="${3:?}"

    if [[ "${rc}" -ne 0 || -s "${fil_err}" ]]; then
        record_fail "${label}: status ${rc}: $(tail -n 1 "${fil_err}")"
    elif ! cmp -s "${fil_exp}" "${fil_obs}"; then
        record_fail "${label}: the output is not as expected"
    else
        record_pass "${label}: status 0 and the expected bytes"
    fi
}


dir_fix="${ROOT_REPO}/tests/fixtures/utilities/stream"
dir_tmp="${TEST_DIR_TMP}/cli_text_streams"

bdg_byte="${dir_fix}/bad_byte.bedGraph"
bdg_name="${dir_fix}/non_ascii.bedGraph"
bdg_path="${dir_fix}/"$'path_\303\251.bedGraph'
tbl_crlf="${dir_fix}/crlf_note.tsv"

bdg_out="${dir_tmp}/out.bedGraph"
bdg_none="${dir_tmp}/none.bedGraph"
fil_out="${dir_tmp}/run.out"
fil_err="${dir_tmp}/run.err"

txt_err="can't encode character"
rc=0


print_section "${TEST_NAME}"

require_files_nonempty \
    "${bdg_byte}" \
    "${bdg_name}" \
    "${bdg_path}" \
    "${tbl_crlf}" || {
    finish
    exit 1
}

mkdir -p "${dir_tmp}"
rm -f "${bdg_out}" "${bdg_none}"


# In the C locale, Python keeps a byte that is not UTF-8 when it reads standard
# input. A UTF-8 file cannot hold it, but standard output gives it back.
run_cli_stream LC_ALL=C "${bdg_byte}" \
    merge_bins_bdg --fil_in - --fil_out "${bdg_none}"
assert_refused "bad byte to a file" merge_bins_bdg "${txt_err}"

if [[ -e "${bdg_none}" ]]; then
    record_fail "bad byte to a file: a refused run left its output file"
else
    record_pass "bad byte to a file: no output file"
fi

run_cli_stream LC_ALL=C "${bdg_byte}" merge_bins_bdg --fil_in - --fil_out -
assert_written "bad byte to a stream" "${bdg_byte}" "${fil_out}"

run_cli_stream LC_ALL=C "${bdg_byte}" sum_bdg -
assert_written \
    "bad byte to a table" \
    <(printf '%s\t%s\n' path total - 3) \
    "${fil_out}"


# An ASCII standard output cannot hold a letter from outside ASCII, whether it
# is in a track or in a table. A file is UTF-8 in any case.
run_cli_stream PYTHONIOENCODING=ascii /dev/null \
    merge_bins_bdg --fil_in "${bdg_name}" --fil_out "${bdg_out}"
assert_written "non-ASCII name to a file" "${bdg_name}" "${bdg_out}"

run_cli_stream PYTHONIOENCODING=ascii /dev/null \
    merge_bins_bdg --fil_in "${bdg_name}" --fil_out -
assert_refused "non-ASCII name to a stream" merge_bins_bdg "${txt_err}"

run_cli_stream PYTHONIOENCODING=ascii /dev/null sum_bdg "${bdg_path}"
assert_refused "non-ASCII path to a table" sum_bdg "${txt_err}"


# Standard input keeps the carriage return of a CRLF line ending, so the last
# cell of a row holds a line break that no table can.
run_cli_stream LC_ALL=C "${tbl_crlf}" relativize_scaling_factors --fil_in -
assert_refused \
    "CRLF table on standard input" \
    relativize_scaling_factors \
    "line 1 in '-' has a tab or line break in field 4."

finish "$@"
