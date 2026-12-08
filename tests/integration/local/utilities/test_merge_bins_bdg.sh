#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_merge_bins_bdg.sh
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

TEST_NAME="merge_bins_bdg.py smoke"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../../support/test_helpers.sh"


dir_tmp="${TEST_DIR_TMP}/merge_bins_bdg"
dir_log="${TEST_DIR_LOG}/merge_bins_bdg"

scr="${ROOT_REPO}/src/protocol_chipseq_signal_norm/cli/merge_bins_bdg.py"
dir_fix="${ROOT_REPO}/tests/fixtures/compute_signal/bedgraph/merge_bins"
dir_exp="${ROOT_REPO}/tests/fixtures/compute_signal/expected/merge_bins"
in_exact="${dir_fix}/exact.bedGraph"
exp_exact="${dir_exp}/exact.bedGraph"
obs_exact="${dir_tmp}/exact.observed.bedGraph"
in_round="${dir_fix}/round.bedGraph"
exp_round="${dir_exp}/round.bedGraph"
obs_round="${dir_tmp}/round.observed.bedGraph"
bad_input="${dir_fix}/malformed.bedGraph"
in_blank="${dir_fix}/blank_line.bedGraph"
log_env_rslv="${dir_log}/resolve_env_python.log"
log_help="${dir_log}/help.log"
log_exact="${dir_log}/exact_stdin_stdout.log"
log_round="${dir_log}/round_file_output.log"
log_bad="${dir_log}/malformed_input.log"
log_blank="${dir_log}/blank_line.log"


print_section "${TEST_NAME}"

mkdir -p "${dir_tmp}" "${dir_log}"

require_files_nonempty \
    "${in_exact}" \
    "${exp_exact}" \
    "${in_round}" \
    "${exp_round}" \
    "${bad_input}" \
    "${in_blank}" || {
    finish
    exit $?
}

require_env_project env_nam || {
    finish
    exit $?
}

if [[ -n "${CONDA_DEFAULT_ENV:-}" && "${CONDA_DEFAULT_ENV}" != "base" ]]; then
    if
        ! py="$(find_python)"
    then
        record_fail "active project environment has no python/python3 on PATH"
        finish
        exit $?
    fi

    arr_py_cmd=( "${py}" )
else
    if
        run_capture \
            "resolve env python" \
            "${log_env_rslv}" \
            conda run -n "${env_nam}" python -c \
                'import sys; print(sys.executable)'
    then
        IFS= read -r py < "${log_env_rslv}"
    else
        record_fail \
            "failed to resolve python from '${env_nam}'; see" \
            "$(print_relpath "${log_env_rslv}")"
        finish
        exit $?
    fi

    if [[ -z "${py}" || ! -x "${py}" ]]; then
        record_fail \
            "resolved python is not executable; see" \
            "$(print_relpath "${log_env_rslv}")"
        finish
        exit $?
    fi

    arr_py_cmd=( "${py}" )
fi

if
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONPYCACHEPREFIX="${TEST_DIR_OUT}/pycache" \
    PYTHONPATH="${ROOT_REPO}/src" \
    run_capture \
        "merge_bins_bdg help" \
        "${log_help}" \
        "${arr_py_cmd[@]}" "${scr}" --help
then
    record_pass "merge_bins_bdg.py --help exits successfully"
    assert_pattern_found \
        "${log_help}" \
        'Usage:' \
        "merge_bins_bdg.py help includes Usage"
else
    record_fail "merge_bins_bdg.py --help failed; see $(print_relpath "${log_help}")"
fi

if
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONPYCACHEPREFIX="${TEST_DIR_OUT}/pycache" \
    PYTHONPATH="${ROOT_REPO}/src" \
    run_capture \
        "merge_bins_bdg exact stdin stdout" \
        "${log_exact}" \
        "${arr_py_cmd[@]}" "${scr}" -fi - -fo - < "${in_exact}"
then
    cp "${log_exact}" "${obs_exact}"
    assert_files_equal \
        "${obs_exact}" \
        "${exp_exact}" \
        "merge_bins_bdg.py exact stdin/stdout output"
else
    record_fail \
        "merge_bins_bdg.py exact stdin/stdout failed; see" \
        "$(print_relpath "${log_exact}")"
fi

if
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONPYCACHEPREFIX="${TEST_DIR_OUT}/pycache" \
    PYTHONPATH="${ROOT_REPO}/src" \
    run_capture \
        "merge_bins_bdg rounded file output" \
        "${log_round}" \
        "${arr_py_cmd[@]}" "${scr}" \
            -fi "${in_round}" \
            -fo "${obs_round}" \
            --dp 3
then
    assert_files_equal \
        "${obs_round}" \
        "${exp_round}" \
        "merge_bins_bdg.py rounded file output"
else
    record_fail \
        "merge_bins_bdg.py rounded file output failed; see" \
        "$(print_relpath "${log_round}")"
fi

if
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONPYCACHEPREFIX="${TEST_DIR_OUT}/pycache" \
    PYTHONPATH="${ROOT_REPO}/src" \
    run_capture \
        "merge_bins_bdg malformed input" \
        "${log_bad}" \
        "${arr_py_cmd[@]}" "${scr}" -fi "${bad_input}" -fo -
then
    record_fail "merge_bins_bdg.py malformed input unexpectedly succeeded"
else
    record_pass "merge_bins_bdg.py malformed input exits nonzero"
    assert_pattern_found \
        "${log_bad}" \
        'Malformed bedGraph line' \
        "merge_bins_bdg.py malformed input reports parser error"
fi

# Give the blank-line run a new folder of its own, so a file left by an earlier
# run cannot stand in for one left by this run.
dir_blank="$(mktemp -d "${dir_tmp}/blank_line.XXXXXX")"
obs_blank="${dir_blank}/blank_line.observed.bedGraph"

if
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONPYCACHEPREFIX="${TEST_DIR_OUT}/pycache" \
    PYTHONPATH="${ROOT_REPO}/src" \
    run_capture \
        "merge_bins_bdg blank line" \
        "${log_blank}" \
        "${arr_py_cmd[@]}" "${scr}" -fi "${in_blank}" -fo "${obs_blank}"
then
    record_fail "merge_bins_bdg.py blank line unexpectedly succeeded"
else
    rc_blank=$?

    if [[ "${rc_blank}" -eq 2 ]]; then
        record_pass "merge_bins_bdg.py blank line exits 2"
    else
        record_fail "merge_bins_bdg.py blank line exited ${rc_blank}, not 2"
    fi

    msg_blank="line 4 in '${in_blank}' is blank; blank lines are not allowed."
    assert_file_exact_line \
        "${log_blank}" \
        "error(merge_bins_bdg.py::main): ${msg_blank}" \
        "merge_bins_bdg.py blank line reports the approved message"

    # Output is written to a temporary file and renamed only on success, so a
    # refused input leaves the run's own folder empty.
    if [[ -z "$(ls -A "${dir_blank}")" ]]; then
        record_pass "merge_bins_bdg.py blank line leaves no output file"
    else
        record_fail "merge_bins_bdg.py blank line left a file in '${dir_blank}'"
    fi
fi


finish
