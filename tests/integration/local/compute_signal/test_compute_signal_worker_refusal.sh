#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_compute_signal_worker_refusal.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="compute-signal worker refusal"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../../support/test_helpers.sh"


bam_se="${ROOT_REPO}/tests/fixtures/compute_signal/bam/se/tiny_se.bam"

dir_tmp="${TEST_DIR_TMP}/compute_signal_worker_refusal"
bdg_out="${dir_tmp}/out.bedGraph"
fil_out="${dir_tmp}/run.out"
fil_err="${dir_tmp}/run.err"

txt_exp="error(compute_signal.py::main): the worker's input is bad"
rc=0


print_section "${TEST_NAME}"

require_env_project env_nam || {
    finish
    exit $?
}

require_files_nonempty "${bam_se}" || {
    finish
    exit $?
}

mkdir -p "${dir_tmp}"
rm -f "${bdg_out}"


# A refusal in a worker process must reach the user as it would from the main
# process: status 2 and one error line, with nothing else on either stream.
PYTHONPATH="${ROOT_REPO}/src" python3 \
    "${ROOT_REPO}/tests/support/run_refusing_worker.py" \
    --threads 2 \
    --fil_in "${bam_se}" \
    --siz_bin 10 \
    --fil_out "${bdg_out}" \
    > "${fil_out}" \
    2> "${fil_err}" \
    || rc=$?

if [[ "${rc}" -eq 2 ]]; then
    record_pass "a refusal in a worker exits with status 2"
else
    record_fail "a refusal in a worker exits with status ${rc}"
fi

if cmp -s <(printf '%s\n' "${txt_exp}") "${fil_err}"; then
    record_pass "standard error holds the one error line and nothing else"
else
    record_fail "standard error is not the one error line"
    sed -n '1,20p' "${fil_err}" >&2
fi

if [[ ! -s "${fil_out}" && ! -e "${bdg_out}" ]]; then
    record_pass "nothing on standard output, and no output file"
else
    record_fail "a refused run wrote to standard output or left its file"
fi

finish "$@"
