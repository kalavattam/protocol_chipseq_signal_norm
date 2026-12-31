#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_mask_help.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="help of the exclusion-mask options"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../support/test_helpers.sh"


# Print the help of one command: a driver in 'bin/', or a Python CLI. One driver
# keeps its full text behind '--details'.
function print_help() {
    local cmd="${1:-}"
    local opt="--help"

    if [[ "${cmd}" == "execute_compute_signal.sh" ]]; then opt="--details"; fi

    if [[ "${cmd}" == *.sh ]]; then
        "${TEST_BASH}" "${ROOT_REPO}/bin/${cmd}" "${opt}"
    else
        "${TEST_PYTHON}" -m "protocol_chipseq_signal_norm.cli.${cmd}" "${opt}"
    fi
}


# Check that the help of one command holds a text. Python help is indented and
# wrapped by the parser, so runs of whitespace count as one space.
function check_text() {
    local cmd="${1:-}"
    local text="${2:-}"
    local help

    help="$(tr -s '[:space:]' ' ' < "${dir_log}/${cmd}.log")"

    if [[ "${help}" == *"${text}"* ]]; then
        record_pass "${cmd}: '${text:0:60}'"
    else
        record_fail "${cmd}: no '${text}' in ${dir_log}/${cmd}.log"
    fi
}


dir_log="${TEST_DIR_LOG}/mask_help"

# One rule on '--chr_siz', in the same words wherever the option is.
rule="For BAM and CRAM input, the header decides which chromosomes a run has"
rule+=" and how long they are. '--chr_siz' only checks: it never adds a"
rule+=" chromosome, and never changes a track, a count, or a factor."

arr_cmd=(
    compute_signal
    compute_input_floor
    execute_compute_signal.sh
    submit_compute_signal.sh
    submit_convert_bam_bed.sh
    execute_calculate_scaling_factor.sh
    submit_calculate_scaling_factor.sh
)

print_section "${TEST_NAME}"

mkdir -p "${dir_log}"

for cmd in "${arr_cmd[@]}" compute_signal_ratio; do
    if ! print_help "${cmd}" > "${dir_log}/${cmd}.log" 2>&1; then
        record_fail "${cmd}: '--help' failed"
    fi

    check_text "${cmd}" "${rule}"
done

# Every command that makes signal or counts fragments takes the options, names
# the default mode, and says when it refuses or ignores one of them.
for cmd in "${arr_cmd[@]}"; do
    check_text "${cmd}" " -fm"
    check_text "${cmd}" "--fil_mask"
    check_text "${cmd}" " -mm"
    check_text "${cmd}" "How '--fil_mask' excludes its regions (default: "
    check_text "${cmd}" "). Refused without '--fil_mask'."
    check_text "${cmd}" " -cs"
    check_text "${cmd}" "Coordinates are 0-based and half-open"
done

# BED rows are pieces, the AWK code takes no mask, and given lengths describe
# all the DNA.
for cmd in compute_signal submit_convert_bam_bed.sh; do
    check_text "${cmd}" "one row per piece, not per fragment"
done

check_text submit_convert_bam_bed.sh "Refused with '--use_awk'"

for cmd in \
    execute_calculate_scaling_factor.sh \
    submit_calculate_scaling_factor.sh
do
    check_text "${cmd}" "They describe all the DNA"
done

# A factor is a bare number, so the help says where to look its mask up.
for cmd in \
    compute_signal \
    compute_signal_ratio \
    execute_compute_signal.sh \
    submit_compute_signal.sh
do
    check_text "${cmd}" "to compare with that of the scaling-factor table"
done


finish
