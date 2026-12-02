#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: make.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


# Require Bash >= 4.4 before doing any work.
if [[ -z "${BASH_VERSION:-}" ]]; then
    echo "error(make.sh):" \
        "this script must be run under Bash >= 4.4." >&2
    exit 1
elif ((
    BASH_VERSINFO[0] < 4
        || ( BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 4 )
)); then
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "this script requires Bash >= 4.4; current version is" \
        "'${BASH_VERSION}'." >&2
    exit 1
fi

# Run in safe mode, exiting on errors, unset variables, and pipe failures.
set -euo pipefail


# Resolve paths relative to 'tests/fixtures'.
dir_scr="$(cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd)"
dir_fix="${dir_scr}"

# Source shared fixture-generation helpers.
# shellcheck source=tests/support/fixture_helpers.sh
source "${dir_scr}/../../support/fixture_helpers.sh"

# Declare every generated path up front. 'conda/' is a stub Conda base, with
# the 'conda' stub in 'bin/' and the hook stub where 'handle_env' sources it.
# 'tool/' stands in for the environment's 'bin/', which the hook stub puts
# first on 'PATH' when it activates 'env_protocol'. 'bam/' and 'metadata/' hold
# placeholder inputs, since a dry run only checks that its inputs exist.
dir_cda="${dir_fix}/conda"
dir_tol="${dir_fix}/tool"
dir_bam="${dir_fix}/bam"
dir_mta="${dir_fix}/metadata"

fil_cda="${dir_cda}/bin/conda"
fil_hok="${dir_cda}/etc/profile.d/conda.sh"

bam_mip="${dir_bam}/IP_placeholder.sc.bam"
bam_min="${dir_bam}/in_placeholder.sc.bam"
tbl_met="${dir_mta}/measurements_placeholder.tsv"

# Name each program the three drivers' tool checks look for in the environment.
arr_tol=(
    calculate_scaling_factor_siqchip
    calculate_scaling_factor_spike
    compute_signal
    compute_signal_ratio
    parse_metadata_siqchip
    samtools
    wget
)

arr_fil_tol=( "${arr_tol[@]/#/${dir_tol}/}" )


# Remove stale outputs so regeneration is idempotent.
rm_files \
    "${dir_fix}" \
    "${fil_cda}" \
    "${fil_hok}" \
    "${arr_fil_tol[@]}" \
    "${bam_mip}" \
    "${bam_min}" \
    "${tbl_met}"

mkdirs \
    "$(dirname "${fil_cda}")" \
    "$(dirname "${fil_hok}")" \
    "${dir_tol}" \
    "${dir_bam}" \
    "${dir_mta}"


# Install the Conda stubs. The hook stub is sourced, not run, so it is not made
# executable.
cp "${dir_scr}/stub_conda.sh" "${fil_cda}"
chmod +x "${fil_cda}"

cp "${dir_scr}/stub_conda_hook.sh" "${fil_hok}"

# Install one failing stub per tool. A dry run checks that each tool is on
# 'PATH' and must never run one, so each stub fails if it is ever called.
for fil_tol in "${arr_fil_tol[@]}"; do
    cp "${dir_scr}/stub_tool_fail.sh" "${fil_tol}"
    chmod +x "${fil_tol}"
done

# Write the placeholder inputs, each one line saying what it is.
for fil_inp in "${tbl_met}" "${bam_mip}" "${bam_min}"; do
    printf '%s\n' "placeholder: a dry run checks only that this file exists" \
        > "${fil_inp}"
done


succeed "generated environment-activation fixtures under ${dir_fix}"
