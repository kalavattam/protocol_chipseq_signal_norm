#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_env_activation.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="driver environment activation"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../support/test_helpers.sh"


# Run one driver's dry run without and then with '--verbose'. Each run must
# activate 'env_protocol' in the driver's own shell and pass its tool check.
# Under '--verbose', 'handle_env' must also print which environment it
# activated.
function check_driver_env() {
    local nam="${1:-}"
    local -n ref_arg_drv="${2:-}"
    local vrb log rc
    local -a arr_cmd

    for vrb in false true; do
        log="${dir_log}/${nam}_verbose_${vrb}.log"
        arr_cmd=( "${arr_env[@]}" "${ref_arg_drv[@]}" )

        if [[ "${vrb}" == "true" ]]; then
            arr_cmd+=( --verbose )
        fi

        rc=0
        run_capture "${nam} verbose ${vrb}" "${log}" "${arr_cmd[@]}" || rc=$?

        if [[
            "${rc}" -eq 0
                && "$(< "${log}")" != *"is not in PATH"*
                && (
                    "${vrb}" == "false"
                        || "$(< "${log}")" == *"${msg_act}"*
                )
        ]]; then
            record_pass "${nam} dry run, verbose ${vrb}, activates the env"
        else
            record_fail \
                "${nam} dry run, verbose ${vrb}, did not activate the env" \
                "(exit ${rc}); see ${log}"
        fi
    done
}


# Define fixture, output, and log paths.
dir_fix="${ROOT_REPO}/tests/fixtures/env_activation"
dir_bin="${ROOT_REPO}/bin"

bam_mip="${dir_fix}/bam/IP_placeholder.sc.bam"
bam_min="${dir_fix}/bam/in_placeholder.sc.bam"
tbl_met="${dir_fix}/metadata/measurements_placeholder.tsv"
cfg_met="${ROOT_REPO}/data/raw/docs/parse_metadata_siqchip.yml"
tsv_dl="${ROOT_REPO}/tests/fixtures/download_fastqs/metadata/dry_pe.tsv"

tmp="${TEST_DIR_TMP}/env_activation"
dir_log="${TEST_DIR_LOG}/env_activation"

msg_act="environment 'env_protocol' activated successfully."

print_section "${TEST_NAME}"

require_files_nonempty \
    "${dir_fix}/conda/bin/conda" \
    "${dir_fix}/conda/etc/profile.d/conda.sh" \
    "${bam_mip}" \
    "${bam_min}" \
    "${tbl_met}" \
    "${tsv_dl}" || {
    finish
    exit $?
}

mkdir -p "${tmp}/scaling" "${tmp}/signal" "${tmp}/download" "${dir_log}"


# Run each driver with no environment active and with only the 'conda' stub and
# the system directories on 'PATH', so that it finds its tools only after it
# activates 'env_protocol' in its own shell.
arr_env=(
    env -i
        HOME="${tmp}"
        PATH="${dir_fix}/conda/bin:/usr/bin:/bin"
        SHELL="${TEST_BASH}"
        "${TEST_BASH}"
)

# shellcheck disable=SC2034  # Read by name by 'check_driver_env'.
arr_arg_scaling=(
    "${dir_bin}/execute_calculate_scaling_factor.sh"
        --dry_run
        --threads 1
        --max_job 1
        --mode siq
        --aln_typ auto
        --csv_mip "${bam_mip}"
        --csv_min "${bam_min}"
        --tbl_met "${tbl_met}"
        --cfg_met "${cfg_met}"
        --eqn 6nd
        --fil_out "${tmp}/scaling/scaling.siq.tsv"
        --dir_eo "${tmp}/scaling"
)

# shellcheck disable=SC2034  # Read by name by 'check_driver_env'.
arr_arg_signal=(
    "${dir_bin}/execute_compute_signal.sh"
        --dry_run
        --max_job 1
        --mode signal
        --csv_fil_in "${bam_mip}"
        --dir_out "${tmp}/signal"
        --dir_eo "${tmp}/signal"
)

# shellcheck disable=SC2034  # Read by name by 'check_driver_env'.
arr_arg_download=(
    "${dir_bin}/execute_download_fastqs.sh"
        --dry_run
        --threads 1
        --fil_in "${tsv_dl}"
        --dir_out "${tmp}/download"
        --dir_sym "${tmp}/download"
        --dir_eo "${tmp}/download"
)

check_driver_env scaling arr_arg_scaling
check_driver_env signal arr_arg_signal

# The download driver's only tool from the environment is 'wget', so a host
# 'wget' in the system directories would pass its check without activation.
if PATH="/usr/bin:/bin" command -v wget > /dev/null; then
    record_skip \
        "download: the host has 'wget' in '/usr/bin' or '/bin', so its" \
        "dry run cannot show activation"
else
    check_driver_env download arr_arg_download
fi

finish
