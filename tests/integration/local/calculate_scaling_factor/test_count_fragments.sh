#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_count_fragments.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="scaling-factor fragment counts and lengths"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../../support/test_helpers.sh"

# Source the workflow under test and the helpers that it calls.
# shellcheck source=lib/bash/core/source_helpers.sh
source "${ROOT_REPO}/lib/bash/core/source_helpers.sh"
source_helpers "${ROOT_REPO}/lib/bash" \
    calculate_scaling_factor \
    check_inputs \
    check_numbers \
    format_outputs


# Compare one command's output with the text expected of it.
function check_out() {
    local label="${1:-}"
    local exp="${2:-}"
    local out
    shift 2

    out="$("$@" 2> "${fil_err}")" || out="failed: $(< "${fil_err}")"

    if [[ "${out}" == "${exp}" ]]; then
        record_pass "${label}"
    else
        record_fail "${label}: expected '${exp}', got '${out}'"
    fi
}


# Check that one command fails and prints one message.
function check_err() {
    local label="${1:-}"
    local msg="${2:-}"
    shift 2

    if "$@" > /dev/null 2> "${fil_err}"; then
        record_fail "${label}: the command succeeded"
    elif grep -qF -- "${msg}" "${fil_err}"; then
        record_pass "${label}"
    else
        record_fail "${label}: unexpected message '$(< "${fil_err}")'"
    fi
}


dir_fix="${ROOT_REPO}/tests/fixtures"
dir_cls="${dir_fix}/compute_signal"
dir_siq="${dir_fix}/calculate_scaling_factor"

dir_tmp="${TEST_DIR_TMP}/count_fragments"
fil_err="${dir_tmp}/stderr.txt"

# Global variables that the functions under test read.
ref_fa="${dir_cls}/reference/classes.fa"
len_def=""
threads=1

# The mean length of the paired-end fragments: 708 bases over 9.
len_cls="78.66666666666667"

print_section "${TEST_NAME}"

mkdir -p "${dir_tmp}"

require_files_nonempty \
    "${ref_fa}" \
    "${dir_cls}/bam/pe/classes.bam" \
    "${dir_cls}/cram/se/classes.cram" \
    "${dir_siq}/metadata/measurements_siqchip_no_length.tsv" \
        || {
            finish
            exit $?
        }


# The paired-end library holds each class of record. Its nine fragments include
# the pair of length 1 and the duplicates, but not the pair of length 0 or any
# secondary, supplementary, or QC-fail record. Each file is read with one
# thread, and in windows with four.
for fmt in bam cram; do
    for threads in 1 4; do
        check_out \
            "PE ${fmt} count and length, ${threads} thread(s)" \
            $'9\t'"${len_cls}" \
            _get_frg_stats \
                "${threads}" "${dir_cls}/${fmt}/pe/classes.${fmt}" pe

        check_out \
            "SE ${fmt} count and length, ${threads} thread(s)" \
            $'5\t10' \
            _get_frg_stats \
                "${threads}" "${dir_cls}/${fmt}/se/classes.${fmt}" se
    done
done

threads=1
bam_pe="${dir_cls}/bam/pe/classes.bam"
bam_se="${dir_cls}/bam/se/classes.bam"

check_err \
    "a layout other than 'pe' or 'se' is refused" \
    "must be 'pe' or 'se': 'auto'" \
    _get_frg_stats 1 "${bam_pe}" auto

check_err \
    "a thread count of 0 is refused" \
    "must be a positive integer: '0'" \
    _get_frg_stats 0 "${bam_pe}" pe


# CRAM is decoded with the reference that is given, not with the one that its
# header names.
ref_fa="${dir_cls}/reference/tiny.fa"
check_err \
    "a CRAM file is not counted with another reference" \
    "failed while counting fragments" \
    _get_frg_stats 1 "${dir_cls}/cram/pe/classes.cram" pe

ref_fa=""
check_err \
    "a CRAM file is not counted without a reference" \
    "ref_fa" \
    _get_frg_stats 1 "${dir_cls}/cram/pe/classes.cram" pe


# A given value is kept, and the other one is derived.
check_out \
    "both values are derived" \
    $'9\t'"${len_cls}"$'\tpe' \
    _get_dep_len "${bam_pe}"

check_out \
    "a given depth is kept" \
    $'4\t'"${len_cls}"$'\tpe' \
    _get_dep_len "${bam_pe}" 4

check_out \
    "a given length is kept" \
    $'9\t150\tpe' \
    _get_dep_len "${bam_pe}" "" 150

check_out \
    "a file is not read when both values are given" \
    $'4\t150\t' \
    _get_dep_len "${dir_tmp}/missing.bam" 4 150


# The alignments of a single-end library do not give its fragment length.
check_err \
    "a single-end length needs 'len_def'" \
    "Set global variable 'len_def'" \
    _get_dep_len "${bam_se}"

len_def=200
check_out \
    "a single-end length comes from 'len_def'" \
    $'5\t200\tse' \
    _get_dep_len "${bam_se}"

check_out \
    "'len_def' does not replace a paired-end length" \
    $'9\t'"${len_cls}"$'\tpe' \
    _get_dep_len "${bam_pe}"

# shellcheck disable=SC2034  # Read by the function under test.
len_def=0
check_err \
    "a 'len_def' of 0 is refused" \
    "must be a positive number: '0'" \
    _get_dep_len "${bam_se}"


# Without fragments there is a count, but no mean length. The reads of the
# single-end library are in no pair.
# shellcheck disable=SC2034  # Read by the function under test.
aln_typ=pe
check_out \
    "a count of 0 is returned" \
    $'0\tNA\tpe' \
    _get_dep_len "${bam_se}" "" NA

check_err \
    "a length cannot be derived without fragments" \
    "holds no paired-end fragments" \
    _get_dep_len "${bam_se}"


# siQ-ChIP takes a length that the metadata lacks from the alignment file, with
# all its digits: 2.7 / 72.5 x 20 / (300 - 20) x 20 / 78.66666666666667. The
# metadata row is found by file name.
fil_ip="${dir_tmp}/IP_WT_G1_Hho1_6336.sc.bam"
fil_in="${dir_siq}/bam/pe/in_WT_G1_Hho1_6336.sc.bam"
fil_out="${dir_tmp}/derived.siq.tsv"
fil_log="${TEST_DIR_LOG}/count_fragments_siq.log"

rm -f -- "${fil_ip}" "${fil_ip}.bai" "${fil_out}.part.000000"
ln -s "${bam_pe}" "${fil_ip}"
ln -s "${bam_pe}.bai" "${fil_ip}.bai"

if
    run_capture \
        "siQ-ChIP lengths from the alignment files" \
        "${fil_log}" \
        "${BASH}" "${ROOT_REPO}/bin/submit_calculate_scaling_factor.sh" \
            --env_nam "${CONDA_DEFAULT_ENV:-env_protocol}" \
            --dir_scr "${ROOT_REPO}/bin" \
            --threads 1 \
            --mode siq \
            --csv_mip "${fil_ip}" \
            --csv_min "${fil_in}" \
            --fil_out "${fil_out}" \
            --idx_out 0 \
            --tbl_met "${dir_siq}/metadata/measurements_siqchip_no_length.tsv" \
            --cfg_met "${ROOT_REPO}/data/raw/docs/parse_metadata_siqchip.yml" \
            --eqn 6nd \
            --dir_eo "${dir_tmp}" \
            --nam_job count_fragments
then
    record_pass "siQ-ChIP derives its lengths from the alignment files"
else
    record_fail \
        "siQ-ChIP did not derive its lengths; see" \
        "$(print_relpath "${fil_log}")"
fi

assert_file_exact_line \
    "${fil_out}.part.000000" \
    "$(
        printf '%s\t' \
            "${fil_ip}" "${fil_in}" 0.0006762962344493614 6nd 2.7 72.5 300 20
        printf '%s\t%s\t%s\t%s' 9 2 "${len_cls}" 20
    )" \
    "the factor uses the derived depth and length in full"

finish
