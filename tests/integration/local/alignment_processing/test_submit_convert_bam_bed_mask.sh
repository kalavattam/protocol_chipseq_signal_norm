#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_submit_convert_bam_bed_mask.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="BED conversion under an exclusion mask"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../../support/test_helpers.sh"


# Convert the BAM and CRAM files for one label. The BED files go to
# '<label>.out/' in the scratch folder, and everything that the run and its
# jobs say goes to '<label>.log'.
function run_convert() {
    local label="${1:-}"
    local dir_eo="${dir_tmp}/${label}.eo"
    local rc=0
    shift

    mkdir -p "${dir_eo}" "${dir_tmp}/${label}.out"

    run_capture \
        "BED conversion ${label}" \
        "${dir_tmp}/${label}.log" \
        "${TEST_BASH}" "${ROOT_REPO}/bin/submit_convert_bam_bed.sh" \
            --env_nam "${env_nam}" \
            --dir_scr "${ROOT_REPO}/bin" \
            --threads 1 \
            --dir_out "${dir_tmp}/${label}.out" \
            --dir_eo "${dir_eo}" \
            "$@" || rc=$?

    cat "${dir_eo}"/* >> "${dir_tmp}/${label}.log" 2> /dev/null || true

    return "${rc}"
}


# Check that one run succeeds and writes the BED file of 'mask.bam'.
function check_run() {
    local label="${1:-}"

    if
        run_convert "$@" \
            && [[ -s "${dir_tmp}/${label}.out/mask.bed.gz" ]]
    then
        record_pass "${label}: the run writes its BED file"
    else
        record_fail "${label}: no BED file; see ${dir_tmp}/${label}.log"
    fi
}


# Check that one run is refused with one message and writes no BED file.
function check_refused() {
    local label="${1:-}"
    local msg="${2:-}"
    shift 2

    if run_convert "${label}" "$@"; then
        record_fail "${label}: the run was not refused"
    elif [[ -n "$(ls -A "${dir_tmp}/${label}.out")" ]]; then
        record_fail "${label}: the refused run wrote an output"
    elif grep -qF -- "${msg}" "${dir_tmp}/${label}.log"; then
        record_pass "${label}: refused with its reason"
    else
        record_fail "${label}: no '${msg}' in ${dir_tmp}/${label}.log"
    fi
}


# Check that two runs wrote the same files with the same rows.
function check_same() {
    local msg="${1:-}"
    local one="${dir_tmp}/${2:-}.out"
    local two="${dir_tmp}/${3:-}.out"
    local fil nam
    local same=true

    for fil in "${one}"/*; do
        nam="$(basename "${fil}")"

        if ! cmp -s <(gzip -cdf "${fil}") <(gzip -cdf "${two}/${nam}"); then
            same=false
        fi
    done

    if [[ "$(ls -A "${one}")" != "$(ls -A "${two}")" ]]; then same=false; fi

    if [[ "${same}" == "true" && -n "$(ls -A "${one}")" ]]; then
        record_pass "${msg}"
    else
        record_fail "${msg}: '${one}' and '${two}' differ"
    fi
}


dir_fix="${ROOT_REPO}/tests/fixtures/compute_signal"
bam="${dir_fix}/bam/pe/mask.bam"
cram="${dir_fix}/cram/pe/classes.cram"
ref_fa="${dir_fix}/reference/classes.fa"
msk_one="${dir_fix}/mask/accepted/other.bed"
msk_empty="${dir_fix}/mask/accepted/empty.bed"
msk_both="${dir_fix}/mask/species/both.bed"
siz_both="${dir_fix}/mask/species/both.sizes"
dir_tmp="${TEST_DIR_TMP}/submit_convert_bam_bed_mask"

arr_in=( --csv_fil_in "${bam},${cram}" --ref_fa "${ref_fa}" )
arr_bam=( --csv_fil_in "${bam}" )

print_section "${TEST_NAME}"

rm -rf "${dir_tmp}"
mkdir -p "${dir_tmp}"

require_env_project env_nam || {
    finish
    exit $?
}

require_files_nonempty \
    "${bam}" "${cram}" "${ref_fa}" "${msk_one}" "${msk_both}" "${siz_both}" \
        || {
            finish
            exit $?
        }


# Each BED file is the one that 'compute_signal' writes under the same mask,
# from BAM and from CRAM, with its status line and its by-products.
check_run mask "${arr_in[@]}" --fil_mask "${msk_one}"

mkdir -p "${dir_tmp}/direct.out"

for fil in "${bam}" "${cram}"; do
    nam="$(basename "${fil}")"
    arr_ref=()
    if [[ "${fil}" == *.cram ]]; then arr_ref=( --ref_fa "${ref_fa}" ); fi

    run_capture \
        "compute_signal ${nam}" \
        "${dir_tmp}/direct.${nam}.log" \
        "${TEST_PYTHON}" -m protocol_chipseq_signal_norm.cli.compute_signal \
            --fil_in "${fil}" \
            --fil_out "${dir_tmp}/direct.out/${nam%.*}.bed.gz" \
            --fil_mask "${msk_one}" \
            "${arr_ref[@]}" \
        || record_fail "compute_signal failed for '${nam}'"

    lin="$(gzip -cd "${dir_tmp}/mask.out/${nam%.*}.bed.gz" | head -n 1)" \
        || true

    if [[ "${lin}" == "# mask sha256="*" mode=clip" ]]; then
        record_pass "${nam}: the BED file names the mask"
    else
        record_fail "${nam}: the BED file names no mask"
    fi
done

check_same "the BED files of 'compute_signal' itself" mask direct


# A custom converter gets the options too.
check_run \
    custom "${arr_in[@]}" --fil_mask "${msk_one}" \
    --pth_scr_py \
        "${ROOT_REPO}/src/protocol_chipseq_signal_norm/cli/compute_signal.py"
check_same "a custom converter gets the mask" mask custom


# '--chr_siz' only checks: it changes no row, with a mask or without one.
# Without a mask, it is not even read.
check_run one "${arr_bam[@]}" --fil_mask "${msk_one}"
check_run siz "${arr_bam[@]}" --fil_mask "${msk_one}" --chr_siz "${siz_both}"
check_same "'--chr_siz' changes no masked file" one siz

check_run plain "${arr_in[@]}"
check_run plain_siz "${arr_in[@]}" --chr_siz "${dir_tmp}/missing.sizes"
check_same "'--chr_siz' changes no unmasked file" plain plain_siz

if
    grep -qF "'--chr_siz' has no effect without '--fil_mask'" \
        "${dir_tmp}/plain_siz.log"
then
    record_pass "plain_siz: the ignored '--chr_siz' is named in a warning"
else
    record_fail "plain_siz: no warning about '--chr_siz'"
fi

# A mask without rows masks nothing.
check_run empty "${arr_in[@]}" --fil_mask "${msk_empty}"
check_same "a mask without rows changes no row" plain empty


# The mask of two species needs '--chr_siz'.
check_run \
    both "${arr_bam[@]}" \
    --fil_mask "${msk_both}" --mode_mask clip --chr_siz "${siz_both}"
check_refused no_siz "--chr_siz" "${arr_bam[@]}" --fil_mask "${msk_both}"


# The options are checked before any job, and the AWK code takes no mask.
check_refused \
    awk "'--fil_mask' cannot be used with '--use_awk'" \
    "${arr_bam[@]}" --use_awk --fil_mask "${msk_one}"
check_refused \
    mode_alone "'--mode_mask' is for '--fil_mask'" \
    "${arr_in[@]}" --mode_mask clip
check_refused \
    mode_other "'--mode_mask' must be 'clip'" \
    "${arr_in[@]}" --fil_mask "${msk_one}" --mode_mask drop
check_refused \
    mask_missing "'fil_mask' does not exist" \
    "${arr_in[@]}" --fil_mask "${dir_tmp}/missing.bed"


finish
