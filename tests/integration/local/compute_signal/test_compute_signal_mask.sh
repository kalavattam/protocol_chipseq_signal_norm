#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_compute_signal_mask.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="signal drivers under an exclusion mask"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../../support/test_helpers.sh"


# Run the driver for one label. Its outputs go to '<label>.out/' in the scratch
# folder, and everything that the run and its jobs say goes to '<label>.log'.
function run_driver() {
    local label="${1:-}"
    local dir_eo="${dir_tmp}/${label}.eo"
    local rc=0
    shift

    mkdir -p "${dir_eo}" "${dir_tmp}/${label}.out"

    run_capture \
        "signal driver ${label}" \
        "${dir_tmp}/${label}.log" \
        "${TEST_BASH}" "${dir_bin}/execute_compute_signal.sh" \
            --env_nam "${env_nam}" \
            --threads 1 \
            --max_job 1 \
            --dir_out "${dir_tmp}/${label}.out" \
            --dir_eo "${dir_eo}" \
            "$@" || rc=$?

    cat "${dir_eo}"/* >> "${dir_tmp}/${label}.log" 2> /dev/null || true

    return "${rc}"
}


# Check that one run succeeds and writes a named output.
function check_run() {
    local label="${1:-}"
    local nam="${2:-}"
    shift 2

    if
        run_driver "${label}" "$@" \
            && [[ -s "${dir_tmp}/${label}.out/${nam}" ]]
    then
        record_pass "${label}: the run writes '${nam}'"
    else
        record_fail "${label}: no '${nam}'; see ${dir_tmp}/${label}.log"
    fi
}


# Check that one run is refused with one message and writes no output.
function check_refused() {
    local label="${1:-}"
    local msg="${2:-}"
    shift 2

    if run_driver "${label}" "$@"; then
        record_fail "${label}: the run was not refused"
    elif [[ -n "$(ls -A "${dir_tmp}/${label}.out")" ]]; then
        record_fail "${label}: the refused run wrote an output"
    elif grep -qF -- "${msg}" "${dir_tmp}/${label}.log"; then
        record_pass "${label}: refused with its reason"
    else
        record_fail "${label}: no '${msg}' in ${dir_tmp}/${label}.log"
    fi
}


# Check that two runs wrote the same files with the same bytes.
function check_same() {
    local msg="${1:-}"
    local one="${dir_tmp}/${2:-}.out"
    local two="${dir_tmp}/${3:-}.out"

    if [[ -n "$(ls -A "${one}")" ]] && diff -r "${one}" "${two}" > /dev/null
    then
        record_pass "${msg}"
    else
        record_fail "${msg}: '${one}' and '${two}' differ"
    fi
}


# Run 'compute_signal' itself; its outputs go to '<label>.out/'.
function run_direct() {
    local label="${1:-}"
    shift

    mkdir -p "${dir_tmp}/${label}.out"

    run_capture \
        "compute_signal ${label}" \
        "${dir_tmp}/${label}.log" \
        "${TEST_PYTHON}" -m protocol_chipseq_signal_norm.cli.compute_signal \
            "$@" \
        || record_fail "${label}: failed; see ${dir_tmp}/${label}.log"
}


dir_bin="${ROOT_REPO}/bin"
dir_fix="${ROOT_REPO}/tests/fixtures/compute_signal"
dir_pe="${dir_fix}/bam/pe"
dir_msk="${dir_fix}/mask"
dir_tmp="${TEST_DIR_TMP}/compute_signal_mask"

msk_one="${dir_msk}/accepted/other.bed"
msk_empty="${dir_msk}/accepted/empty.bed"
msk_both="${dir_msk}/species/both.bed"
siz_both="${dir_msk}/species/both.sizes"

arr_sig=(
    --mode signal
    --method norm
    --siz_bin 10
    --typ_out bedGraph
    --csv_fil_in "${dir_pe}/mask.bam,${dir_pe}/classes.bam"
)
arr_one=( "${arr_sig[@]:0:8}" --csv_fil_in "${dir_pe}/mask.bam" )
arr_crd=(
    --mode coord --typ_out bed --csv_fil_in "${dir_pe}/mask.bam"
)
arr_msk_two=( --fil_mask "${msk_both}" --chr_siz "${siz_both}" )

print_section "${TEST_NAME}"

rm -rf "${dir_tmp}"
mkdir -p "${dir_tmp}"

require_env_project env_nam || {
    finish
    exit $?
}

require_files_nonempty \
    "${dir_pe}/mask.bam" "${dir_pe}/classes.bam" \
    "${msk_one}" "${msk_both}" "${siz_both}" \
        || {
            finish
            exit $?
        }


# The driver writes what 'compute_signal' writes under the same mask, for each
# file of the run: the track, both count reports, and both by-products.
check_run sig mask.bedGraph "${arr_sig[@]}" --fil_mask "${msk_one}"

for nam in mask classes; do
    out="${dir_tmp}/sig_direct.out/${nam}"
    run_direct \
        sig_direct \
        --fil_in "${dir_pe}/${nam}.bam" \
        --fil_out "${out}.bedGraph" \
        --method norm \
        --siz_bin 10 \
        --fil_mask "${msk_one}" \
        --report_n_frg "${out}.n_frg.txt" \
        --report_n_ovlp "${out}.n_ovlp.txt"
done

check_same "sig: the files of 'compute_signal' itself" sig sig_direct

num_msk=0
for fil in "${dir_tmp}"/sig.out/*.bedGraph "${dir_tmp}"/sig.out/*.txt; do
    if [[ "$(head -n 1 "${fil}")" == "# mask sha256="*" mode=clip" ]]; then
        (( num_msk += 1 ))
    fi
done

if [[ "${num_msk}" -eq 6 ]]; then
    record_pass "sig: both tracks and all four reports name the mask"
else
    record_fail "sig: ${num_msk} of 6 files name the mask"
fi

check_run crd mask.bed "${arr_crd[@]}" "${arr_msk_two[@]}"
run_direct \
    crd_direct \
    --fil_in "${dir_pe}/mask.bam" \
    --fil_out "${dir_tmp}/crd_direct.out/mask.bed" \
    "${arr_msk_two[@]}"
check_same "crd: the files of 'compute_signal' itself" crd crd_direct


# '--chr_siz' only checks: it changes no byte, with a mask or without one.
check_run \
    sig_siz mask.bedGraph \
    "${arr_one[@]}" --fil_mask "${msk_one}" --chr_siz "${siz_both}"
check_run sig_one mask.bedGraph "${arr_one[@]}" --fil_mask "${msk_one}"
check_same "'--chr_siz' changes no masked file" sig_one sig_siz

check_run plain mask.bedGraph "${arr_one[@]}"
check_run plain_siz mask.bedGraph "${arr_one[@]}" --chr_siz "${siz_both}"
check_same "'--chr_siz' changes no unmasked file" plain plain_siz

# A mask without rows masks nothing.
check_run plain_msk mask.bedGraph "${arr_one[@]}" --fil_mask "${msk_empty}"
check_same "a mask without rows changes no byte" plain plain_msk


# A scaling factor is a bare number, so the log of its job names the mask.
check_run \
    fct mask.bedGraph \
    "${arr_one[@]}" --fil_mask "${msk_one}" --csv_scl_fct 2
lin_msk="$(head -n 1 "${dir_tmp}/fct.out/mask.bedGraph" || true)"
txt="Note: '--scl_fct' is used as given, under the mask ${lin_msk#\# mask }"

if [[ -n "${lin_msk}" ]] && grep -qF "${txt}" "${dir_tmp}/fct.log"; then
    record_pass "fct: the log names the mask that the factor is used under"
else
    record_fail "fct: the log does not name the mask; see ${dir_tmp}/fct.log"
fi


# The row of a chromosome that the header lacks needs '--chr_siz'.
check_refused no_siz "--chr_siz" "${arr_one[@]}" --fil_mask "${msk_both}"

# The options are checked before any job.
check_refused \
    mode_alone "'--mode_mask' is for '--fil_mask'" \
    "${arr_one[@]}" --mode_mask clip
check_refused \
    mode_other "'--mode_mask' must be 'clip'" \
    "${arr_one[@]}" --fil_mask "${msk_one}" --mode_mask drop
check_refused \
    mask_missing "'fil_mask' does not exist" \
    "${arr_one[@]}" --fil_mask "${dir_tmp}/missing.bed"


# Ratio mode reads the status of the tracks: two tracks of one mask give a
# ratio that names it, also with pseudocounts from their masked reports, and a
# track without the mask is refused.
trk_msk="${dir_tmp}/sig.out/mask.bedGraph"
trk_plain="${dir_tmp}/plain.out/mask.bedGraph"
arr_rat=( --mode ratio --method log2 --typ_out bedGraph --csv_fil_A "${trk_msk}" )

check_run \
    rat log2_rat_mask.bedGraph \
    "${arr_rat[@]}" --csv_fil_B "${trk_msk}" --csv_pseudo edger --typ_sig norm

lin_msk="$(head -n 1 "${trk_msk}")"
lin_rat="$(head -n 1 "${dir_tmp}/rat.out/log2_rat_mask.bedGraph" || true)"

if [[ -n "${lin_msk}" && "${lin_rat}" == "${lin_msk}" ]]; then
    record_pass "rat: the ratio names the mask of its tracks"
else
    record_fail "rat: the ratio does not name the mask of its tracks"
fi

check_refused \
    rat_mixed "these files were not made under the same mask" \
    "${arr_rat[@]}" --csv_fil_B "${trk_plain}"
check_refused \
    rat_mixed_edger "not made under the same mask" \
    "${arr_rat[@]}" --csv_fil_B "${trk_plain}" --csv_pseudo edger --typ_sig norm


# A dry run shows the options once on the command of every job, and writes
# nothing.
for mode in signal coord; do
    arr_run=( "${arr_sig[@]}" )

    if [[ "${mode}" == "coord" ]]; then
        arr_run=( "${arr_crd[@]:0:4}" "${arr_sig[@]:8}" )
    fi

    run_driver "dry_${mode}" "${arr_run[@]}" "${arr_msk_two[@]}" --dry_run \
        || record_fail "dry_${mode}: the dry run failed"

    num_job="$(
        grep "submit_compute_signal.sh --env" "${dir_tmp}/dry_${mode}.log" \
            | sort -u \
            | grep -cF -- \
                " --fil_mask ${msk_both} --mode_mask clip --chr_siz ${siz_both} "
    )" || true

    if
        [[ "${num_job}" -eq 2 && -z "$(ls -A "${dir_tmp}/dry_${mode}.out")" ]]
    then
        record_pass "dry_${mode}: the options are on both commands"
    else
        record_fail "dry_${mode}: the options are on ${num_job} of 2"
    fi
done


finish
