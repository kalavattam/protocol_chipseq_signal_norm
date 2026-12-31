#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_calculate_scaling_factor_mask.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="scaling factors under an exclusion mask"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../../support/test_helpers.sh"


# Run the driver for one label; the table goes to '<label>.tsv' in the scratch
# folder, and everything that the run and its jobs say goes to '<label>.log'.
function run_driver() {
    local label="${1:-}"
    local dir_eo="${dir_tmp}/${label}.eo"
    local rc=0
    shift

    mkdir -p "${dir_eo}"

    run_capture \
        "scaling factors ${label}" \
        "${dir_tmp}/${label}.log" \
        "${TEST_BASH}" "${dir_bin}/execute_calculate_scaling_factor.sh" \
            --env_nam "${env_nam}" \
            --threads 1 \
            --max_job 1 \
            --fil_out "${dir_tmp}/${label}.tsv" \
            --dir_eo "${dir_eo}" \
            "$@" || rc=$?

    cat "${dir_eo}"/* >> "${dir_tmp}/${label}.log" 2> /dev/null || true

    return "${rc}"
}


# Check that one run succeeds.
function check_run() {
    local label="${1:-}"

    if run_driver "$@" && [[ -s "${dir_tmp}/${label}.tsv" ]]; then
        record_pass "${label}: the run writes its table"
    else
        record_fail "${label}: no table; see ${dir_tmp}/${label}.log"
    fi
}


# Check that one run is refused with one message and writes no table.
function check_refused() {
    local label="${1:-}"
    local msg="${2:-}"
    shift 2

    if run_driver "${label}" "$@"; then
        record_fail "${label}: the run was not refused"
    elif [[ -e "${dir_tmp}/${label}.tsv" ]]; then
        record_fail "${label}: the refused run wrote a table"
    elif grep -qF -- "${msg}" "${dir_tmp}/${label}.log"; then
        record_pass "${label}: refused with its reason"
    else
        record_fail "${label}: no '${msg}' in ${dir_tmp}/${label}.log"
    fi
}


# Check that two runs wrote the same bytes.
function check_same() {
    local msg="${1:-}"
    local one="${dir_tmp}/${2:-}.tsv"
    local two="${dir_tmp}/${3:-}.tsv"

    if [[ -s "${one}" ]] && cmp -s "${one}" "${two}"; then
        record_pass "${msg}"
    else
        record_fail "${msg}: '${one}' and '${two}' differ"
    fi
}


# Check whether the log of one run holds a text: 'yes' or 'no'.
function check_log() {
    local label="${1:-}"
    local want="${2:-}"
    local text="${3:-}"
    local got="no"

    if grep -qF -- "${text}" "${dir_tmp}/${label}.log"; then got="yes"; fi

    if [[ "${got}" == "${want}" ]]; then
        record_pass "${label}: '${text}' in the log: ${want}"
    else
        record_fail "${label}: '${text}' in the log: ${got}, not ${want}"
    fi
}


dir_bin="${ROOT_REPO}/bin"
dir_fix="${ROOT_REPO}/tests/fixtures/calculate_scaling_factor"
dir_pe="${dir_fix}/bam/pe"
dir_se="${dir_fix}/bam/se"
dir_cram="${dir_fix}/cram/pe"
dir_msk="${dir_fix}/mask"
dir_met="${dir_fix}/metadata"
dir_tmp="${TEST_DIR_TMP}/calculate_scaling_factor_mask"

msk_main="${dir_msk}/main.bed"
msk_both="${dir_msk}/both.bed"
msk_empty="${dir_msk}/empty.bed"
siz_both="${dir_msk}/both.sizes"

smp_0="WT_G1_Hho1_6336"
smp_1="WT_G1_Hho1_6337"

arr_met=(
    --cfg_met "${ROOT_REPO}/data/raw/docs/parse_metadata_siqchip.yml"
)
arr_siq=(
    --mode siq
    --csv_mip "${dir_pe}/IP_${smp_0}.sc.bam,${dir_pe}/IP_${smp_1}.sc.bam"
    --csv_min "${dir_pe}/in_${smp_0}.sc.bam,${dir_pe}/in_${smp_1}.sc.bam"
    --tbl_met "${dir_met}/measurements_siqchip.tsv"
    "${arr_met[@]}"
)
arr_one=(
    --mode siq
    --csv_mip "${dir_pe}/IP_${smp_0}.sc.bam"
    --csv_min "${dir_pe}/in_${smp_0}.sc.bam"
    "${arr_met[@]}"
)
arr_spk=(
    --mode spike
    --csv_mip "${dir_pe}/IP_${smp_0}.sc.bam"
    --csv_min "${dir_pe}/in_${smp_0}.sc.bam"
    --csv_sip "${dir_pe}/IP_mask.sp.bam"
    --csv_sin "${dir_pe}/in_mask.sp.bam"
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
    "${dir_pe}/IP_mask.sp.bam" "${dir_pe}/in_mask.sp.bam" \
    "${msk_main}" "${msk_both}" "${siz_both}" \
        || {
            finish
            exit $?
        }


# A masked run gives the rows of an unmasked run that is given the masked
# counts, and then the mask. The masked counts are known from the fixtures: the
# mask leaves out fragments 1 and 3 of each main file and keeps the second,
# which it cuts, and it leaves out the first fragment of each spike-in file.
check_run siq_mask "${arr_siq[@]}" --fil_mask "${msk_main}"
check_run siq_given "${arr_siq[@]}" --csv_dep_mip 1,1 --csv_dep_min 1,1
check_run spk_mask "${arr_spk[@]}" "${arr_msk_two[@]}"
check_run \
    spk_given "${arr_spk[@]}" \
    --csv_dep_mip 1 --csv_dep_min 1 --csv_dep_sip 2 --csv_dep_sin 1

# Both columns come from the mask itself: a track made under it says the same.
for mode in siq spk; do
    msk="${msk_main}"
    if [[ "${mode}" == "spk" ]]; then msk="${msk_both}"; fi

    run_capture \
        "one track under the ${mode} mask" \
        "${dir_tmp}/${mode}.track.log" \
        "${TEST_PYTHON}" -m protocol_chipseq_signal_norm.cli.compute_signal \
            --fil_in "${dir_pe}/IP_${smp_0}.sc.bam" \
            --fil_out "${dir_tmp}/${mode}.bedGraph" \
            --fil_mask "${msk}" \
            --chr_siz "${siz_both}" || true

    sha="$(
        sed -n '1s/^# mask sha256=\([0-9a-f]*\) mode=clip$/\1/p' \
            "${dir_tmp}/${mode}.bedGraph"
    )"
    add=$'\t'"${sha}"$'\t'clip
    hdr=$'\t'mask_sha256$'\t'mode

    if [[ "${mode}" == "siq" ]]; then
        add=$'\t'NA$'\t'NA"${add}"
        hdr=$'\t'lib_vol_ip$'\t'lib_vol_in"${hdr}"
    fi

    while IFS= read -r lin; do
        printf '%s%s\n' "${lin}" "${hdr}"
        hdr="${add}"
    done < "${dir_tmp}/${mode}_given.tsv" > "${dir_tmp}/${mode}_want.tsv"

    if [[ "${#sha}" -eq 64 ]]; then
        check_same \
            "${mode}: masked counts, then the mask of the track" \
            "${mode}_mask" "${mode}_want"
    else
        record_fail "${mode}: the track names no mask"
    fi
done


# '--chr_siz' only checks: it changes no byte, with a mask or without one.
check_run siq_siz "${arr_siq[@]}" --fil_mask "${msk_main}" --chr_siz "${siz_both}"
check_same "'--chr_siz' changes no masked table" siq_mask siq_siz

check_run spk_plain "${arr_spk[@]}"
check_run spk_plain_siz "${arr_spk[@]}" --chr_siz "${siz_both}"
check_same "'--chr_siz' changes no unmasked table" spk_plain spk_plain_siz
check_log \
    spk_plain_siz yes "'--chr_siz' has no effect without '--fil_mask'"

# A mask without rows masks nothing, and the table says nothing of it.
check_run spk_empty "${arr_spk[@]}" --fil_mask "${msk_empty}"
check_same "a mask without rows changes no byte" spk_plain spk_empty


# The row of a chromosome that no header has needs '--chr_siz', in both modes,
# and the job is refused before it counts.
check_refused \
    spk_no_siz "--chr_siz" \
    "${arr_spk[@]}" --fil_mask "${msk_both}"
check_log spk_no_siz yes "'--fil_mask' cannot be used for this run"
check_log spk_no_siz no "num_mp="

# The spike-in files lack the main chromosomes, so a mask of the main species
# alone needs the option there too, although the main files take it.
check_refused \
    spk_main_no_siz "IP_mask.sp.bam" \
    "${arr_spk[@]}" --fil_mask "${msk_main}"
check_log spk_main_no_siz yes "'--fil_mask' cannot be used for this run"
check_refused \
    siq_no_siz "--chr_siz" \
    "${arr_one[@]}" --tbl_met "${dir_met}/measurements_siqchip.tsv" \
    --fil_mask "${msk_both}"


# Counts that are given are refused under a mask, by the driver before it
# starts a job, and by the job itself if it is run on its own.
for nam in csv_dep_mip csv_dep_min csv_dep_sip csv_dep_sin; do
    msg="'--${nam}' cannot be used with '--fil_mask'"

    check_refused \
        "spk_${nam}" "${msg}" \
        "${arr_spk[@]}" "${arr_msk_two[@]}" "--${nam}" 1

    if [[ -z "$(ls -A "${dir_tmp}/spk_${nam}.eo")" ]]; then
        record_pass "spk_${nam}: refused before any job"
    else
        record_fail "spk_${nam}: a job was started"
    fi

    if
        run_capture \
            "one job with '--${nam}' under a mask" \
            "${dir_tmp}/job_${nam}.log" \
            "${TEST_BASH}" "${dir_bin}/submit_calculate_scaling_factor.sh" \
                --env_nam "${env_nam}" \
                --dir_scr "${dir_bin}" \
                --threads 1 \
                "${arr_spk[@]}" \
                "${arr_msk_two[@]}" \
                "--${nam}" 1 \
                --fil_out "${dir_tmp}/job_${nam}.tsv" \
                --idx_out 0 \
                --dir_eo "${dir_tmp}"
    then
        record_fail "job_${nam}: the job was not refused"
    elif grep -qF -- "${msg}" "${dir_tmp}/job_${nam}.log"; then
        record_pass "job_${nam}: refused with its reason"
    else
        record_fail "job_${nam}: no '${msg}' in its log"
    fi
done

check_refused \
    siq_table_dep "every depth is counted from the alignment" \
    "${arr_one[@]}" --tbl_met "${dir_met}/measurements_siqchip_precomputed.tsv" \
    --fil_mask "${msk_main}"


# A length that is given is kept, and the log says what it describes.
note="does not change a fragment length that is given"

check_run \
    siq_no_len "${arr_one[@]}" \
    --tbl_met "${dir_met}/measurements_siqchip_no_length.tsv" \
    --fil_mask "${msk_main}"
check_log siq_no_len no "${note}"

check_run \
    siq_len "${arr_one[@]}" \
    --tbl_met "${dir_met}/measurements_siqchip_no_length.tsv" \
    --csv_len_mip 170 \
    --fil_mask "${msk_main}"
check_log siq_len yes "${note}"

check_run \
    siq_len_plain "${arr_one[@]}" \
    --tbl_met "${dir_met}/measurements_siqchip_no_length.tsv" \
    --csv_len_mip 170
check_log siq_len_plain no "${note}"

if [[ "$(cut -f 11 "${dir_tmp}/siq_len.tsv" | tail -n 1)" == "170" ]]; then
    record_pass "siq_len: the given length is in the table"
else
    record_fail "siq_len: the given length is not in the table"
fi


# CRAM input gives the counts and the mask of BAM input.
check_run \
    siq_cram --mode siq \
    --csv_mip "${dir_cram}/IP_${smp_0}.sc.cram" \
    --csv_min "${dir_cram}/in_${smp_0}.sc.cram" \
    --ref_fa "${dir_fix}/reference/tiny.fa" \
    --tbl_met "${dir_met}/measurements_siqchip.tsv" \
    "${arr_met[@]}" \
    --fil_mask "${msk_main}"

if
    cmp -s \
        <(sed -n '2p' "${dir_tmp}/siq_mask.tsv" | cut -f 3-) \
        <(sed -n '2p' "${dir_tmp}/siq_cram.tsv" | cut -f 3-)
then
    record_pass "siq_cram: the row of the BAM files"
else
    record_fail "siq_cram: not the row of the BAM files"
fi


# The options are checked before any job.
check_refused \
    mode_alone "'--mode_mask' is for '--fil_mask'" \
    "${arr_spk[@]}" --mode_mask clip
check_refused \
    mode_other "'--mode_mask' must be 'clip'" \
    "${arr_spk[@]}" "${arr_msk_two[@]}" --mode_mask drop
check_refused \
    mask_missing "'fil_mask' does not exist" \
    "${arr_spk[@]}" --fil_mask "${dir_tmp}/missing.bed"

cp "${msk_main}" "${dir_tmp}/own.bed"  # fixture-perturbation: it is the output

if
    run_driver \
        own "${arr_one[@]}" \
        --tbl_met "${dir_met}/measurements_siqchip.tsv" \
        --fil_mask "${dir_tmp}/own.bed" \
        --fil_out "${dir_tmp}/own.bed" \
        --force
then
    record_fail "own: a run may write over its mask"
elif
    grep -qF "output file is also the '--fil_mask' file" "${dir_tmp}/own.log" \
        && cmp -s "${msk_main}" "${dir_tmp}/own.bed"
then
    record_pass "own: a run may not write over its mask"
else
    record_fail "own: unexpected refusal; see ${dir_tmp}/own.log"
fi


# A dry run shows the options once on the command of every job, and writes
# nothing.
for mode in siq spike; do
    arr_run=( "${arr_siq[@]}" )
    num=2

    if [[ "${mode}" == "spike" ]]; then
        arr_run=( "${arr_spk[@]}" )
        num=1
    fi

    run_driver "dry_${mode}" "${arr_run[@]}" "${arr_msk_two[@]}" --dry_run \
        || record_fail "dry_${mode}: the dry run failed"

    num_job="$(
        grep "submit_calculate_scaling_factor.sh " "${dir_tmp}/dry_${mode}.log" \
            | sort -u \
            | grep -cF -- \
                " --fil_mask ${msk_both} --mode_mask clip --chr_siz ${siz_both} "
    )" || true

    if [[ "${num_job}" -eq "${num}" && ! -e "${dir_tmp}/dry_${mode}.tsv" ]]; then
        record_pass "dry_${mode}: the options are on all ${num} commands"
    else
        record_fail "dry_${mode}: the options are on ${num_job} of ${num}"
    fi
done


# SE files take a mask too, with a given length by definition.
check_run \
    spk_se --mode spike \
    --csv_mip "${dir_se}/IP_WT_log_Brn1_rep1.sc.bam" \
    --csv_min "${dir_se}/in_WT_log_Brn1_rep1.sc.bam" \
    --csv_sip "${dir_se}/IP_WT_log_Brn1_rep2.sp.bam" \
    --csv_sin "${dir_se}/in_WT_log_Brn1_rep1.sp.bam" \
    --fil_mask "${dir_fix}/mask/first_read.bed"

num_se="$(cut -f 7-10 "${dir_tmp}/spk_se.tsv" | tail -n 1)"
if [[ "${num_se}" == $'2\t1\t1\t1' ]]; then
    record_pass "spk_se: each file loses its first read"
else
    record_fail "spk_se: unexpected counts in ${dir_tmp}/spk_se.tsv"
fi


finish
