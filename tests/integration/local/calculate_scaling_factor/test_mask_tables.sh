#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_mask_tables.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="scaling-factor tables made under a mask"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../../support/test_helpers.sh"


# Combine part files, write the header, and compare the table with the parts.
function check_table() {
    local mode="${1:-}"
    local header="${2:-}"
    local fil_out="${dir_tmp}/${mode}.tsv"
    local fil_log="${dir_log}/${mode}.log"
    shift 2

    if
        run_capture \
            "combine masked ${mode} parts" \
            "${fil_log}" \
            "${TEST_BASH}" "${ROOT_REPO}/bin/combine_parts_scaling_factor.sh" \
                --mode "${mode}" \
                --csv_fil_in "$(IFS=','; echo "$*")" \
                --fil_out "${fil_out}" \
                --force
    then
        record_pass "masked ${mode} parts are combined"
    else
        record_fail "masked ${mode} parts are not combined: ${fil_log}"
        return
    fi

    if cmp -s "${fil_out}" <(cat "$@"); then
        record_pass "masked ${mode} rows keep their bytes"
    else
        record_fail "masked ${mode} rows changed"
    fi

    if
        run_capture \
            "write the header of a masked ${mode} table" \
            "${fil_log}" \
            "${TEST_BASH}" "${ROOT_REPO}/bin/write_header.sh" \
                --mode "${mode}" \
                --fil_in "${fil_out}" \
                --in_place
    then
        record_pass "a masked ${mode} table gets a header"
    else
        record_fail "a masked ${mode} table gets no header: ${fil_log}"
        return
    fi

    if [[ "$(head -n 1 "${fil_out}")" == "${header//,/$'\t'}" ]]; then
        record_pass "the header of a masked ${mode} table names each column"
    else
        record_fail "masked ${mode} header: '$(head -n 1 "${fil_out}")'"
    fi

    # A second call finds the header and changes nothing.
    if
        run_capture \
            "write the header of a masked ${mode} table twice" \
            "${fil_log}" \
            "${TEST_BASH}" "${ROOT_REPO}/bin/write_header.sh" \
                --mode "${mode}" \
                --fil_in "${fil_out}" \
                --in_place \
    &&
        [[ "$(wc -l < "${fil_out}")" -eq $(( $# + 1 )) ]]
    then
        record_pass "a masked ${mode} table gets one header"
    else
        record_fail "a masked ${mode} table gets a second header"
    fi
}


# Check that one command refuses its input with one message.
function check_refused() {
    local label="${1:-}"
    local msg="${2:-}"
    local fil_log="${dir_log}/refused.log"
    shift 2

    if run_capture "${label}" "${fil_log}" "${TEST_BASH}" "$@"; then
        record_fail "${label}: the command succeeded"
    elif grep -qF -- "${msg}" "${fil_log}"; then
        record_pass "${label}"
    else
        record_fail "${label}: unexpected message '$(< "${fil_log}")'"
    fi
}


dir_fix="${ROOT_REPO}/tests/fixtures/calculate_scaling_factor"
dir_prt="${dir_fix}/parts"
dir_tmp="${TEST_DIR_TMP}/mask_tables"
dir_log="${TEST_DIR_LOG}/mask_tables"

spk_0="${dir_prt}/masked.spike.tsv.part.000000"
spk_1="${dir_prt}/masked.spike.tsv.part.000001"
spk_other="${dir_prt}/masked_other.spike.tsv.part.000002"
spk_short="${dir_prt}/masked_short_digest.spike.tsv.part.000003"
spk_plain="${dir_prt}/example_scaling_factors.spike.tsv.part.000002"
siq_0="${dir_prt}/masked.siq.tsv.part.000000"
siq_1="${dir_prt}/masked.siq.tsv.part.000001"
siq_no_vol="${dir_prt}/masked_no_volume.siq.tsv.part.000002"
siq_plain="${dir_prt}/example_scaling_factors.siq.tsv.part.000002"

print_section "${TEST_NAME}"

rm -rf "${dir_tmp}"
mkdir -p "${dir_tmp}" "${dir_log}"

require_files_nonempty \
    "${spk_0}" "${spk_1}" "${spk_other}" "${spk_short}" "${spk_plain}" \
    "${siq_0}" "${siq_1}" "${siq_no_vol}" "${siq_plain}" \
        || {
            finish
            exit $?
        }

hdr_spk="main_ip,spike_ip,main_in,spike_in,spike,coef"
hdr_spk+=",num_mp,num_sp,num_mn,num_sn,mask_sha256,mode"
hdr_siq="fil_ip,fil_in,siq,eqn,mass_ip,mass_in,vol_all,vol_in"
hdr_siq+=",dep_ip,dep_in,len_ip,len_in,lib_vol_ip,lib_vol_in,mask_sha256,mode"

check_table spike "${hdr_spk}" "${spk_0}" "${spk_1}"
check_table siq "${hdr_siq}" "${siq_0}" "${siq_1}"


# One table holds rows of one mask, or of none.
scr_cmb="${ROOT_REPO}/bin/combine_parts_scaling_factor.sh"
fil_out="${dir_tmp}/refused.tsv"

for csv in \
    "${spk_0},${spk_other}" \
    "${spk_0},${spk_plain}" \
    "${spk_plain},${spk_0}"
do
    check_refused \
        "spike-in parts of different masks are refused" \
        "were not all made under the same mask" \
        "${scr_cmb}" \
            --mode spike --csv_fil_in "${csv}" --fil_out "${fil_out}"
done

check_refused \
    "a masked siQ-ChIP part beside an unmasked one is refused" \
    "were not all made under the same mask" \
    "${scr_cmb}" \
        --mode siq \
        --csv_fil_in "${siq_0},${siq_plain}" \
        --fil_out "${fil_out}"


# The number of fields alone does not make a masked row.
check_refused \
    "12 spike-in fields without a digest are refused" \
    "has '12' fields; expected '10'" \
    "${scr_cmb}" \
        --mode spike --csv_fil_in "${spk_short}" --fil_out "${fil_out}"

check_refused \
    "a masked siQ-ChIP part without library volumes is refused" \
    "has '14' fields; expected '16'" \
    "${scr_cmb}" \
        --mode siq --csv_fil_in "${siq_no_vol}" --fil_out "${fil_out}"

check_refused \
    "a masked spike-in part is no siQ-ChIP part" \
    "has '12' fields; expected '16'" \
    "${scr_cmb}" \
        --mode siq --csv_fil_in "${spk_0}" --fil_out "${fil_out}"

if [[ -e "${fil_out}" ]]; then
    record_fail "a refused combination wrote '${fil_out}'"
else
    record_pass "a refused combination writes nothing"
fi


# The header writer makes the same checks.
scr_hdr="${ROOT_REPO}/bin/write_header.sh"

check_refused \
    "a header for 12 spike-in fields without a digest is refused" \
    "expected 10, or 12" \
    "${scr_hdr}" --mode spike --fil_in "${spk_short}" --fil_out "${fil_out}"

check_refused \
    "a header for a masked siQ-ChIP row without volumes is refused" \
    "expected 12" \
    "${scr_hdr}" --mode siq --fil_in "${siq_no_vol}" --fil_out "${fil_out}"

cat "${spk_0}" "${spk_other}" \
    > "${dir_tmp}/mixed.tsv"  # fixture-perturbation: two masks in one table

check_refused \
    "a header for a table of two masks is refused" \
    "were not all made under the same mask" \
    "${scr_hdr}" \
        --mode spike --fil_in "${dir_tmp}/mixed.tsv" --fil_out "${fil_out}"


finish
