#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_filter_alignments_reference_order.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="filter-alignments reference order"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


# Define fixture and output paths. The input header lists 'SP_I' before the S.
# cerevisiae chromosomes, so a filter that drops references without renumbering
# them would move reads to the wrong chromosome.
dir_fix="${ROOT_REPO}/tests/fixtures/filter_alignments"
ref_fa="${dir_fix}/reference/filter_sc_sp.fa"

in_bam="${dir_fix}/bam/reordered.bam"

tmp="${TEST_DIR_TMP}/filter_alignments_reference_order"
dir_log="${TEST_DIR_LOG}/filter_alignments"


print_section "${TEST_NAME}"

rm -rf "${tmp}"
mkdir -p "${tmp}" "${dir_log}"

require_env_project env_nam || {
    finish
    exit $?
}

require_files_nonempty "${in_bam}" "${ref_fa}" "${ref_fa}.fai" || {
    finish
    exit $?
}

sq_first="$(run_samtools view -H "${in_bam}" | grep -m1 '^@SQ')" || true
if [[ "${sq_first}" != *$'\tSN:SP_I\t'* ]]; then
    record_fail "reordered fixture does not list 'SP_I' first"
    finish
    exit $?
fi


# Run one helper on the reordered input.
function run_filter() {
    # shellcheck disable=SC2016  # Expand in the child shell, not this one.
    "${TEST_BASH}" -c '
        # shellcheck source=lib/bash/core/source_helpers.sh
        source "${1}/lib/bash/core/source_helpers.sh"

        source_helpers "${1}/lib/bash" \
            core/check_args \
            core/check_inputs \
            core/format_outputs \
            workflows/filter_alignment
        shift 1
        "$@"
    ' _ "${ROOT_REPO}" "$@" 2>&1
}


# Print each record's read name and chromosome.
function print_qname_rname() {
    run_samtools view -T "${ref_fa}" "${1}" | cut -f 1,3 | sort
}


# Every read kept must sit on the chromosome it had in the input, and the
# expected reads must be kept.
pairs_in="$(print_qname_rname "${in_bam}")"

sp_all="r_sp_i r_sp_mito r_sp_mtr r_sp_tg"
arr_row=(
    "filter_alignment_sc|bam|--mito|r_sc_I r_sc_mito"
    "filter_alignment_sc|cram|--mito|r_sc_I r_sc_mito"
    "filter_alignment_sc|bam||r_sc_I"
    "filter_alignment_sp|bam|--mito --tg --mtr|${sp_all}"
)

for idx in "${!arr_row[@]}"; do
    IFS='|' read -r fnc ext arg exp <<< "${arr_row[idx]}"
    read -r -a arr_arg <<< "${arg}"
    read -r -a arr_exp <<< "${exp}"
    fil_out="${tmp}/out_${idx}.${ext}"
    lbl="${fnc} to ${ext^^} ${arg:-without options}"

    rc=0
    out="$(
        run_filter "${fnc}" \
            --threads 1 \
            --fil_in "${in_bam}" \
            --fil_out "${fil_out}" \
            --ref_fa "${ref_fa}" \
            "${arr_arg[@]}"
    )" || rc=$?

    if [[ "${rc}" -ne 0 || ! -s "${fil_out}" ]]; then
        printf '%s\n' "${out}" > "${dir_log}/reference_order_${idx}.log"
        record_fail "${lbl} failed with a reordered reference (exit ${rc})"
        continue
    fi

    pairs_out="$(print_qname_rname "${fil_out}")"
    ok=true

    # Each kept read keeps its chromosome.
    while IFS= read -r pair; do
        if ! grep -Fxq -- "${pair}" <<< "${pairs_in}"; then ok=false; fi
    done <<< "${pairs_out}"

    # Exactly the expected reads are kept.
    if [[
        "$(cut -f 1 <<< "${pairs_out}" | tr '\n' ' ')" \
            != "$(printf '%s\n' "${arr_exp[@]}" | sort | tr '\n' ' ')"
    ]]; then
        ok=false
    fi

    if [[ "${ok}" == "true" ]]; then
        record_pass "${lbl} keeps each read on its chromosome"
    else
        record_fail \
            "${lbl} moved or lost reads with a reordered reference:" \
            "$(tr '\n' ' ' <<< "${pairs_out}")"
    fi
done


# Filtering the S. pombe output again keeps the input's '@HD' line and gives
# the second '@PG' record a distinct ID.
fil_sp="${tmp}/out_3.bam"
fil_twice="${tmp}/out_twice.bam"
rc=0
out="$(
    run_filter filter_alignment_sp \
        --threads 1 \
        --fil_in "${fil_sp}" \
        --fil_out "${fil_twice}" \
        --mito \
        --tg \
        --mtr
)" || rc=$?
hd_in="$(run_samtools view -H "${in_bam}" | grep '^@HD' || true)"
hd_out="$(run_samtools view -H "${fil_twice}" | grep '^@HD' || true)"
ids_pg="$(
    run_samtools view -H "${fil_twice}" \
        | awk -F '\t' '/^@PG/ && $2 ~ /^ID:filter_alignment_sp/ { print $2 }'
)"

if [[
    "${rc}" -eq 0
        && -n "${hd_in}"
        && "${hd_out}" == "${hd_in}"
        && "$(tr '\n' ' ' <<< "${ids_pg}")" \
            == "ID:filter_alignment_sp ID:filter_alignment_sp.1 "
]]; then
    record_pass "filtering twice keeps '@HD' and gives distinct '@PG' IDs"
else
    printf '%s\n' "${out}" > "${dir_log}/reference_order_twice.log"
    record_fail \
        "filtering twice lost '@HD' or repeated a '@PG' ID (exit ${rc}):" \
        "$(tr '\n' ' ' <<< "${ids_pg}")"
fi


finish
