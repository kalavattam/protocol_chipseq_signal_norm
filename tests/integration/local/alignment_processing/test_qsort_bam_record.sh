#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_qsort_bam_record.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="qsort BAM/CRAM pipeline record"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


# Define fixture and output paths. The input already has the record line that
# 'align_fastqs' writes, and the sort's record must come after it
# ('OUTPUT.ALIGNMENT.RECORD').
dir_fix="${ROOT_REPO}/tests/fixtures/calculate_scaling_factor"
in_bam="${dir_fix}/bam/prior_record.bam"
in_cram="${dir_fix}/cram/prior_record.cram"

ref_fa="${dir_fix}/reference/tiny.fa"

tmp="${TEST_DIR_TMP}/qsort_bam_record"
lin_aln=$'@CO\tpipeline: chain=align_fastqs'


print_section "${TEST_NAME}"

rm -rf "${tmp}"
mkdir -p "${tmp}"

require_env_project env_nam || {
    finish
    exit $?
}

# CRAM writing reads the reference's '.fai', which 'make.sh' builds; without
# it, Samtools would write one beside the fixture.
require_files_nonempty \
    "${in_bam}" \
    "${in_cram}" \
    "${ref_fa}" \
    "${ref_fa}.fai" || {
    finish
    exit $?
}


# Run the helper.
function run_qsort() {
    # shellcheck disable=SC2016  # Expand in the child shell, not this one.
    "${TEST_BASH}" -c '
        # shellcheck source=lib/bash/core/source_helpers.sh
        source "${1}/lib/bash/core/source_helpers.sh"

        source_helpers "${1}/lib/bash" workflows/process_alignments
        shift 1
        qsort_file_alignments "$@"
    ' _ "${ROOT_REPO}" "$@"
}


# Print an alignment file's '@CO' lines; reading adds no '@PG' line.
function print_co() {
    run_samtools view -H --no-PG -T "${ref_fa}" "${1}" | grep '^@CO' || true
}


# Print the expected path lines from 'key path' pairs.
function print_pth_exp() {
    while (( $# > 1 )); do
        printf '@CO\tpipeline-run: --%s=%s\n' "${1}" "${2}"
        shift 2
    done
}


# label|input|output|threads
arr_row=(
    "BAM|${in_bam}|${tmp}/out_bam/x.qnam.bam|1"
    "BAM, two threads|${in_bam}|${tmp}/out_bam_2/x.qnam.bam|2"
    "CRAM|${in_cram}|${tmp}/out_cram/x.qnam.cram|1"
)

for row in "${arr_row[@]}"; do
    IFS='|' read -r lbl fil_in fil_out thr <<< "${row}"
    dir_out="$(dirname "${fil_out}")"
    mkdir -p "${dir_out}"

    ref=""
    exp_cnt=$'@CO\tpipeline: chain=qsort_bam\n@CO\tpipeline: --fil_in='
    exp_cnt+="${fil_in##*/}"
    arr_pth=( fil_in "${fil_in}" )
    if [[ "${fil_in}" == *.cram ]]; then
        ref="${ref_fa}"
        exp_cnt+=$'\n@CO\tpipeline: --ref_fa=tiny.fa'
        arr_pth+=( ref_fa "${ref_fa}" )
    fi
    arr_pth+=( fil_out "${fil_out}" )

    rc=0
    run_qsort \
        "${thr}" "${fil_in}" "${fil_out}" "${ref}" \
        "${dir_out}/qsort.out" "${dir_out}/qsort.err" \
        > "${dir_out}/run.log" 2>&1 || rc=$?
    if [[ "${rc}" -ne 0 || ! -s "${fil_out}" ]]; then
        record_fail "${lbl}: sort failed (exit ${rc})"
        continue
    fi

    assert_alignment_record \
        "${fil_out}" "${ref_fa}" qsort_bam "${thr}" \
        "${exp_cnt}" "$(print_pth_exp "${arr_pth[@]}")" "" "${lbl}" \
        || true

    # The earlier record is kept, ahead of the sort's.
    co="$(print_co "${fil_out}")"
    if [[
        "${co}" == "${lin_aln}"$'\n@CO\tpipeline: chain=qsort_bam'*
    ]]; then
        record_pass "${lbl}: the input's earlier record is kept first"
    else
        record_fail "${lbl}: the input's earlier record is lost or misplaced"
    fi

    # A direct call to the library gives the library function alone.
    if [[
        "${co}" == *$'calls=process_alignments.sh::qsort_file_alignments\n'*
    ]]; then
        record_pass "${lbl}: the call path is the library alone"
    else
        record_fail "${lbl}: the call path is wrong for a direct call"
    fi

    # The sort still holds every record, sorted by queryname.
    if [[
        "$(run_samtools view -c -T "${ref_fa}" "${fil_out}")" \
            == "$(run_samtools view -c -T "${ref_fa}" "${fil_in}")"
            && "$(run_samtools view -H -T "${ref_fa}" "${fil_out}")" \
                == *$'\tSO:queryname'*
    ]]; then
        record_pass "${lbl}: every record is kept, sorted by queryname"
    else
        record_fail "${lbl}: records lost, or the file is not name-sorted"
    fi

    leftover="$(
        find "${dir_out}" \
            -name '*.header.sam' \
            -o -name '*.record.bam' \
            -o -name '*.tmp.*'
    )" || true
    if [[ -n "${leftover}" ]]; then
        record_fail "${lbl}: the record's temporary files are left behind"
    else
        record_pass "${lbl}: the record's temporary files are removed"
    fi
done


# Two thread counts give the same content lines and different run lines.
co_1="$(print_co "${tmp}/out_bam/x.qnam.bam")"
co_2="$(print_co "${tmp}/out_bam_2/x.qnam.bam")"
if [[
    -n "${co_1}"
        && "$(grep 'pipeline: ' <<< "${co_1}")" \
            == "$(grep 'pipeline: ' <<< "${co_2}")"
        && "$(grep 'pipeline-run: ' <<< "${co_1}")" \
            != "$(grep 'pipeline-run: ' <<< "${co_2}")"
]]; then
    record_pass "two thread counts: same content lines, different run lines"
else
    record_fail "two thread counts: content lines differ or run lines match"
fi


# Through the driver: 'submit' calls the library, so the call path names both,
# and the record names the requested environment.
dir_drv="${tmp}/driver"
mkdir -p "${dir_drv}/out" "${dir_drv}/logs"
rc=0
"${TEST_BASH}" "${ROOT_REPO}/bin/submit_qsort_bam.sh" \
    --env_nam "${env_nam}" \
    --dir_scr "${ROOT_REPO}/bin" \
    --threads 1 \
    --csv_fil_in "${in_bam}" \
    --dir_out "${dir_drv}/out" \
    --dir_eo "${dir_drv}/logs" \
    --nam_job test_qsort_record \
    > "${dir_drv}/run.log" 2>&1 || rc=$?

fil_drv="${dir_drv}/out/prior_record.qnam.bam"
cnt_drv=$'@CO\tpipeline: chain=qsort_bam\n'
cnt_drv+=$'@CO\tpipeline: --fil_in=prior_record.bam'
if [[ "${rc}" -ne 0 || ! -s "${fil_drv}" ]]; then
    record_fail "driver run failed (exit ${rc}); see '${dir_drv}/run.log'"
else
    assert_alignment_record \
        "${fil_drv}" "" qsort_bam 1 \
        "${cnt_drv}" \
        "$(print_pth_exp fil_in "${in_bam}" fil_out "${fil_drv}")" \
        "" "driver" \
        || true

    co="$(print_co "${fil_drv}")"
    if [[
        "${co}" == *$'pipeline-run: calls=submit_qsort_bam.sh > '*
            && "${co}" == *$'process_alignments.sh::qsort_file_alignments\n'*
            && "${co}" == *$'pipeline-run: env='"${env_nam}"$'\n'*
    ]]; then
        record_pass "driver: the call path and environment are recorded"
    else
        record_fail "driver: the call path or environment line is wrong"
        grep 'pipeline-run: ' <<< "${co}" >&2 || true
    fi
fi


finish
