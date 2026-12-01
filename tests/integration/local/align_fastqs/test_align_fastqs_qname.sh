#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_align_fastqs_qname.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="align-fastqs queryname copy"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


# Define fixture and output paths.
#
# '--qname' name-sorts the final duplicate-marked alignments, so the copy holds
# the same records and flags. In the 'qname' reads, 'dup_a' and 'dup_b' are one
# fragment under two names, so Step 4 marks one of them.
dir_fix="${ROOT_REPO}/tests/fixtures/align_fastqs"
ref_rpt="${dir_fix}/reference/repeat.fa"
idx_bt2="${dir_fix}/bowtie2/repeat"
idx_bwa="${dir_fix}/bwa/repeat.fa"

ref_fa="${ref_rpt}"
fq_1="${dir_fix}/fastq/pe/qname_pe_R1.atria.fastq.gz"
fq_2="${dir_fix}/fastq/pe/qname_pe_R2.atria.fastq.gz"

tmp="${TEST_DIR_TMP}/align_fastqs_qname"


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
    "${ref_rpt}" \
    "${ref_rpt}.fai" \
    "${fq_1}" \
    "${fq_2}" \
    "${idx_bt2}.1.bt2" \
    "${idx_bwa}.bwt" || {
    finish
    exit $?
}


# Run the helper.
function run_helper() {
    # shellcheck disable=SC2016  # Expand in the child shell, not this one.
    "${TEST_BASH}" -c '
        # shellcheck source=lib/bash/core/source_helpers.sh
        source "${1}/lib/bash/core/source_helpers.sh"

        source_helpers "${1}/lib/bash" \
            core/check_args \
            core/check_inputs \
            core/format_outputs \
            workflows/align_fastqs
        shift 1
        align_fastqs "$@"
    ' _ "${ROOT_REPO}" --threads 1 "$@" 2>&1
}


# Print an alignment file's records, sorted as text.
function print_recs() {
    run_samtools view -T "${ref_fa}" "${1}" | LC_ALL=C sort
}


# label|arguments|output format
a_bt2="--aligner bowtie2 --index ${idx_bt2} --fq_2 ${fq_2}"
arr_row=(
    "Bowtie 2 PE|${a_bt2}|bam"
    "Bowtie 2 PE, CRAM|${a_bt2}|cram"
    "BWA-MEM SE|--aligner bwa --index ${idx_bwa}|bam"
)

for idx in "${!arr_row[@]}"; do
    IFS='|' read -r lbl arg ext <<< "${arr_row[idx]}"
    read -r -a arr_arg <<< "${arg}"
    dir_out="${tmp}/out_${idx}"
    fil_out="${dir_out}/x.${ext}"
    fil_qnm="${dir_out}/x.qnam.${ext}"
    arr_ref=()
    if [[ "${ext}" == "cram" ]]; then arr_ref=( --ref_fa "${ref_fa}" ); fi

    mkdir -p "${dir_out}"
    rc=0
    out="$(
        run_helper \
            "${arr_arg[@]}" \
            --fq_1 "${fq_1}" \
            "${arr_ref[@]}" \
            --qname \
            --fil_out "${fil_out}"
    )" || rc=$?

    if [[ "${rc}" -ne 0 ]]; then
        record_fail "${lbl}: exit ${rc}"
        printf '%s\n' "${out}" >&2
        continue
    fi

    # Only the final file, its index, the duplicate statistics, and the copy
    # remain.
    got="$(
        cd "${dir_out}" && find . -type f | LC_ALL=C sort | paste -sd ' ' -
    )"
    idx_ext="bai"
    if [[ "${ext}" == "cram" ]]; then idx_ext="crai"; fi
    exp="./x.${ext} ./x.${ext}.${idx_ext} ./x.markdup.txt.gz ./x.qnam.${ext}"

    if [[ "${got}" == "${exp}" ]]; then
        record_pass \
            "${lbl}: writes the final file, its index, the statistics, and" \
            "the copy"
    else
        record_fail "${lbl}: wrote '${got}', expected '${exp}'"
        continue
    fi

    if
        run_samtools view -H -T "${ref_fa}" "${fil_qnm}" \
            | grep -q $'^@HD\t.*SO:queryname'
    then
        record_pass "${lbl}: the copy is sorted by queryname"
    else
        record_fail "${lbl}: the copy is not sorted by queryname"
    fi

    if cmp -s <(print_recs "${fil_out}") <(print_recs "${fil_qnm}"); then
        record_pass "${lbl}: the copy holds the final file's records"
    else
        record_fail "${lbl}: the copy's records differ from the final file's"
    fi

    n_dup_out="$(run_samtools view -c -f 1024 -T "${ref_fa}" "${fil_out}")"
    n_dup_qnm="$(run_samtools view -c -f 1024 -T "${ref_fa}" "${fil_qnm}")"

    if [[ "${n_dup_out}" -gt 0 && "${n_dup_qnm}" -eq "${n_dup_out}" ]]; then
        record_pass \
            "${lbl}: the copy carries every duplicate flag (${n_dup_out})"
    else
        record_fail \
            "${lbl}: duplicate flags, final ${n_dup_out}, copy ${n_dup_qnm}"
    fi
done


finish
