#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_submit_compute_signal_bam.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.5, GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5).
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="submit compute-signal BAM"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


# Define fixture and output paths for local serial BAM-backed tests.
dir_fix="${ROOT_REPO}/tests/fixtures/compute_signal"
in_se="${dir_fix}/bam/se/tiny_se.bam"
in_pe="${dir_fix}/bam/pe/tiny_pe.bam"

tmp="${TEST_DIR_TMP}/submit_compute_signal_bam"
dir_out="${tmp}/out"
dir_err="${tmp}/logs"
dir_log="${TEST_DIR_LOG}/compute_signal"

fil_out_se_signal="${dir_out}/tiny_se_signal_unadj.bedGraph"
fil_out_se_coord="${dir_out}/tiny_se_coord.bed"
fil_out_pe_signal="${dir_out}/tiny_pe_signal_unadj.bedGraph"
fil_out_pe_coord="${dir_out}/tiny_pe_coord.bed"
fil_out_se_signal_scaled="${dir_out}/tiny_se_signal_scaled.bedGraph"
fil_out_se_signal_frag="${dir_out}/tiny_se_signal_frag.bedGraph"
fil_out_se_signal_norm="${dir_out}/tiny_se_signal_norm.bedGraph"
fil_out_se_signal_usr_frg="${dir_out}/tiny_se_signal_usr_frg.bedGraph"
fil_out_se_coord_usr_frg="${dir_out}/tiny_se_coord_usr_frg.bed"

log_se_signal="${dir_log}/submit_compute_signal_bam_se_signal.log"
log_se_coord="${dir_log}/submit_compute_signal_bam_se_coord.log"
log_pe_signal="${dir_log}/submit_compute_signal_bam_pe_signal.log"
log_pe_coord="${dir_log}/submit_compute_signal_bam_pe_coord.log"
log_se_signal_scaled="${dir_log}/submit_compute_signal_bam_se_signal_scaled.log"
log_se_signal_frag="${dir_log}/submit_compute_signal_bam_se_signal_frag.log"
log_se_signal_norm="${dir_log}/submit_compute_signal_bam_se_signal_norm.log"
log_se_signal_usr_frg="${dir_log}/submit_compute_signal_bam_se_signal_usr_frg.log"
log_se_coord_usr_frg="${dir_log}/submit_compute_signal_bam_se_coord_usr_frg.log"


print_section "${TEST_NAME}"

rm -rf "${tmp}"
mkdir -p "${dir_out}" "${dir_err}" "${dir_log}"

require_env_project env_nam || {
    finish
    exit $?
}

require_files_nonempty \
    "${in_se}" \
    "${in_pe}" || {
    finish
    exit $?
}


# Signal mode: two 10-bp SE alignments produce chromosome-I bedGraph bins.
run_case_compute_signal \
    submit \
    bam \
    "se_signal" \
    "signal" \
    "${in_se}" \
    "${fil_out_se_signal}" \
    "${log_se_signal}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method unadj \
    --siz_bin 10 \
    --engine window \
    --siz_win 20 \
    --csv_scl_fct NA \
    --dp 3

assert_file_nonempty \
    "${fil_out_se_signal}" \
    "signal bedGraph output"

if [[ -s "${fil_out_se_signal}" ]]; then
    assert_pattern_found \
        "${fil_out_se_signal}" \
        $'^I\t0\t10\t10$' \
        "SE signal output has chromosome-I bin I:0-10"

    assert_pattern_found \
        "${fil_out_se_signal}" \
        $'^I\t20\t30\t10$' \
        "SE signal output has chromosome-I bin I:20-30"
fi


# Coord mode: the same SE alignments emit BED-like processed fragments.
run_case_compute_signal \
    submit \
    bam \
    "se_coord" \
    "coord" \
    "${in_se}" \
    "${fil_out_se_coord}" \
    "${log_se_coord}" \
    "${dir_out}" \
    "${dir_err}" \
    ""

assert_file_nonempty \
    "${fil_out_se_coord}" \
    "coord BED output"

if [[ -s "${fil_out_se_coord}" ]]; then
    assert_pattern_found \
        "${fil_out_se_coord}" \
        $'^I\t0\t10\t10$' \
        "SE coord output has chromosome-I fragment I:0-10"

    assert_pattern_found \
        "${fil_out_se_coord}" \
        $'^I\t20\t30\t10$' \
        "SE coord output has chromosome-I fragment I:20-30"
fi


# Signal mode: two PE fragments cover bins from I:10-60.
run_case_compute_signal \
    submit \
    bam \
    "pe_signal" \
    "signal" \
    "${in_pe}" \
    "${fil_out_pe_signal}" \
    "${log_pe_signal}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method unadj \
    --siz_bin 10 \
    --csv_scl_fct NA \
    --dp 3

assert_file_nonempty \
    "${fil_out_pe_signal}" \
    "PE signal bedGraph output"

if [[ -s "${fil_out_pe_signal}" ]]; then
    assert_pattern_found \
        "${fil_out_pe_signal}" \
        $'^I\t10\t20\t10$' \
        "PE signal output has chromosome-I bin I:10-20"

    assert_pattern_found \
        "${fil_out_pe_signal}" \
        $'^I\t40\t50\t10$' \
        "PE signal output has chromosome-I bin I:40-50"
fi


# Coord mode: PE output emits one BED-like row per leftmost proper pair.
run_case_compute_signal \
    submit \
    bam \
    "pe_coord" \
    "coord" \
    "${in_pe}" \
    "${fil_out_pe_coord}" \
    "${log_pe_coord}" \
    "${dir_out}" \
    "${dir_err}" \
    ""

assert_file_nonempty \
    "${fil_out_pe_coord}" \
    "PE coord BED output"

if [[ -s "${fil_out_pe_coord}" ]]; then
    assert_pattern_found \
        "${fil_out_pe_coord}" \
        $'^I\t10\t40\t30$' \
        "PE coord output has chromosome-I fragment I:10-40"

    assert_pattern_found \
        "${fil_out_pe_coord}" \
        $'^I\t40\t60\t20$' \
        "PE coord output has chromosome-I fragment I:40-60"
fi


# Scaling factor and prefix propagation: raw 10-bp SE bins scaled by 2.
run_case_compute_signal \
    submit \
    bam \
    "se_signal_scaled" \
    "signal" \
    "${in_se}" \
    "${fil_out_se_signal_scaled}" \
    "${log_se_signal_scaled}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method unadj \
    --siz_bin 10 \
    --csv_scl_fct 2 \
    --dp 3

assert_file_nonempty \
    "${fil_out_se_signal_scaled}" \
    "scaled SE signal output"

if [[ -s "${fil_out_se_signal_scaled}" ]]; then
    assert_pattern_found \
        "${fil_out_se_signal_scaled}" \
        $'^I\t0\t10\t20$' \
        "scaled SE signal output has I:0-10 = 20"

    assert_pattern_found \
        "${fil_out_se_signal_scaled}" \
        $'^I\t20\t30\t20$' \
        "scaled SE signal output has I:20-30 = 20"
fi


# Fragment-length normalization: each 10-bp SE fragment contributes 1.
run_case_compute_signal \
    submit \
    bam \
    "se_signal_frag" \
    "signal" \
    "${in_se}" \
    "${fil_out_se_signal_frag}" \
    "${log_se_signal_frag}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method frag \
    --siz_bin 10 \
    --csv_scl_fct NA \
    --dp 3

assert_file_nonempty \
    "${fil_out_se_signal_frag}" \
    "frag-normalized SE signal output"

if [[ -s "${fil_out_se_signal_frag}" ]]; then
    assert_pattern_found \
        "${fil_out_se_signal_frag}" \
        $'^I\t0\t10\t1$' \
        "frag-normalized SE signal output has I:0-10 = 1"

    assert_pattern_found \
        "${fil_out_se_signal_frag}" \
        $'^I\t20\t30\t1$' \
        "frag-normalized SE signal output has I:20-30 = 1"
fi


# Normalized coverage divides fragment-normalized signal by total fragments.
run_case_compute_signal \
    submit \
    bam \
    "se_signal_norm" \
    "signal" \
    "${in_se}" \
    "${fil_out_se_signal_norm}" \
    "${log_se_signal_norm}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method norm \
    --siz_bin 10 \
    --csv_scl_fct NA \
    --dp 3

assert_file_nonempty \
    "${fil_out_se_signal_norm}" \
    "norm SE signal output"

if [[ -s "${fil_out_se_signal_norm}" ]]; then
    assert_pattern_found \
        "${fil_out_se_signal_norm}" \
        $'^I\t0\t10\t0.5$' \
        "norm SE signal output has I:0-10 = 0.5"

    assert_pattern_found \
        "${fil_out_se_signal_norm}" \
        $'^I\t20\t30\t0.5$' \
        "norm SE signal output has I:20-30 = 0.5"
fi


# Fixed SE fragment length extends reads to 20 bp in signal mode.
run_case_compute_signal \
    submit \
    bam \
    "se_signal_usr_frg" \
    "signal" \
    "${in_se}" \
    "${fil_out_se_signal_usr_frg}" \
    "${log_se_signal_usr_frg}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method unadj \
    --siz_bin 10 \
    --csv_scl_fct NA \
    --csv_usr_frg 20 \
    --dp 3

assert_file_nonempty \
    "${fil_out_se_signal_usr_frg}" \
    "usr_frg SE signal output"

if [[ -s "${fil_out_se_signal_usr_frg}" ]]; then
    assert_pattern_found \
        "${fil_out_se_signal_usr_frg}" \
        $'^I\t0\t10\t10$' \
        "usr_frg SE signal output has I:0-10 = 10"

    assert_pattern_found \
        "${fil_out_se_signal_usr_frg}" \
        $'^I\t10\t20\t20$' \
        "usr_frg SE signal output has I:10-20 = 20"

    assert_pattern_found \
        "${fil_out_se_signal_usr_frg}" \
        $'^I\t20\t30\t10$' \
        "usr_frg SE signal output has I:20-30 = 10"
fi


# Fixed SE fragment length is reflected in coord-mode BED intervals.
run_case_compute_signal \
    submit \
    bam \
    "se_coord_usr_frg" \
    "coord" \
    "${in_se}" \
    "${fil_out_se_coord_usr_frg}" \
    "${log_se_coord_usr_frg}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --csv_usr_frg 20

assert_file_nonempty \
    "${fil_out_se_coord_usr_frg}" \
    "usr_frg SE coord output"

if [[ -s "${fil_out_se_coord_usr_frg}" ]]; then
    assert_pattern_found \
        "${fil_out_se_coord_usr_frg}" \
        $'^I\t0\t20\t20$' \
        "usr_frg SE coord output has chromosome-I fragment I:0-20"

    assert_pattern_found \
        "${fil_out_se_coord_usr_frg}" \
        $'^I\t10\t30\t20$' \
        "usr_frg SE coord output has chromosome-I fragment I:10-30"
fi


# Check what reaches the tool for '--siz_win' and retired '--chr_siz'. Read the
# run log's command, since a dropped option still yields output.
log_fwd="${log_se_signal}"

assert_file_nonempty \
    "${log_fwd}" \
    "submit signal stderr log for the forwarding contract"

if [[ -s "${log_fwd}" ]]; then
    assert_pattern_found \
        "${log_fwd}" \
        "run_py compute_signal .*--siz_win 20" \
        "submit signal forwards the supplied '--siz_win'"

    assert_pattern_absent \
        "${log_fwd}" \
        "--chr_siz" \
        "submit signal no longer forwards '--chr_siz'"
fi

log_coord="${log_se_coord}"

assert_file_nonempty \
    "${log_coord}" \
    "submit coord stderr log for the forwarding contract"

if [[ -s "${log_coord}" ]]; then
    assert_pattern_absent \
        "${log_coord}" \
        "run_py compute_signal .*--siz_win" \
        "submit coord omits '--siz_win'"

    assert_pattern_absent \
        "${log_coord}" \
        "run_py compute_signal .*--engine" \
        "submit coord omits '--engine'"

    assert_pattern_absent \
        "${log_coord}" \
        "run_py compute_signal .*--siz_bin " \
        "submit coord passes no '--siz_bin' to BED output"

    assert_pattern_absent \
        "${log_coord}" \
        "run_py compute_signal .*--dp " \
        "submit coord passes no '--dp' to BED output"

    assert_pattern_found \
        "${log_coord}" \
        "run_py compute_signal .*--fil_out" \
        "submit coord run log records the built command"
fi

# Validation contract for '--siz_win': with the 'window' engine, which uses it,
# a nonpositive or nonnumeric value is rejected before any job is built.
for val_bad in 0 abc; do
    out_bad="$(
        bash "${ROOT_REPO}/bin/submit_compute_signal.sh" \
            --mode signal \
            --csv_fil_in "${in_se}" \
            --csv_fil_out "${fil_out_se_signal}" \
            --dir_eo "${dir_err}" \
            --siz_bin 10 \
            --engine window \
            --siz_win "${val_bad}" 2>&1
    )" || true

    if [[ "${out_bad}" == *"'--siz_win' was assigned"* ]]; then
        record_pass "submit rejects an invalid '--siz_win ${val_bad}'"
    else
        record_fail "submit did not reject '--siz_win ${val_bad}' itself"
    fi
done

# With neither option given, the tool gets '--engine chrom' sans '--siz_win',
# since the 'chrom' engine does not use it.
log_dflt="${log_se_signal_frag}"

assert_file_nonempty \
    "${log_dflt}" \
    "submit signal stderr log for the default contract"

if [[ -s "${log_dflt}" ]]; then
    assert_pattern_found \
        "${log_dflt}" \
        "run_py compute_signal .*--engine chrom" \
        "submit forwards the default '--engine chrom'"

    assert_pattern_absent \
        "${log_dflt}" \
        "run_py compute_signal .*--siz_win" \
        "submit does not forward '--siz_win' to the 'chrom' engine"
fi


# Validation contract for '--engine': only 'chrom' and 'window' are accepted.
for eng_bad in chrm windowed bogus; do
    out_bad="$(
        bash "${ROOT_REPO}/bin/submit_compute_signal.sh" \
            --mode signal \
            --csv_fil_in "${in_se}" \
            --csv_fil_out "${fil_out_se_signal}" \
            --dir_eo "${dir_err}" \
            --siz_bin 10 \
            --engine "${eng_bad}" 2>&1
    )" || true

    if [[ "${out_bad}" == *"'--engine' must be 'chrom' or 'window'"* ]]; then
        record_pass "submit rejects an invalid '--engine ${eng_bad}'"
    else
        record_fail "submit did not reject '--engine ${eng_bad}' itself"
    fi
done


# Report lists: an explicit list overrides the derived default, so assert the
# written values, which catches flags wired to the wrong sample.
dir_rep="${tmp}/reports"
mkdir -p "${dir_rep}"

bash "${ROOT_REPO}/bin/submit_compute_signal.sh" \
    --mode signal \
    --csv_fil_in "${in_se},${in_pe}" \
    --csv_fil_out "${dir_rep}/se.bedGraph,${dir_rep}/pe.bedGraph" \
    --csv_report_n_frg "${dir_rep}/se.n_frg.txt,${dir_rep}/pe.n_frg.txt" \
    --csv_report_n_ovlp "${dir_rep}/se.n_ovlp.txt,${dir_rep}/pe.n_ovlp.txt" \
    --dir_eo "${dir_err}" \
    --siz_bin 10 \
    --method unadj \
    > /dev/null 2>&1 || true

assert_file_exact_line \
    "${dir_rep}/se.n_frg.txt" \
    "2" \
    "submit SE fragment count is 2"

assert_file_exact_line \
    "${dir_rep}/se.n_ovlp.txt" \
    "2" \
    "submit SE fragment-bin overlap count is 2"

assert_file_exact_line \
    "${dir_rep}/pe.n_ovlp.txt" \
    "5" \
    "submit PE overlap count is 5, proving per-sample report paths"

assert_file_nonempty \
    "${dir_rep}/se.bedGraph" \
    "submit still writes the track when reports are requested"

dir_only="${tmp}/report_only"
mkdir -p "${dir_only}"

bash "${ROOT_REPO}/bin/submit_compute_signal.sh" \
    --mode signal \
    --csv_fil_in "${in_se}" \
    --csv_report_n_frg "${dir_only}/se.n_frg.txt" \
    --csv_report_n_ovlp "${dir_only}/se.n_ovlp.txt" \
    --dir_eo "${dir_err}" \
    --siz_bin 10 \
    > /dev/null 2>&1 || true

assert_file_exact_line "${dir_only}/se.n_frg.txt" "2" \
    "submit report-only writes the fragment count"

if [[ -n "$(find "${dir_only}" -maxdepth 1 -name '*.bdg' 2>/dev/null)" ]]; then
    record_fail "submit report-only unexpectedly wrote a track"
else
    record_pass "submit report-only writes no track"
fi

out_bad="$(
    bash "${ROOT_REPO}/bin/submit_compute_signal.sh" \
        --mode signal \
        --csv_fil_in "${in_se}" \
        --dir_eo "${dir_err}" \
        --siz_bin 10 2>&1
)" || true

if [[ "${out_bad}" == *"csv_fil_out"* ]]; then
    record_pass "submit requires an output when no report is requested"
else
    record_fail "submit accepted a run with neither output nor reports"
fi

out_bad="$(
    bash "${ROOT_REPO}/bin/submit_compute_signal.sh" \
        --mode coord \
        --csv_fil_in "${in_se}" \
        --csv_report_n_frg "${dir_only}/x.n_frg.txt" \
        --dir_eo "${dir_err}" 2>&1
)" || true

if [[ "${out_bad}" == *"csv_fil_out"* ]]; then
    record_pass "submit coord still requires an output despite a report list"
else
    record_fail "submit coord accepted a report list in place of an output"
fi


# Value correctness: compare against the CLI on the same input, since fixture
# constants alone would pass a wrapper that paired paths with the wrong sample.
dir_ref="${tmp}/reference_counts"
mkdir -p "${dir_ref}"

if \
    PYTHONDONTWRITEBYTECODE=1 \
    "${TEST_MANAGED_PYTHON}" \
        -m protocol_chipseq_signal_norm.cli.compute_signal \
        --fil_in "${in_pe}" \
        --siz_bin 10 \
        --report_n_frg "${dir_ref}/direct.n_frg.txt" \
        --report_n_ovlp "${dir_ref}/direct.n_ovlp.txt" \
        > /dev/null 2>&1
then
    assert_files_equal \
        "${dir_rep}/pe.n_frg.txt" \
        "${dir_ref}/direct.n_frg.txt" \
        "submit PE fragment count equals a direct compute_signal.py run"

    assert_files_equal \
        "${dir_rep}/pe.n_ovlp.txt" \
        "${dir_ref}/direct.n_ovlp.txt" \
        "submit PE overlap count equals a direct compute_signal.py run"
else
    record_fail "direct compute_signal.py reference run failed"
fi


# Reports with BED output: counting precedes the output branch, so reports are
# written here too, and '--siz_bin' stops being ignored once '--report_n_ovlp'
# is given.
dir_bed="${tmp}/report_bed"
mkdir -p "${dir_bed}"

bash "${ROOT_REPO}/bin/submit_compute_signal.sh" \
    --mode coord \
    --csv_fil_in "${in_pe}" \
    --csv_fil_out "${dir_bed}/pe.bed" \
    --dir_eo "${dir_err}" \
    > /dev/null 2>&1 || true

assert_file_nonempty \
    "${dir_bed}/pe.bed" \
    "submit coord writes BED output"

if \
    PYTHONDONTWRITEBYTECODE=1 \
    "${TEST_MANAGED_PYTHON}" \
        -m protocol_chipseq_signal_norm.cli.compute_signal \
        --fil_in "${in_pe}" \
        --fil_out "${dir_bed}/direct.bed" \
        --siz_bin 10 \
        --report_n_frg "${dir_bed}/bed.n_frg.txt" \
        --report_n_ovlp "${dir_bed}/bed.n_ovlp.txt" \
        > /dev/null 2>&1
then
    assert_file_nonempty \
        "${dir_bed}/direct.bed" \
        "BED output is written alongside reports"

    assert_files_equal \
        "${dir_bed}/bed.n_ovlp.txt" \
        "${dir_rep}/pe.n_ovlp.txt" \
        "BED-mode fragment-bin overlap count matches the bedGraph-mode value"
else
    record_fail "reports alongside BED output failed"
fi


# '--method count' through the wrapper, with 3-bp bins: each 10-bp read fills
# exactly one 10-bp bin, where 'count' and 'frag' would both give 1.
fil_out_se_signal_count="${dir_out}/se_signal_count.bedGraph"
log_se_signal_count="${dir_log}/submit_compute_signal_se_count.log"

run_case_compute_signal \
    submit \
    bam \
    "se_signal_count" \
    "signal" \
    "${in_se}" \
    "${fil_out_se_signal_count}" \
    "${log_se_signal_count}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method count \
    --siz_bin 3 \
    --csv_scl_fct NA \
    --dp 3

assert_file_nonempty \
    "${fil_out_se_signal_count}" \
    "count SE signal output"

if [[ -s "${fil_out_se_signal_count}" ]]; then
    assert_pattern_found \
        "${fil_out_se_signal_count}" \
        $'^I\t0\t3\t1$' \
        "count SE signal deposits a whole 1 at I:0-3"

    # A partly covered bin still takes a whole unit; 'frag' gives 0.1 here.
    assert_pattern_found \
        "${fil_out_se_signal_count}" \
        $'^I\t9\t12\t1$' \
        "count SE signal gives a partly covered bin a whole 1"

    if \
        awk \
            -F'\t' \
            '$4 !~ /^[0-9]+$/ { bad = 1 } END { exit bad ? 1 : 0 }' \
            "${fil_out_se_signal_count}"
    then
        record_pass "every count value is an integer"
    else
        record_fail "count track carries a non-integer value"
    fi
fi


# Match the method diagnostic, not exit status: an unrelated argument fault
# also exits non-zero, so a status check would pass for a valid method.
arr_mth_gone=(
    r raw u unadjusted s smp simple f frg len nrm normalized bogus
)

for retired in "${arr_mth_gone[@]}"; do
    out_rej="$(
        bash "${ROOT_REPO}/bin/submit_compute_signal.sh" \
            --mode signal \
            --method "${retired}" \
            --csv_fil_in "${in_se}" \
            --csv_fil_out "${dir_out}/reject.bedGraph" 2>&1 || true
    )"

    if [[ "${out_rej}" == *"invalid value for '--method'"* ]]; then
        record_pass "wrapper rejects retired method spelling '${retired}'"
    else
        record_fail "wrapper did not reject method spelling '${retired}'"
    fi
done


# Read the accepted vocabulary out of the tool itself, so a method added to
# 'METHOD_CANON' without a matching wrapper arm fails here.
mapfile -t arr_mth_keep < <(
    "${TEST_MANAGED_PYTHON}" -c \
        "from protocol_chipseq_signal_norm.cli.compute_signal import \
METHOD_CANON; print(chr(10).join(METHOD_CANON))"
)

if [[ "${#arr_mth_keep[@]}" -eq 0 ]]; then
    record_fail "could not read the signal method vocabulary"
fi

# The same probe stays silent for every kept spelling, which is what makes the
# loop above discriminating rather than inert.
for kept in "${arr_mth_keep[@]}"; do
    out_keep="$(
        bash "${ROOT_REPO}/bin/submit_compute_signal.sh" \
            --mode signal \
            --method "${kept}" \
            --csv_fil_in "${in_se}" \
            --csv_fil_out "${dir_out}/keep.bedGraph" 2>&1 || true
    )"

    if [[ "${out_keep}" == *"invalid value for '--method'"* ]]; then
        record_fail "wrapper wrongly rejected kept method spelling '${kept}'"
    else
        record_pass "wrapper accepts kept method spelling '${kept}'"
    fi
done


# shellcheck source=lib/bash/core/format_outputs.sh
source "${ROOT_REPO}/lib/bash/core/format_outputs.sh"

# Read the catch-all wording at run time rather than as a literal, as a pinned
# one went stale when the message was reworded, and the check passed
# unconditionally.
function read_depo_msg() {
    summarize_sig_depo "${1}" "" 2>&1 \
        | sed -n "s/^.*adjustment: //; s/: .--method .*\$//p"
}

msg_catch_all="$(read_depo_msg "__no_such_method__")"

if [[ -z "${msg_catch_all}" ]]; then
    record_fail "could not read the catch-all summary message"
fi

for accepted in unadj frag norm nc count cpm; do
    if [[ "$(read_depo_msg "${accepted}")" == "${msg_catch_all}" ]]; then
        record_fail "'${accepted}' has no summary message of its own"
    else
        record_pass "'${accepted}' has its own summary message"
    fi
done


finish
