#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_execute_compute_signal_bam.sh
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

TEST_NAME="execute compute-signal BAM"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


# Define fixture and output paths for the execute-to-submit BAM path.
dir_fix="${ROOT_REPO}/tests/fixtures/compute_signal"
in_se="${dir_fix}/bam/se/tiny_se.bam"
in_pe="${dir_fix}/bam/pe/tiny_pe.bam"

tmp="${TEST_DIR_TMP}/execute_compute_signal_bam"
dir_out="${tmp}/out"
dir_err="${tmp}/logs"
dir_log="${TEST_DIR_LOG}/compute_signal"

fil_out_se_signal="${dir_out}/tiny_se.bedGraph"
log_se_signal="${dir_log}/execute_compute_signal_bam_se_signal.log"

fil_out_se_coord="${dir_out}/tiny_se.bed"
log_se_coord="${dir_log}/execute_compute_signal_bam_se_coord.log"

fil_out_pe_signal="${dir_out}/tiny_pe.bedGraph"
log_pe_signal="${dir_log}/execute_compute_signal_bam_pe_signal.log"

fil_out_pe_coord="${dir_out}/tiny_pe.bed"
log_pe_coord="${dir_log}/execute_compute_signal_bam_pe_coord.log"

fil_out_se_signal_scaled="${dir_out}/scaled.tiny_se.bedGraph"
log_se_signal_scaled="${dir_log}/execute_compute_signal_bam_se_signal_scaled.log"

fil_out_se_signal_usr_frg="${dir_out}/usr_frg_signal.tiny_se.bedGraph"
log_se_signal_usr_frg="${dir_log}/execute_compute_signal_bam_se_signal_usr_frg.log"

fil_out_se_coord_usr_frg="${dir_out}/usr_frg_coord.tiny_se.bed"
log_se_coord_usr_frg="${dir_log}/execute_compute_signal_bam_se_coord_usr_frg.log"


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
    execute \
    bam \
    "se_signal" \
    "signal" \
    "${in_se}" \
    "bedGraph" \
    "${log_se_signal}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method unadj \
    --siz_bin 10 \
    --engine window \
    --siz_win 20 \
    --csv_scl_fct NA

assert_file_nonempty \
    "${fil_out_se_signal}" \
    "execute SE signal bedGraph output"

if [[ -s "${fil_out_se_signal}" ]]; then
    assert_pattern_found \
        "${fil_out_se_signal}" \
        $'^I\t0\t10\t10$' \
        "execute SE signal output has chromosome-I bin I:0-10"

    assert_pattern_found \
        "${fil_out_se_signal}" \
        $'^I\t20\t30\t10$' \
        "execute SE signal output has chromosome-I bin I:20-30"
fi


# Coord mode: the same SE alignments emit BED-like processed fragments.
run_case_compute_signal \
    execute \
    bam \
    "se_coord" \
    "coord" \
    "${in_se}" \
    "bed" \
    "${log_se_coord}" \
    "${dir_out}" \
    "${dir_err}" \
    ""

assert_file_nonempty \
    "${fil_out_se_coord}" \
    "execute SE coord BED output"

if [[ -s "${fil_out_se_coord}" ]]; then
    assert_pattern_found \
        "${fil_out_se_coord}" \
        $'^I\t0\t10\t10$' \
        "execute SE coord output has chromosome-I fragment I:0-10"

    assert_pattern_found \
        "${fil_out_se_coord}" \
        $'^I\t20\t30\t10$' \
        "execute SE coord output has chromosome-I fragment I:20-30"
fi


# Signal mode: two PE fragments cover bins from I:10-60.
run_case_compute_signal \
    execute \
    bam \
    "pe_signal" \
    "signal" \
    "${in_pe}" \
    "bedGraph" \
    "${log_pe_signal}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method unadj \
    --siz_bin 10 \
    --csv_scl_fct NA

assert_file_nonempty \
    "${fil_out_pe_signal}" \
    "execute PE signal bedGraph output"

if [[ -s "${fil_out_pe_signal}" ]]; then
    assert_pattern_found \
        "${fil_out_pe_signal}" \
        $'^I\t10\t20\t10$' \
        "execute PE signal output has chromosome-I bin I:10-20"

    assert_pattern_found \
        "${fil_out_pe_signal}" \
        $'^I\t40\t50\t10$' \
        "execute PE signal output has chromosome-I bin I:40-50"
fi


# Coord mode: PE output emits one BED-like row per leftmost proper pair.
run_case_compute_signal \
    execute \
    bam \
    "pe_coord" \
    "coord" \
    "${in_pe}" \
    "bed" \
    "${log_pe_coord}" \
    "${dir_out}" \
    "${dir_err}" \
    ""

assert_file_nonempty \
    "${fil_out_pe_coord}" \
    "execute PE coord BED output"

if [[ -s "${fil_out_pe_coord}" ]]; then
    assert_pattern_found \
        "${fil_out_pe_coord}" \
        $'^I\t10\t40\t30$' \
        "execute PE coord output has chromosome-I fragment I:10-40"

    assert_pattern_found \
        "${fil_out_pe_coord}" \
        $'^I\t40\t60\t20$' \
        "execute PE coord output has chromosome-I fragment I:40-60"
fi


# Scaling factor and prefix propagation: raw 10-bp SE bins scaled by 2.
run_case_compute_signal \
    execute \
    bam \
    "se_signal_scaled" \
    "signal" \
    "${in_se}" \
    "bedGraph" \
    "${log_se_signal_scaled}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method unadj \
    --siz_bin 10 \
    --csv_scl_fct 2 \
    --prefix scaled

assert_file_nonempty \
    "${fil_out_se_signal_scaled}" \
    "execute scaled SE signal output"

if [[ -s "${fil_out_se_signal_scaled}" ]]; then
    assert_pattern_found \
        "${fil_out_se_signal_scaled}" \
        $'^I\t0\t10\t20$' \
        "execute scaled SE signal output has I:0-10 = 20"

    assert_pattern_found \
        "${fil_out_se_signal_scaled}" \
        $'^I\t20\t30\t20$' \
        "execute scaled SE signal output has I:20-30 = 20"
fi


# Fixed SE fragment length extends reads to 20 bp in signal mode.
run_case_compute_signal \
    execute \
    bam \
    "se_signal_usr_frg" \
    "signal" \
    "${in_se}" \
    "bedGraph" \
    "${log_se_signal_usr_frg}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --method unadj \
    --siz_bin 10 \
    --csv_scl_fct NA \
    --csv_usr_frg 20 \
    --prefix usr_frg_signal

assert_file_nonempty \
    "${fil_out_se_signal_usr_frg}" \
    "execute usr_frg SE signal output"

if [[ -s "${fil_out_se_signal_usr_frg}" ]]; then
    assert_pattern_found \
        "${fil_out_se_signal_usr_frg}" \
        $'^I\t0\t10\t10$' \
        "execute usr_frg SE signal output has I:0-10 = 10"

    assert_pattern_found \
        "${fil_out_se_signal_usr_frg}" \
        $'^I\t10\t20\t20$' \
        "execute usr_frg SE signal output has I:10-20 = 20"

    assert_pattern_found \
        "${fil_out_se_signal_usr_frg}" \
        $'^I\t20\t30\t10$' \
        "execute usr_frg SE signal output has I:20-30 = 10"
fi


# Fixed SE fragment length is reflected in coord-mode BED intervals.
run_case_compute_signal \
    execute \
    bam \
    "se_coord_usr_frg" \
    "coord" \
    "${in_se}" \
    "bed" \
    "${log_se_coord_usr_frg}" \
    "${dir_out}" \
    "${dir_err}" \
    "" \
    --csv_usr_frg 20 \
    --prefix usr_frg_coord

assert_file_nonempty \
    "${fil_out_se_coord_usr_frg}" \
    "execute usr_frg SE coord output"

if [[ -s "${fil_out_se_coord_usr_frg}" ]]; then
    assert_pattern_found \
        "${fil_out_se_coord_usr_frg}" \
        $'^I\t0\t20\t20$' \
        "execute usr_frg SE coord output has chromosome-I fragment I:0-20"

    assert_pattern_found \
        "${fil_out_se_coord_usr_frg}" \
        $'^I\t10\t30\t20$' \
        "execute usr_frg SE coord output has chromosome-I fragment I:10-30"
fi


# Check '--siz_win' and the retired '--chr_siz' in the emitted command, since a
# silently dropped option would still produce output.
log_fwd="${tmp}/logs/test_execute_compute_bam_se_signal.tiny_se.stderr.txt"

assert_file_nonempty \
    "${log_fwd}" \
    "execute signal stderr log for the forwarding contract"

if [[ -s "${log_fwd}" ]]; then
    assert_pattern_found \
        "${log_fwd}" \
        "--siz_win *20" \
        "execute signal forwards the supplied '--siz_win'"

    assert_pattern_absent \
        "${log_fwd}" \
        "--chr_siz" \
        "execute signal no longer forwards '--chr_siz'"
fi

log_coord="${tmp}/logs/test_execute_compute_bam_se_coord.tiny_se.stderr.txt"

assert_file_nonempty \
    "${log_coord}" \
    "execute coord stderr log for the forwarding contract"

if [[ -s "${log_coord}" ]]; then
    assert_pattern_absent \
        "${log_coord}" \
        "--siz_win" \
        "execute coord omits '--siz_win'"

    assert_pattern_absent \
        "${log_coord}" \
        "--engine" \
        "execute coord omits '--engine'"
fi


# Validation contract for '--siz_win': with the 'window' engine, which uses it,
# a nonpositive or nonnumeric value is rejected before any job is built.
for val_bad in 0 abc; do
    out_bad="$(
        bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
            --dry_run \
            --mode signal \
            --csv_fil_in "${in_se}" \
            --dir_out "${dir_out}" \
            --dir_eo "${dir_err}" \
            --siz_bin 10 \
            --engine window \
            --siz_win "${val_bad}" 2>&1
    )" || true

    if [[ "${out_bad}" == *"'--siz_win' was assigned"* ]]; then
        record_pass "execute rejects an invalid '--siz_win ${val_bad}'"
    else
        record_fail "execute did not reject '--siz_win ${val_bad}' itself"
    fi
done


# Default contract: a signal case that names neither option still forwards both
# wrapper defaults, so a dropped default cannot pass unnoticed.
log_dflt="${tmp}/logs/test_execute_compute_bam_pe_signal.tiny_pe.stderr.txt"
assert_file_nonempty \
    "${log_dflt}" \
    "execute signal stderr log for the default contract"

if [[ -s "${log_dflt}" ]]; then
    assert_pattern_found \
        "${log_dflt}" \
        "--engine *chrom" \
        "execute forwards the default '--engine chrom'"

    assert_pattern_found \
        "${log_dflt}" \
        "--siz_win *100000" \
        "execute forwards the default '--siz_win 100000'"
fi


# Validation contract for '--engine': only 'chrom' and 'window' are accepted.
for eng_bad in chrm windowed bogus; do
    out_bad="$(
        bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
            --dry_run \
            --mode signal \
            --csv_fil_in "${in_se}" \
            --dir_out "${dir_out}" \
            --dir_eo "${dir_err}" \
            --siz_bin 10 \
            --engine "${eng_bad}" 2>&1
    )" || true

    if [[ "${out_bad}" == *"'--engine' must be 'chrom' or 'window'"* ]]; then
        record_pass "execute rejects an invalid '--engine ${eng_bad}'"
    else
        record_fail "execute did not reject '--engine ${eng_bad}' itself"
    fi
done


# Reports are written by default beside each track; check their paths and
# contents, not just success.
dir_rep="${tmp}/reports"
mkdir -p "${dir_rep}"

bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
    --mode signal \
    --csv_fil_in "${in_se},${in_pe}" \
    --dir_out "${dir_rep}" \
    --dir_eo "${dir_err}" \
    --typ_out bedGraph \
    --siz_bin 10 \
    --method unadj \
    > /dev/null 2>&1 || true

# The Shell driver and the CLI each derive report paths; call the CLI with a
# bare flag so its own rule runs, and compare it to the driver's.
# shellcheck source=lib/bash/core/format_outputs.sh
source "${ROOT_REPO}/lib/bash/core/format_outputs.sh"

dir_pin="${tmp}/derivation_pin"
mkdir -p "${dir_pin}"

# Number the tracks: names differing only in letter case would share one file
# on a file system that ignores case.
for label in n_frg n_ovlp; do
    n=0

    for ext in bedGraph bedGraph.gz bedGraph.GZ; do
        n=$(( n + 1 ))
        trk_pin="${dir_pin}/pin_${label}_${n}.${ext}"

        PYTHONDONTWRITEBYTECODE=1 \
        "${TEST_MANAGED_PYTHON}" \
            -m protocol_chipseq_signal_norm.cli.compute_signal \
            --fil_in "${in_se}" \
            --fil_out "${trk_pin}" \
            --siz_bin 10 \
            --method unadj \
            "--report_${label}" \
            > /dev/null 2>&1 || true

        derived="$(derive_report_path "${trk_pin}" "${label}")"
        want="${dir_pin}/pin_${label}_${n}.${label}.txt"

        if [[ -s "${derived}" && "${derived}" == "${want}" ]]; then
            record_pass \
                "Shell and CLI derivations agree for ${label} on .${ext}"
        else
            record_fail \
                "derivation drift for ${label} on .${ext}: helper says" \
                "'${derived}', which the CLI did not write"
        fi
    done
done
unset label n ext trk_pin derived want


for samp in tiny_se tiny_pe; do
    assert_file_nonempty \
        "${dir_rep}/${samp}.bedGraph" \
        "execute report run still writes the ${samp} track"

    assert_file_nonempty \
        "${dir_rep}/${samp}.n_frg.txt" \
        "execute derives ${samp}.n_frg.txt beside the track"

    assert_file_nonempty \
        "${dir_rep}/${samp}.n_ovlp.txt" \
        "execute derives ${samp}.n_ovlp.txt beside the track"
done


# SE holds two 10-bp fragments, one bin each; PE spans five bins. Distinct
# values prove each sample got its own report path rather than the first.
assert_file_exact_line \
    "${dir_rep}/tiny_se.n_frg.txt" \
    "2" \
    "execute SE fragment count is 2"

assert_file_exact_line \
    "${dir_rep}/tiny_se.n_ovlp.txt" \
    "2" \
    "execute SE fragment-bin overlap count is 2"

assert_file_exact_line \
    "${dir_rep}/tiny_pe.n_ovlp.txt" \
    "5" \
    "execute PE fragment-bin overlap count is 5, distinct from SE"

dir_only="${tmp}/report_only"
mkdir -p "${dir_only}"

# Reports are emitted by default, so '--report_only' now stands alone.
bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
    --mode signal \
    --csv_fil_in "${in_se}" \
    --dir_out "${dir_only}" \
    --dir_eo "${dir_err}" \
    --siz_bin 10 \
    --report_only \
    > /dev/null 2>&1 || true

assert_file_nonempty \
    "${dir_only}/tiny_se.n_frg.txt" \
    "execute report-only writes the fragment count"

assert_file_nonempty \
    "${dir_only}/tiny_se.n_ovlp.txt" \
    "execute report-only writes the overlap count"

if [[ -e "${dir_only}/tiny_se.bedGraph" ]]; then
    record_fail "execute report-only unexpectedly wrote a track"
else
    record_pass "execute report-only writes no track"
fi

# The guard inverts with the default: the contradiction is now asking for a
# report-only run and then suppressing the reports.
out_bad="$(
    bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
        --mode signal \
        --csv_fil_in "${in_se}" \
        --dir_out "${dir_only}" \
        --dir_eo "${dir_err}" \
        --siz_bin 10 \
        --report_only \
        --no_report 2>&1
)" || true

if [[
    "${out_bad}" == *"'--report_only'"*
        && "${out_bad}" == *"'--no_report'"*
]]; then
    record_pass \
        "execute rejects '--report_only' with '--no_report', naming both"
else
    record_fail "execute did not reject '--report_only --no_report' by name"
fi

# Only 'signal' mode writes reports, so '--report_only' is refused elsewhere;
# 'coord' tasks used to fail later for want of an output path.
for mode_ro in coord ratio; do
    if [[ "${mode_ro}" == "coord" ]]; then
        arr_arg_ro=( --csv_fil_in "${in_se}" --typ_out bed.gz )
    else
        arr_arg_ro=(
            --csv_fil_A "${dir_fix}/bedgraph/ratio_A.bedGraph.gz"
            --csv_fil_B "${dir_fix}/bedgraph/ratio_B.bedGraph.gz"
        )
    fi

    rc_ro=0
    out_ro="$(
        bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
            --dry_run \
            --mode "${mode_ro}" \
            "${arr_arg_ro[@]}" \
            --dir_out "${dir_only}" \
            --dir_eo "${dir_err}" \
            --report_only 2>&1
    )" || rc_ro=$?

    if [[
        "${rc_ro}" -ne 0
            && "${out_ro}" == *"'--report_only' is for '--mode signal'"*
    ]]; then
        record_pass "execute rejects '--report_only' with '--mode ${mode_ro}'"
    else
        record_fail \
            "execute did not reject '--report_only' with '--mode" \
            "${mode_ro}' (exit ${rc_ro})"
    fi
done
unset mode_ro arr_arg_ro rc_ro out_ro

# The retired driver booleans are gone; the Python CLI keeps its own.
for retired_rep in --report_n_frg --report_n_ovlp -rnf -rno; do
    out_bad="$(
        bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
            --mode signal \
            --csv_fil_in "${in_se}" \
            --dir_out "${dir_only}" \
            --dir_eo "${dir_err}" \
            --siz_bin 10 \
            "${retired_rep}" 2>&1
    )" || true

    if [[ "${out_bad}" == *"${retired_rep}"* ]]; then
        record_pass "execute rejects retired '${retired_rep}'"
    else
        record_fail "execute accepted retired '${retired_rep}'"
    fi
done

# Opt-out suppresses both reports and still writes the track.
dir_norep="${tmp}/no_report"
mkdir -p "${dir_norep}"

bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
    --mode signal \
    --csv_fil_in "${in_se}" \
    --dir_out "${dir_norep}" \
    --dir_eo "${dir_err}" \
    --typ_out bedGraph \
    --siz_bin 10 \
    --method unadj \
    --no_report \
    > /dev/null 2>&1 || true

assert_file_nonempty \
    "${dir_norep}/tiny_se.bedGraph" \
    "execute '--no_report' still writes the track"

for suffix in n_frg n_ovlp; do
    if [[ -e "${dir_norep}/tiny_se.${suffix}.txt" ]]; then
        record_fail "execute '--no_report' wrote ${suffix} anyway"
    else
        record_pass "execute '--no_report' suppresses ${suffix}"
    fi
done


# Match the method diagnostic, not exit status: an unrelated argument fault
# also exits non-zero, so a status check would pass for a valid method.
for retired in r raw u unadjusted s smp simple f frg len nrm normalized bad; do
    out_rej="$(
        bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
            --mode signal \
            --method "${retired}" \
            --csv_fil_in "${in_se}" \
            --dir_out "${dir_out}" 2>&1 || true
    )"

    if [[ "${out_rej}" == *"invalid value for '--method'"* ]]; then
        record_pass "execute rejects retired signal method '${retired}'"
    else
        record_fail "execute did not reject signal method '${retired}'"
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
        bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
            --mode signal \
            --method "${kept}" \
            --csv_fil_in "${in_se}" \
            --dir_out "${dir_out}" 2>&1 || true
    )"

    if [[ "${out_keep}" == *"invalid value for '--method'"* ]]; then
        record_fail "execute wrongly rejected signal method '${kept}'"
    else
        record_pass "execute accepts signal method '${kept}'"
    fi
done


# Recompute the literal 'count/' fixtures, so they cannot drift from what
# '--method count --siz_bin 10' actually writes.
dir_cnt_fix="${dir_fix}/bedgraph/count"
dir_cnt_out="${tmp}/count_fixture"
mkdir -p "${dir_cnt_out}"

for samp in se pe; do
    trk_cnt="${dir_cnt_out}/tiny_${samp}.bedGraph"

    if
        PYTHONDONTWRITEBYTECODE=1 \
        "${TEST_MANAGED_PYTHON}" \
            -m protocol_chipseq_signal_norm.cli.compute_signal \
            --fil_in "${dir_fix}/bam/${samp}/tiny_${samp}.bam" \
            --fil_out "${trk_cnt}" \
            --siz_bin 10 \
            --method count \
            --report_n_frg \
            --report_n_ovlp \
            > /dev/null 2>&1
    then
        for ext in bedGraph n_frg.txt n_ovlp.txt; do
            assert_files_equal \
                "${dir_cnt_out}/tiny_${samp}.${ext}" \
                "${dir_cnt_fix}/tiny_${samp}.${ext}" \
                "'count' fixture tiny_${samp}.${ext} matches compute_signal"
        done
    else
        record_fail "compute_signal --method count failed on tiny_${samp}.bam"
    fi
done
unset dir_cnt_fix dir_cnt_out samp trk_cnt ext

# One scale factor and one fragment length apply to every input in signal mode:
# both tracks double, and the SE track also extends to 20 bp.
dir_bc="${tmp}/broadcast"
mkdir -p "${dir_bc}"

bash "${ROOT_REPO}/bin/execute_compute_signal.sh" \
    --env_nam "${env_nam}" \
    --threads 1 \
    --mode signal \
    --method unadj \
    --siz_bin 10 \
    --csv_fil_in "${in_se},${in_pe}" \
    --dir_out "${dir_bc}" \
    --typ_out bedGraph \
    --dir_eo "${dir_bc}" \
    --max_job 1 \
    --no_report \
    --csv_scl_fct 2 \
    --csv_usr_frg 20 > /dev/null 2>&1 || true

if
    grep -q $'^I\t10\t20\t40$' "${dir_bc}/tiny_se.bedGraph" 2>/dev/null \
        && grep -q $'^I\t10\t20\t20$' "${dir_bc}/tiny_pe.bedGraph" 2>/dev/null
then
    record_pass "a single scale factor and fragment length reach both inputs"
else
    record_fail \
        "a single scale factor or fragment length did not reach both" \
        "inputs; see $(print_relpath "${dir_bc}")"
fi
unset dir_bc


finish
