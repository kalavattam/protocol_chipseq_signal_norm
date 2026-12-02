#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_align_fastqs_opt_applicability.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="align-fastqs option applicability"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../../support/test_helpers.sh"


# Define fixture and output paths.
#
# Per 'HELP.PARAMETER.APPLICABILITY', each aligner refuses the other's option;
# '--ref_fa' without CRAM, an all-SE '--req_flg', and a suffix for a layout no
# entry has are ignored with a warning. The hidden '--bt2_relaxed' is refused
# without a PE entry, and it and '--unal_mode separate' are refused with
# '--bt2_inherited'.
dir_fix="${ROOT_REPO}/tests/fixtures/align_fastqs"
in_se="${dir_fix}/fastq/se/tiny_se.atria.fastq.gz"
in_pe_1="${dir_fix}/fastq/pe/tiny_pe_R1.atria.fastq.gz"
in_pe_2="${dir_fix}/fastq/pe/tiny_pe_R2.atria.fastq.gz"
in_pe="${in_pe_1},${in_pe_2}"
ref_fa="${dir_fix}/reference/tiny.fa"
idx_bt2="${dir_fix}/bowtie2/tiny"
idx_bwa="${dir_fix}/bwa/tiny.fa"
idx_bm2="${dir_fix}/bwa-mem2/tiny.fa"

tmp="${TEST_DIR_TMP}/align_fastqs_opt_applicability"
msg_ref="'--ref_fa' has no effect"
msg_req="'--req_flg' has no effect with single-end input"
msg_bm2="'--bwa_alg' has no effect with '--aligner bwa-mem2'"
msg_bx="'--bt2_X' has no effect with single-end input"
msg_bi="'--bt2_inherited' has no effect with single-end input"
msg_both="'--bt2_X' has no effect with '--bt2_inherited'"
msg_rlx_inh="'--bt2_relaxed' cannot be combined with '--bt2_inherited'"
msg_sep_inh="'--unal_mode separate' has no effect with '--bt2_inherited'"
msg_rlx_se="'--bt2_relaxed' is for paired-end input"
msg_sse="'--sfx_se' has no effect with paired-end input"
msg_spe="'--sfx_pe' has no effect with single-end input"
sfx_se=".atria.fastq.gz"
sfx_pe="_R1.atria.fastq.gz"

# Each aligner with its index.
a_bt2="--aligner bowtie2 --index ${idx_bt2}"
a_bwa="--aligner bwa --index ${idx_bwa}"
a_bm2="--aligner bwa-mem2 --index ${idx_bm2}"


print_section "${TEST_NAME}"

rm -rf "${tmp}"
mkdir -p "${tmp}"

require_env_project env_nam || {
    finish
    exit $?
}

require_files_nonempty \
    "${in_se}" \
    "${in_pe_1}" \
    "${in_pe_2}" \
    "${ref_fa}" \
    "${idx_bt2}.1.bt2" \
    "${idx_bwa}" \
    "${idx_bm2}" || {
    finish
    exit $?
}


# 'execute' rows are dry runs: label|input ('se', 'pe', or 'mix')|arguments|
# act. Refused rows name the option; warned rows warn and drop it; control rows
# do neither and pass on the option they name; dropped rows do not warn but
# pass on no default for the option they name. A dry run calls 'submit', which
# refuses the same options, so a refusal must come from 'execute' itself.
ref_cram="--ref_fa ${ref_fa} --out_ext cram"
arr_row_exe=(
    "--bt2_mode with bwa|se|${a_bwa} --bt2_mode local|refuse --bt2_mode"
    "--bt2_mode with bwa-mem2|se|${a_bm2} --bt2_mode local|refuse --bt2_mode"
    "--bwa_alg with bowtie2|se|${a_bt2} --bwa_alg aln|refuse --bwa_alg"
    "default --bwa_alg with bowtie2|se|${a_bt2} --bwa_alg mem|refuse --bwa_alg"
    "--bwa_alg mem with bwa-mem2|se|${a_bm2} --bwa_alg mem|warn --bwa_alg"
    "--bwa_alg aln with bwa-mem2|se|${a_bm2} --bwa_alg aln|refuse --bwa_alg"
    "--bt2_mode with bowtie2|se|${a_bt2} --bt2_mode local|pass --bt2_mode"
    "--ref_fa with BAM output|se|${a_bt2} --ref_fa ${ref_fa}|warn --ref_fa"
    "--ref_fa with CRAM output|se|${a_bt2} ${ref_cram}|pass --ref_fa"
    "--req_flg with SE only|se|${a_bt2} --req_flg|warn --req_flg"
    "--req_flg with a PE entry|mix|${a_bt2} --req_flg|pass --req_flg"
    "--bt2_X with bwa|mix|${a_bwa} --bt2_X 800|refuse --bt2_X"
    "--bt2_inherited with bwa-mem2|mix|${a_bm2} -2i|refuse --bt2_inherited"
    "--bt2_X with SE only|se|${a_bt2} --bt2_X 800|warn --bt2_X"
    "--bt2_inherited with SE only|se|${a_bt2} -2i|warn --bt2_inherited"
    "--bt2_X with a PE entry|mix|${a_bt2} --bt2_X 800|pass --bt2_X"
    "--bt2_inherited with a PE entry|mix|${a_bt2} -2i|pass --bt2_inherited"
    "--bt2_relaxed with bwa|mix|${a_bwa} -2r|refuse --bt2_relaxed"
    "--bt2_relaxed with a PE entry|mix|${a_bt2} -2r|pass --bt2_relaxed"
    "--unal_mode separate, SE|se|${a_bwa} -um separate|pass --unal_mode"
    "--unal_mode remove, -2i|pe|${a_bt2} -2i -um remove|pass --unal_mode"
    "default --unal_mode|se|${a_bt2}|drop --unal_mode"
    "--time without --slurm|se|${a_bt2} --time 1:00:00|warn --time"
    "--sfx_pe with SE only|se|${a_bt2} --sfx_pe ${sfx_pe}|warn --sfx_pe"
    "--sfx_se with PE only|pe|${a_bt2} --sfx_se ${sfx_se}|warn --sfx_se"
    "--sfx_pe with a PE entry|mix|${a_bt2} --sfx_pe ${sfx_pe}|pass --sfx_pe"
    "--sfx_se with an SE entry|mix|${a_bt2} --sfx_se ${sfx_se}|pass --sfx_se"
    "default --sfx_pe with SE only|se|${a_bt2}|drop --sfx_pe"
    "default --sfx_se with PE only|pe|${a_bt2}|drop --sfx_se"
)

for idx in "${!arr_row_exe[@]}"; do
    IFS='|' read -r lbl inp arg act <<< "${arr_row_exe[idx]}"
    csv="${in_se}"
    if [[ "${inp}" == "pe" ]]; then csv="${in_pe}"; fi
    if [[ "${inp}" == "mix" ]]; then csv="${in_se};${in_pe}"; fi
    read -r -a arr_arg <<< "${arg}"
    read -r -a arr_act <<< "${act}"
    dir_out="${tmp}/exe_${idx}"

    mkdir -p "${dir_out}/logs"

    rc=0
    out="$(
        "${TEST_BASH}" "${ROOT_REPO}/bin/execute_align_fastqs.sh" \
            --dry_run \
            --threads 1 \
            --csv_fil_in "${csv}" \
            --dir_out "${dir_out}" \
            --max_job 1 \
            "${arr_arg[@]}" 2>&1
    )" || rc=$?

    cmd="$(grep -m1 'submit_align_fastqs.sh --env' <<< "${out}" || true)"
    lbl="execute ${lbl}"
    opt="${arr_act[1]:-}"

    case "${arr_act[0]}" in
        refuse)
            msg="$(
                grep -m1 -F "'${opt}' is for '--aligner " <<< "${out}" || true
            )"

            if [[
                "${rc}" -ne 0
                    && "${msg}" == "error(execute_align_fastqs.sh"*
            ]]; then
                record_pass "${lbl} is refused by name"
            else
                record_fail \
                    "${lbl} was not refused by name in 'execute' (exit ${rc})"
            fi
            ;;

        warn)
            if [[
                "${rc}" -eq 0
                    && "${out}" == *"warning("*"'${opt}' has no effect"*
                    && -n "${cmd}"
                    && "${cmd}" != *" ${opt}"*
            ]]; then
                record_pass "${lbl} warns and is not passed on"
            else
                record_fail \
                    "${lbl} did not warn, or was passed on (exit ${rc})"
            fi
            ;;

        pass)
            if [[
                "${rc}" -eq 0
                    && -n "${cmd}"
                    && ( -z "${opt}" || "${cmd}" == *" ${opt}"* )
                    && "${out}" != *"has no effect"*
            ]]; then
                record_pass "${lbl} is accepted with no message"
            else
                record_fail "${lbl} was dropped or flagged (exit ${rc})"
            fi
            ;;

        drop)
            if [[
                "${rc}" -eq 0
                    && -n "${cmd}"
                    && "${cmd}" != *" ${opt}"*
                    && "${out}" != *"has no effect"*
            ]]; then
                record_pass "${lbl} is not passed on, with no message"
            else
                record_fail "${lbl} was passed on or flagged (exit ${rc})"
            fi
            ;;
    esac
done


# Run per entry, each command passes on only the suffix for its own layout.
dir_out="${tmp}/exe_sfx_entry"
mkdir -p "${dir_out}/logs"

rc=0
out="$(
    "${TEST_BASH}" "${ROOT_REPO}/bin/execute_align_fastqs.sh" \
        --dry_run \
        --aligner bowtie2 \
        --index "${idx_bt2}" \
        --threads 1 \
        --csv_fil_in "${in_se};${in_pe}" \
        --dir_out "${dir_out}" \
        --dir_eo "${dir_out}/logs" \
        --max_job 2 \
        --sfx_se "${sfx_se}" \
        --sfx_pe "${sfx_pe}" 2>&1
)" || rc=$?

pat="submit_align_fastqs.sh --env"
cmd_se="$(grep -m1 "${pat}.*tiny_se\." <<< "${out}" || true)"
cmd_pe="$(grep -m1 "${pat}.*tiny_pe_R1" <<< "${out}" || true)"

if [[
    "${rc}" -eq 0
        && "${cmd_se}" == *" --sfx_se "*
        && "${cmd_se}" != *" --sfx_pe "*
        && "${cmd_pe}" == *" --sfx_pe "*
        && "${cmd_pe}" != *" --sfx_se "*
        && "${out}" != *"has no effect"*
]]; then
    record_pass "execute passes each entry only its own suffix"
else
    record_fail \
        "execute passed an entry the other layout's suffix (exit ${rc})"
fi

# Run in parallel, a mixed list gets one command per entry, and only the
# paired-end entry gets '--req_flg', so the single-end entry's log stays free
# of a warning.
dir_out="${tmp}/exe_mix_parallel"
read -r -a arr_arg <<< "${a_bt2}"
mkdir -p "${dir_out}/logs"

rc=0
out="$(
    "${TEST_BASH}" "${ROOT_REPO}/bin/execute_align_fastqs.sh" \
        --dry_run \
        --threads 4 \
        --csv_fil_in "${in_se};${in_pe}" \
        --dir_out "${dir_out}" \
        --max_job 2 \
        "${arr_arg[@]}" \
        --req_flg 2>&1
)" || rc=$?

cmd_se="$(
    grep 'submit_align_fastqs.sh --env' <<< "${out}" \
        | grep -F -- "--csv_fil_in ${in_se} " \
        || true
)"
cmd_pe="$(
    grep 'submit_align_fastqs.sh --env' <<< "${out}" \
        | grep -F -- "${in_pe_2}" \
        || true
)"

if [[
    "${rc}" -eq 0
        && -n "${cmd_se}"
        && -n "${cmd_pe}"
        && "${cmd_se}" != *" --req_flg"*
        && "${cmd_pe}" == *" --req_flg"*
]]; then
    record_pass "execute passes '--req_flg' only to a parallel PE entry"
else
    record_fail "execute passed '--req_flg' to a parallel SE entry (exit ${rc})"
fi


# Run 'submit' on a list, writing to its own output directory.
function run_submit() {
    local dir_out="${1}"
    shift 1

    mkdir -p "${dir_out}/logs"
    "${TEST_BASH}" "${ROOT_REPO}/bin/submit_align_fastqs.sh" \
        --env_nam "${env_nam}" \
        --dir_scr "${ROOT_REPO}/bin" \
        --threads 1 \
        --dir_out "${dir_out}" \
        --dir_eo "${dir_out}/logs" \
        --sfx_se ".atria.fastq.gz" \
        --sfx_pe "_R1.atria.fastq.gz" \
        "$@" 2>&1
}


# A refusal in 'submit' stops before any alignment: option|arguments|message.
arr_row_ref=(
    "--bt2_mode|${a_bwa} --bt2_mode local|'--bt2_mode' is for '--aligner "
    "--bwa_alg|${a_bt2} --bwa_alg mem|'--bwa_alg' is for '--aligner "
    "--bwa_alg aln|${a_bm2} --bwa_alg aln|'--bwa_alg' is for '--aligner bwa';"
    "--bt2_X|${a_bwa} --bt2_X 800|'--bt2_X' is for '--aligner "
    "--bt2_inherited|${a_bm2} -2i|'--bt2_inherited' is for '--aligner "
    "--bt2_relaxed|${a_bm2} -2r|'--bt2_relaxed' is for '--aligner "
    "--unal_mode keep|${a_bt2} -um keep|'--unal_mode' must be 'remove' or "
)

for idx in "${!arr_row_ref[@]}"; do
    IFS='|' read -r opt arg msg <<< "${arr_row_ref[idx]}"
    read -r -a arr_arg <<< "${arg}"
    dir_out="${tmp}/sub_refuse_${idx}"
    rc=0
    out="$(
        run_submit "${dir_out}" --csv_fil_in "${in_se}" "${arr_arg[@]}"
    )" || rc=$?

    if [[
        "${rc}" -ne 0
            && "${out}" == *"error("*"${msg}"*
            && ! -e "${dir_out}/tiny_se.bam"
    ]]; then
        record_pass "submit '${opt}' is refused before aligning"
    else
        record_fail "submit '${opt}' was not refused (exit ${rc})"
    fi
done

# With BAM output, only single-end entries, or '--bwa_alg mem' for 'bwa-mem2',
# 'submit' warns and aligns.
arr_row_wrn=(
    "--ref_fa|${msg_ref}|${a_bt2} --ref_fa ${ref_fa}"
    "--req_flg|${msg_req}|${a_bt2} --req_flg"
    "--bwa_alg mem|${msg_bm2}|${a_bm2} --bwa_alg mem"
    "--bt2_X|${msg_bx}|${a_bt2} --bt2_X 800"
    "--bt2_inherited|${msg_bi}|${a_bt2} -2i"
)

for idx in "${!arr_row_wrn[@]}"; do
    IFS='|' read -r opt msg arg <<< "${arr_row_wrn[idx]}"
    read -r -a arr_arg <<< "${arg}"
    dir_out="${tmp}/sub_warn_${idx}"
    rc=0
    out="$(
        run_submit "${dir_out}" --csv_fil_in "${in_se}" "${arr_arg[@]}"
    )" || rc=$?

    ok_wrn=false

    if [[
        "${rc}" -eq 0
            && "${out}" == *"warning("*"${msg}"*
            && -s "${dir_out}/tiny_se.bam"
    ]]; then
        ok_wrn=true
    fi

    if
        [[ "${ok_wrn}" == true ]] \
            && ! grep -rq "has no effect" "${dir_out}/logs"
    then
        record_pass "submit '${opt}' warns once and aligns"
    else
        record_fail \
            "submit '${opt}' did not warn, or did not align (exit ${rc})"
    fi
done

# A mixed list passes '--req_flg' only to its paired-end entry, so no layer
# warns; the trace shows how often it was passed.
dir_out="${tmp}/sub_mixed"
mkdir -p "${dir_out}/logs"

rc=0
out="$(
    "${TEST_BASH}" -x "${ROOT_REPO}/bin/submit_align_fastqs.sh" \
        --env_nam "${env_nam}" \
        --dir_scr "${ROOT_REPO}/bin" \
        --threads 1 \
        --aligner bowtie2 \
        --index "${idx_bt2}" \
        --csv_fil_in "${in_se};${in_pe}" \
        --dir_out "${dir_out}" \
        --dir_eo "${dir_out}/logs" \
        --sfx_se ".atria.fastq.gz" \
        --sfx_pe "_R1.atria.fastq.gz" \
        --req_flg 2>&1
)" || rc=$?
n_req="$(grep -c "arr_cmd_aln+=(--req_flg)" <<< "${out}" || true)"

ok_aln=false

if [[
    "${rc}" -eq 0
        && "${n_req}" -eq 1
        && "${out}" != *"has no effect"*
        && -s "${dir_out}/tiny_se.bam"
        && -s "${dir_out}/tiny_pe.bam"
]]; then
    ok_aln=true
fi

if
    [[ "${ok_aln}" == true ]] \
        && ! grep -rq "has no effect" "${dir_out}/logs"
then
    record_pass "submit passes '--req_flg' only to a mixed list's PE entry"
else
    record_fail \
        "submit '--req_flg' with a mixed list warned, or reached the SE" \
        "entry (exit ${rc}; passed ${n_req} times)"
fi

# Likewise for the Bowtie 2 fragment settings: in a dry run of a mixed list,
# only the paired-end entry's call carries them.
for arg in "--bt2_X 800" "-2i" "-2r"; do
    read -r -a arr_arg <<< "${arg}"
    opt="--bt2_X"
    if [[ "${arg}" == "-2i" ]]; then opt="--bt2_inherited"; fi
    if [[ "${arg}" == "-2r" ]]; then opt="--bt2_relaxed"; fi

    out_bt2="$(
        run_submit "${tmp}/sub_mixed_bt2" \
            --dry_run \
            --csv_fil_in "${in_se};${in_pe}" \
            --aligner bowtie2 \
            --index "${idx_bt2}" \
            "${arr_arg[@]}"
    )" || true
    blk_se="$(
        awk '/^# Sample /{ on = /tiny_se/ } on' <<< "${out_bt2}"
    )"
    blk_pe="$(
        awk '/^# Sample /{ on = /tiny_pe/ } on' <<< "${out_bt2}"
    )"

    if [[
        -n "${blk_se}"
            && "${blk_se}" != *"${opt}"*
            && "${blk_pe}" == *"    ${opt}"*
    ]]; then
        record_pass "submit passes '${opt}' only to a mixed list's PE entry"
    else
        record_fail "submit did not pass '${opt}' to the PE entry alone"
    fi
done

# 'submit' passes '--mapq' on every time, so its default of 1 and an explicit 0
# both reach the helper; the mixed run above gave no '--mapq'. The trace shows
# each helper call with its arguments expanded.
patn_call='^\++ align_fastqs '
n_mq1="$(
    grep -E "${patn_call}" <<< "${out}" | grep -cE -- '--mapq 1( |$)' || true
)"
dir_out="${tmp}/sub_mapq0"
mkdir -p "${dir_out}/logs"
out="$(
    "${TEST_BASH}" -x "${ROOT_REPO}/bin/submit_align_fastqs.sh" \
        --env_nam "${env_nam}" \
        --dir_scr "${ROOT_REPO}/bin" \
        --threads 1 \
        --aligner bowtie2 \
        --index "${idx_bt2}" \
        --csv_fil_in "${in_se}" \
        --dir_out "${dir_out}" \
        --dir_eo "${dir_out}/logs" \
        --sfx_se ".atria.fastq.gz" \
        --sfx_pe "_R1.atria.fastq.gz" \
        --mapq 0 2>&1
)" || true
n_mq0="$(
    grep -E "${patn_call}" <<< "${out}" | grep -cE -- '--mapq 0( |$)' || true
)"

if [[ "${n_mq1}" -eq 2 && "${n_mq0}" -eq 1 ]]; then
    record_pass "submit passes its '--mapq' default and an explicit 0 on"
else
    record_fail \
        "submit did not pass '--mapq' on (default ${n_mq1} of 2, explicit 0" \
        "${n_mq0} of 1)"
fi


# A suffix for a layout no entry has warns, and the entries still align; a
# missing suffix for a layout an entry has is refused before aligning. The
# mixed '--req_flg' run above passed both suffixes, and neither layer warned.
# label|input ('se' or 'pe')|arguments|act|message
o_se="--sfx_se ${sfx_se}"
o_pe="--sfx_pe ${sfx_pe}"
arr_row_sfx=(
    "--sfx_pe with SE only|se|${o_se} ${o_pe}|warn|${msg_spe}"
    "--sfx_se with PE only|pe|${o_se} ${o_pe}|warn|${msg_sse}"
    "no --sfx_se with an SE entry|se|${o_pe}|refuse|'sfx_se' is empty"
    "no --sfx_pe with a PE entry|pe|${o_se}|refuse|'sfx_pe' is empty"
    "only --sfx_se with SE only|se|${o_se}|pass|"
    "only --sfx_pe with PE only|pe|${o_pe}|pass|"
)

for idx in "${!arr_row_sfx[@]}"; do
    IFS='|' read -r lbl inp arg act msg <<< "${arr_row_sfx[idx]}"
    csv="${in_se}"
    stm="tiny_se"
    if [[ "${inp}" == "pe" ]]; then csv="${in_pe}"; stm="tiny_pe"; fi
    read -r -a arr_arg <<< "${arg}"
    dir_out="${tmp}/sub_sfx_${idx}"
    lbl="submit ${lbl}"
    mkdir -p "${dir_out}/logs"

    rc=0
    out="$(
        "${TEST_BASH}" "${ROOT_REPO}/bin/submit_align_fastqs.sh" \
            --env_nam "${env_nam}" \
            --dir_scr "${ROOT_REPO}/bin" \
            --threads 1 \
            --aligner bowtie2 \
            --index "${idx_bt2}" \
            --csv_fil_in "${csv}" \
            --dir_out "${dir_out}" \
            --dir_eo "${dir_out}/logs" \
            "${arr_arg[@]}" 2>&1
    )" || rc=$?

    case "${act}" in
        refuse)
            if [[
                "${rc}" -ne 0
                    && "${out}" == *"error("*"${msg}"*
                    && ! -e "${dir_out}/${stm}.bam"
            ]]; then
                record_pass "${lbl} is refused before aligning"
            else
                record_fail "${lbl} was not refused (exit ${rc})"
            fi
            ;;

        warn)
            if [[
                "${rc}" -eq 0
                    && "${out}" == *"warning(submit_align_fastqs.sh"*"${msg}"*
                    && "${out}" != *"::check_string_fastqs): "*
                    && -s "${dir_out}/${stm}.bam"
            ]]; then
                record_pass "${lbl} warns once and aligns"
            else
                record_fail \
                    "${lbl} did not warn once, or did not align (exit ${rc})"
            fi
            ;;

        pass)
            if [[
                "${rc}" -eq 0
                    && "${out}" != *"has no effect"*
                    && -s "${dir_out}/${stm}.bam"
            ]]; then
                record_pass "${lbl} aligns with no message"
            else
                record_fail "${lbl} was flagged, or did not align (exit ${rc})"
            fi
            ;;
    esac
done


# The helper checks on its own.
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
    ' _ "${ROOT_REPO}" --threads 1 --fq_1 "${in_se}" "$@" 2>&1
}


# label|arguments|act|message
ref_bt2="'--bt2_mode' is for '--aligner bowtie2'"
ref_bwa="'--bwa_alg' is for '--aligner bwa'"
ref_rlx="'--bt2_relaxed' is for '--aligner bowtie2'"
arr_row_hlp=(
    "--bt2_mode with bwa|${a_bwa} --bt2_mode local|refuse|${ref_bt2}"
    "default --bwa_alg with bowtie2|${a_bt2} --bwa_alg mem|refuse|${ref_bwa}"
    "--bwa_alg aln with bwa-mem2|${a_bm2} --bwa_alg aln|refuse|${ref_bwa}"
    "--bwa_alg mem with bwa-mem2|${a_bm2} --bwa_alg mem|warn|${msg_bm2}"
    "--req_flg with SE input|${a_bt2} --req_flg|warn|${msg_req}"
    "--ref_fa with BAM output|${a_bt2} --ref_fa ${ref_fa}|warn|${msg_ref}"
    "--bt2_X with bwa|${a_bwa} --bt2_X 800|refuse|'--bt2_X' is for"
    "--bt2_inherited with bwa|${a_bwa} -2i|refuse|'--bt2_inherited' is for"
    "--bt2_X 0|${a_bt2} --bt2_X 0|refuse|'--bt2_X' was assigned '0'"
    "--bt2_X with SE input|${a_bt2} --bt2_X 800|warn|${msg_bx}"
    "--bt2_inherited with SE input|${a_bt2} -2i|warn|${msg_bi}"
    "--bt2_mode in capitals|${a_bt2} --bt2_mode Local|pass|"
    "--bt2_relaxed with bwa|${a_bwa} -2r|refuse|${ref_rlx}"
    "--bt2_relaxed with SE input|${a_bt2} -2r|refuse|${msg_rlx_se}"
    "--unal_mode keep|${a_bt2} -um keep|refuse|'--unal_mode' must be"
    "--unal_mode in capitals|${a_bwa} --unal_mode SEPARATE|pass|"
)

for idx in "${!arr_row_hlp[@]}"; do
    IFS='|' read -r lbl arg act msg <<< "${arr_row_hlp[idx]}"
    read -r -a arr_arg <<< "${arg}"
    fil_out="${tmp}/helper_${idx}.bam"
    lbl="helper ${lbl}"

    rc=0
    out="$(run_helper "${arr_arg[@]}" --fil_out "${fil_out}")" || rc=$?

    case "${act}" in
        refuse)
            if [[
                "${rc}" -ne 0
                    && "${out}" == *"error("*"::align_fastqs): ${msg}"*
                    && ! -e "${fil_out}"
            ]]; then
                record_pass "${lbl} is refused by name"
            else
                record_fail "${lbl} was not refused by name (exit ${rc})"
            fi
            ;;

        warn)
            if [[
                "${rc}" -eq 0
                    && "${out}" == *"warning("*"::align_fastqs): ${msg}"*
                    && -s "${fil_out}"
            ]]; then
                record_pass "${lbl} warns and aligns"
            else
                record_fail \
                    "${lbl} did not warn, or did not align (exit ${rc})"
            fi
            ;;

        pass)
            if [[ "${rc}" -eq 0 && -s "${fil_out}" ]]; then
                record_pass "${lbl} is accepted"
            else
                record_fail "${lbl} was not accepted (exit ${rc})"
            fi
            ;;
    esac
done


# With no '--mapq', the helper filters at its default MAPQ of 1. Check that the
# dry run's Step 2 template filter calls 'samtools view' with '-q 1'.
out="$(
    run_helper \
        --dry_run \
        --aligner bowtie2 \
        --index "${idx_bt2}" \
        --fil_out "${tmp}/helper_mapq.bam"
)" || true

if [[ "${out}" == *"-F 2308 \\"$'\n'"    -q 1 \\"* ]]; then
    record_pass "helper defaults '--mapq' to 1"
else
    record_fail "helper did not default '--mapq' to 1"
fi

# '--bt2_X' with '--bt2_inherited' is refused at every layer, before any file
# is written.
arr_arg_bth=( --aligner bowtie2 --index "${idx_bt2}" --bt2_X 800 -2i )

declare -A map_out_bth
map_out_bth[execute]="$(
    "${TEST_BASH}" "${ROOT_REPO}/bin/execute_align_fastqs.sh" \
        --dry_run \
        --threads 1 \
        --csv_fil_in "${in_pe}" \
        --dir_out "${tmp}/exe_0" \
        --max_job 1 \
        "${arr_arg_bth[@]}" 2>&1
)" || true
map_out_bth[submit]="$(
    run_submit "${tmp}/sub_bth" --csv_fil_in "${in_pe}" "${arr_arg_bth[@]}"
)" || true
map_out_bth[helper]="$(
    run_helper "${arr_arg_bth[@]}" \
        --fq_2 "${in_pe_2}" \
        --fil_out "${tmp}/helper_bth.bam"
)" || true

# Each layer refuses in its own name, so a layer that forwards the pair on to
# the next one's refusal fails here.
declare -A map_who_bth=(
    [execute]="error(execute_align_fastqs.sh::check_opts_mode): "
    [submit]="error(submit_align_fastqs.sh::check_opts_mode): "
    [helper]="::align_fastqs): "
)

for lyr in execute submit helper; do
    if [[
        "${map_out_bth[${lyr}]}" == *"${map_who_bth[${lyr}]}${msg_both}"*
            && ! -e "${tmp}/sub_bth/tiny_pe.bam"
            && ! -e "${tmp}/helper_bth.bam"
    ]]; then
        record_pass "${lyr} refuses '--bt2_X' with '--bt2_inherited'"
    else
        record_fail "${lyr} did not refuse '--bt2_X' with '--bt2_inherited'"
    fi
done

# '--bt2_relaxed' and '--unal_mode separate' with '--bt2_inherited', and
# '--bt2_relaxed' with only SE input, are refused at every layer, in its own
# name, before any file is written; '--unal_mode remove' with '--bt2_inherited'
# is accepted. label|input|arguments|message, or empty for acceptance.
arr_row_cmb=(
    "'--bt2_relaxed' with '--bt2_inherited'|pe|-2r -2i|${msg_rlx_inh}"
    "'-um separate' with '--bt2_inherited'|pe|-um separate -2i|${msg_sep_inh}"
    "'--bt2_relaxed' with SE input|se|-2r|${msg_rlx_se}"
    "'--unal_mode remove' with '--bt2_inherited'|pe|-um remove -2i|"
)

for idx in "${!arr_row_cmb[@]}"; do
    IFS='|' read -r lbl inp arg msg <<< "${arr_row_cmb[idx]}"
    read -r -a arr_arg <<< "${arg}"
    arr_arg=( --aligner bowtie2 --index "${idx_bt2}" "${arr_arg[@]}" )
    csv="${in_se}"
    arr_arg_hlp=( "${arr_arg[@]}" )
    nam="tiny_se"
    if [[ "${inp}" == "pe" ]]; then
        csv="${in_pe}"
        arr_arg_hlp+=( --fq_2 "${in_pe_2}" )
        nam="tiny_pe"
    fi

    declare -A map_out_cmb map_rc_cmb
    mkdir -p "${tmp}/exe_cmb_${idx}/logs"
    map_rc_cmb[execute]=0
    map_out_cmb[execute]="$(
        "${TEST_BASH}" "${ROOT_REPO}/bin/execute_align_fastqs.sh" \
            --dry_run \
            --threads 1 \
            --csv_fil_in "${csv}" \
            --dir_out "${tmp}/exe_cmb_${idx}" \
            --max_job 1 \
            "${arr_arg[@]}" 2>&1
    )" || map_rc_cmb[execute]=$?
    map_rc_cmb[submit]=0
    map_out_cmb[submit]="$(
        run_submit \
            "${tmp}/sub_cmb_${idx}" \
            --csv_fil_in "${csv}" \
            "${arr_arg[@]}"
    )" || map_rc_cmb[submit]=$?
    map_rc_cmb[helper]=0
    map_out_cmb[helper]="$(
        run_helper "${arr_arg_hlp[@]}" --fil_out "${tmp}/helper_cmb_${idx}.bam"
    )" || map_rc_cmb[helper]=$?

    # Each layer is judged by its own output alone, so a refusal missing in one
    # layer fails that layer's row and no other.
    declare -A map_fil_cmb=(
        [execute]=""
        [submit]="${tmp}/sub_cmb_${idx}/${nam}.bam"
        [helper]="${tmp}/helper_cmb_${idx}.bam"
    )

    for lyr in execute submit helper; do
        if [[ -n "${msg}" ]]; then
            if [[
                "${map_rc_cmb[${lyr}]}" -ne 0
                    && "${map_out_cmb[${lyr}]}" \
                        == *"${map_who_bth[${lyr}]}${msg}"*
                    && (
                        -z "${map_fil_cmb[${lyr}]}"
                            || ! -e "${map_fil_cmb[${lyr}]}"
                    )
            ]]; then
                record_pass "${lyr} refuses ${lbl}"
            else
                record_fail \
                    "${lyr} did not refuse ${lbl} (exit ${map_rc_cmb[${lyr}]})"
            fi
        elif [[ "${map_rc_cmb[${lyr}]}" -eq 0 ]]; then
            record_pass "${lyr} accepts ${lbl}"
        else
            record_fail \
                "${lyr} did not accept ${lbl} (exit ${map_rc_cmb[${lyr}]})"
        fi
    done
    unset map_out_cmb map_rc_cmb map_fil_cmb
done

# The 'bt2' alias is gone, and every layer words an invalid aligner alike.
msg_aln="'--aligner' must be 'bowtie2', 'bwa', or 'bwa-mem2': 'bt2'."
arr_arg_bt2=( --aligner bt2 --index "${idx_bt2}" )

declare -A map_out_lyr
map_out_lyr[execute]="$(
    "${TEST_BASH}" "${ROOT_REPO}/bin/execute_align_fastqs.sh" \
        --dry_run \
        --threads 1 \
        --csv_fil_in "${in_se}" \
        --dir_out "${tmp}/exe_0" \
        --max_job 1 \
        "${arr_arg_bt2[@]}" 2>&1
)" || true
map_out_lyr[submit]="$(
    run_submit "${tmp}/sub_bt2" --csv_fil_in "${in_se}" "${arr_arg_bt2[@]}"
)" || true
map_out_lyr[helper]="$(
    run_helper "${arr_arg_bt2[@]}" --fil_out "${tmp}/helper_bt2.bam"
)" || true

for lyr in execute submit helper; do
    if [[ "${map_out_lyr[${lyr}]}" == *"error("*"${msg_aln}"* ]]; then
        record_pass "${lyr} refuses '--aligner bt2' with the shared message"
    else
        record_fail "${lyr} did not refuse '--aligner bt2' as expected"
    fi
done

# A Bowtie 2 index stem with no index files stops the helper before Step 1:
# building the pipeline record computes the index's checksum first, and that
# fails with one error naming the stem.
fil_out="${tmp}/helper_no_index.bam"
rc=0
out="$(
    run_helper \
        --aligner bowtie2 \
        --index "${tmp}/no_index" \
        --fil_out "${fil_out}"
)" || rc=$?
n_err="$(grep -c '^error(' <<< "${out}" || true)"

if [[
    "${rc}" -ne 0
        && "${n_err}" -eq 1
        && "${out}" == *"no Bowtie 2 index at '${tmp}/no_index'"*
        && "${out}" != *"Step #1"*
        && ! -e "${fil_out}"
]]; then
    record_pass "helper stops before Step 1 on a missing index, with one error"
else
    record_fail \
        "helper did not stop before Step 1 on a missing index" \
        "(exit ${rc}; ${n_err} errors)"
fi

# Index files that exist but hold no index pass the checksum; Step 1 then
# fails, which must stop the helper with one error in the helper's name.
fil_out="${tmp}/helper_step1.bam"
rc=0
out="$(
    run_helper \
        --aligner bowtie2 \
        --index "${dir_fix}/bowtie2/not_an_index" \
        --fil_out "${fil_out}"
)" || rc=$?
n_err="$(grep -c '^error(' <<< "${out}" || true)"

if [[
    "${rc}" -ne 0
        && "${n_err}" -eq 1
        && "${out}" \
            == *"::align_fastqs): Step #1: failed to align single-end"*
        && ! -e "${fil_out}"
]]; then
    record_pass "helper stops at a Step 1 failure with one error by name"
else
    record_fail \
        "helper did not stop at a Step 1 failure with one error by name" \
        "(exit ${rc}; ${n_err} errors)"
fi


# The FASTQ-entry check enforces the suffixes on its own.
function run_check_fastqs() {
    # shellcheck disable=SC2016  # Expand in the child shell, not this one.
    "${TEST_BASH}" -c '
        # shellcheck source=lib/bash/core/source_helpers.sh
        source "${1}/lib/bash/core/source_helpers.sh"

        source_helpers "${1}/lib/bash" \
            core/check_args \
            core/check_inputs \
            core/format_outputs \
            workflows/process_sequences
        shift 1
        check_string_fastqs "$@"
    ' _ "${ROOT_REPO}" "$@" 2>&1
}


# label|input ('se', 'pe', or 'mix')|sfx_se|sfx_pe|act|message
fn_chk="::check_string_fastqs): "
chk_spe="'sfx_pe' has no effect with single-end input"
chk_sse="'sfx_se' has no effect with paired-end input"
chk_nse="positional argument 2, 'sfx_se', is missing;"
chk_npe="positional argument 3, 'sfx_pe', is missing;"
arr_row_chk=(
    "sfx_pe with SE only|se|${sfx_se}|${sfx_pe}|warn|${chk_spe}"
    "sfx_se with PE only|pe|${sfx_se}|${sfx_pe}|warn|${chk_sse}"
    "no sfx_se with an SE entry|mix||${sfx_pe}|refuse|${chk_nse}"
    "no sfx_pe with a PE entry|mix|${sfx_se}||refuse|${chk_npe}"
    "both suffixes with a mixed list|mix|${sfx_se}|${sfx_pe}|pass|"
    "only sfx_se with SE only|se|${sfx_se}||pass|"
    "only sfx_pe with PE only|pe||${sfx_pe}|pass|"
)

for idx in "${!arr_row_chk[@]}"; do
    IFS='|' read -r lbl inp s_se s_pe act msg <<< "${arr_row_chk[idx]}"
    csv="${in_se}"
    if [[ "${inp}" == "pe" ]]; then csv="${in_pe}"; fi
    if [[ "${inp}" == "mix" ]]; then csv="${in_se};${in_pe}"; fi
    lbl="check_string_fastqs ${lbl}"

    rc=0
    out="$(run_check_fastqs "${csv}" "${s_se}" "${s_pe}")" || rc=$?

    case "${act}" in
        refuse)
            if [[
                "${rc}" -ne 0
                    && "${out}" == *"error("*"${fn_chk}${msg}"*
            ]]; then
                record_pass "${lbl} is refused by name"
            else
                record_fail "${lbl} was not refused by name (exit ${rc})"
            fi
            ;;

        warn)
            if [[
                "${rc}" -eq 0
                    && "${out}" == *"warning("*"${fn_chk}${msg}"*
            ]]; then
                record_pass "${lbl} warns"
            else
                record_fail "${lbl} did not warn (exit ${rc})"
            fi
            ;;

        pass)
            if [[ "${rc}" -eq 0 && -z "${out}" ]]; then
                record_pass "${lbl} is accepted with no message"
            else
                record_fail "${lbl} was not accepted quietly (exit ${rc})"
            fi
            ;;
    esac
done


finish
