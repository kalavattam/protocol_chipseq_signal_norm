#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: execute_align_fastqs.sh
#
# Copyright 2024-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-4- and GPT-5-series models; most recent:
#   GPT-5.6);
# - Anthropic Claude Code (Opus 5.5).
#
# Distributed under the MIT license.


# Require Bash >= 4.4 before doing any work.
if [[ -z "${BASH_VERSION:-}" ]]; then
    echo "error(shell):" \
        "this script must be run under Bash >= 4.4." >&2
    exit 1
elif ((
    BASH_VERSINFO[0] < 4
        || ( BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 4 )
)); then
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "this script requires Bash >= 4.4; current version is" \
        "'${BASH_VERSION}'." >&2
    exit 1
fi

# Run in safe mode, exiting on errors, unset variables, and pipe failures.
set -euo pipefail

# Set the path to the 'scripts' directory.
dir_scr="$(cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd)"


# Source shared helpers.
function source_helpers_execute() {
    local fnc_src

    dir_fnc="${dir_scr}/../lib/bash"
    fnc_src="${dir_fnc}/core/source_helpers.sh"

    if [[ ! -f "${fnc_src}" ]]; then
        echo "error($(basename "${BASH_SOURCE[0]}")::${FUNCNAME[0]}):" \
            "script not found: '${fnc_src}'." >&2
        return 1
    fi

    # shellcheck disable=SC1090
    source "${fnc_src}" || {
        echo "error($(basename "${BASH_SOURCE[0]}")::${FUNCNAME[0]}):" \
            "failed to source '${fnc_src}'." >&2
        return 1
    }

    source_helpers "${dir_fnc}" \
        check_args \
        check_env \
        check_inputs \
        check_numbers \
        format_outputs \
        handle_env \
        help/help_execute_align_fastqs \
        manage_parallel \
        process_sequences \
        wrap_cmd \
        || {
            echo "error($(basename "${BASH_SOURCE[0]}")::${FUNCNAME[0]}):" \
                "failed to source required helper scripts." >&2
            return 1
        }
}


function build_cmd() {
    local idx="${1:-UNSET}"
    local fil_in_i=""
    local re_se=';[^;,]+;'  # Matches a single-end entry, which has no comma.
    local show_help

    unset arr_cmd_bld && declare -ga arr_cmd_bld

    show_help=$(cat << EOM
Usage
-----
  build_cmd
    [--help] [idx]

  Construct the command array 'arr_cmd_bld' for one call to 'submit_align_fastqs.sh'.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  idx : int
    Optional zero-based index into 'arr_fil_in'.

    If omitted or set to 'UNSET', construct a non-indexed command using the full serialized 'csv_fil_in' string.

    If supplied, construct a per-entry command using 'arr_fil_in[idx]'.

Expected globals
----------------
  scr_sub, ref_fa : file
    Submission-script and optional reference-FASTA paths, respectively.

  dir_scr, dir_out, dir_eo : dir
    Script, output, and wrapper-log directories, respectively.

  env_nam, aligner, bt2_mode, bwa_alg, unal_mode, out_ext, csv_fil_in, sfx_se, sfx_pe, nam_job : str
    Environment, aligner, Bowtie 2 mode, BWA algorithm, unaligned-read mode, output extension, serialized inputs, SE suffix, PE suffix, and job-name values, respectively.

  threads, mapq, bt2_X : int
    Thread count, MAPQ threshold, and Bowtie 2 maximum fragment length, respectively.

  req_flg, qname, bt2_X_set, bt2_inherited, bt2_relaxed, unal_mode_set : bool
    Flag-filter and queryname-sort switches, whether '--bt2_X' was supplied, whether the earlier or the relaxed Bowtie 2 paired-end call was asked for, and whether '--unal_mode' was supplied, respectively.

  index : path
    Aligner index or reference prefix.

Returns
-------
  0 if 'arr_cmd_bld' is constructed successfully; otherwise 1.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  - 'arr_cmd_bld' is written as a global indexed array.
  - The reference FASTA argument is included only when 'out_ext=cram'.
  - '--req_flg' is included only when the input being run includes a paired-end entry; a single-end entry run on its own gets none.
  - '--unal_mode' is included only when it was supplied.
  - '--sfx_se' and '--sfx_pe' are included only when the input being run includes an entry of that layout.
  - Flag-only options are added as separate array elements.
  - On index handling:

    idx=UNSET  ->  --csv_fil_in "\${csv_fil_in}"       # Full serialized list
    idx=0..n   ->  --csv_fil_in "\${arr_fil_in[idx]}"  # One FASTQ entry

Examples
--------
  1. Build the whole-wrapper command after defaults and scalars are validated.
    '''bash
    build_cmd
    declare -p arr_cmd_bld
    '''

  2. Build the first per-entry command after input vectors are prepared.
    '''bash
    build_cmd 0
    declare -p arr_cmd_bld
    '''
EOM
    )

    if [[ "${idx}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${idx}" ]]; then
        idx="UNSET"
    fi

    if [[ "${idx}" == "UNSET" ]]; then
        # Use the full serialized input list for Slurm or whole-wrapper calls.
        fil_in_i="${csv_fil_in}"
    else
        # Use one parsed FASTQ entry for per-sample local/parallel calls.
        check_int_nonneg "${idx}" "idx" || return 1
        fil_in_i="${arr_fil_in[idx]}"
    fi

    arr_cmd_bld=(
        "${scr_sub}"
            --env_nam "${env_nam}"
            --dir_scr "${dir_scr}"
            --threads "${threads}"
            --aligner "${aligner}"
            --mapq "${mapq}"
            --index "${index}"
            --csv_fil_in "${fil_in_i}"
            --dir_out "${dir_out}"
            --out_ext "${out_ext}"
            --dir_eo "${dir_eo}"
            --nam_job "${nam_job}"
    )

    case "${aligner}" in
        bowtie2) arr_cmd_bld+=( --bt2_mode "${bt2_mode}" ) ;;
        bwa)     arr_cmd_bld+=( --bwa_alg "${bwa_alg}" ) ;;
    esac

    # Each suffix passes on only when the input being run has an entry of its
    # layout.
    if [[ -n "${sfx_se}" && ";${fil_in_i};" =~ ${re_se} ]]; then
        arr_cmd_bld+=( --sfx_se "${sfx_se}" )
    fi

    if [[ -n "${sfx_pe}" && "${fil_in_i}" == *,* ]]; then
        arr_cmd_bld+=( --sfx_pe "${sfx_pe}" )
    fi

    # A paired-end entry holds two comma-separated files; a single-end entry
    # run on its own gets no '--req_flg'.
    if [[ "${req_flg}" == "true" && "${fil_in_i}" == *,* ]]; then
        arr_cmd_bld+=( --req_flg )
    fi

    # Likewise for the Bowtie 2 fragment settings, which pass on only when
    # supplied.
    if [[ "${bt2_X_set}" == "true" && "${fil_in_i}" == *,* ]]; then
        arr_cmd_bld+=( --bt2_X "${bt2_X}" )
    fi

    if [[ "${bt2_inherited}" == "true" && "${fil_in_i}" == *,* ]]; then
        arr_cmd_bld+=( --bt2_inherited )
    fi

    if [[ "${bt2_relaxed}" == "true" && "${fil_in_i}" == *,* ]]; then
        arr_cmd_bld+=( --bt2_relaxed )
    fi

    if [[ "${unal_mode_set}" == "true" ]]; then
        arr_cmd_bld+=( --unal_mode "${unal_mode}" )
    fi

    if [[ "${out_ext}" == "cram" ]]; then
        arr_cmd_bld+=( --ref_fa "${ref_fa}" )
    fi

    if [[ "${qname}" == "true" ]]; then
        arr_cmd_bld+=( --qname )
    fi
}


# Initialize hardcoded argument variables.
function init_args_hardcoded() {
    env_nam="env_protocol"
    scr_sub="${dir_scr}/submit_align_fastqs.sh"
    par_job=""
}


# Initialize argument variables, assigning default values where applicable.
function init_arg_defs() {
    verbose=false
    dry_run=false
    threads=1
    aligner="bowtie2"
    bt2_mode="end-to-end"
    bt2_mode_set=false
    bt2_X=1000
    bt2_X_set=false
    bt2_inherited=false
    bt2_relaxed=false
    bwa_alg="mem"
    bwa_alg_set=false
    ref_fa=""
    out_ext="bam"
    mapq=1
    req_flg=false
    unal_mode="remove"
    unal_mode_set=false
    index=""
    csv_fil_in=""
    dir_out=""
    qname=false
    sfx_se=".atria.fastq.gz"
    sfx_se_set=false
    sfx_pe="_R1.atria.fastq.gz"
    sfx_pe_set=false
    dir_eo=""
    nam_job="align_fastqs"
    max_job=6
    slurm=false
    time="1:00:00"
    time_set=false

    unset arr_fil_in arr_cmd_bld
    declare -ga arr_fil_in arr_cmd_bld
}


# Initialize hardcoded arguments and user-facing argument defaults.
function init_defs() {
    init_args_hardcoded
    init_arg_defs
}


# Parse command-line arguments.
function parse_args() {
    while [[ "$#" -gt 0 ]]; do
        case "${1}" in
            -v|--verbose)
                verbose=true
                shift 1
                ;;

            -dr|--dry[_-]run)
                dry_run=true
                shift 1
                ;;

            -en|--env|--env[_-]nam)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                env_nam="${2}"
                shift 2
                ;;

            -t|--thr|--threads)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                threads="${2}"
                shift 2
                ;;

            -a|--aln|--aligner)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                aligner="${2,,}"
                shift 2
                ;;

            -2m|--bt2[_-]mode)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                bt2_mode="${2,,}"
                bt2_mode_set=true
                shift 2
                ;;

            -2X|--bt2[_-]X)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                bt2_X="${2}"
                bt2_X_set=true
                shift 2
                ;;

            # Hidden per 'HELP.ALIAS.PUBLIC': reproduces the Bowtie 2 PE calls
            # made before 2026-10 ('--no-overlap --no-dovetail', no '-X') and
            # their alignments.
            -2i|--bt2[_-]inherited)
                bt2_inherited=true
                shift 1
                ;;

            # Hidden per 'HELP.ALIAS.PUBLIC': a measurement setting that makes
            # the relaxed Bowtie 2 PE call ('-I 0 -X <bt2_X>', without
            # '--no-mixed' or '--no-discordant') to measure how many pairs the
            # default call's pairing options remove.
            -2r|--bt2[_-]relaxed)
                bt2_relaxed=true
                shift 1
                ;;

            -ba|--bwa[_-]alg)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                bwa_alg="${2,,}"
                bwa_alg_set=true
                shift 2
                ;;

            -rf|--ref[_-]fa)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                ref_fa="${2}"
                shift 2
                ;;

            -mq|--mapq)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                mapq="${2}"
                shift 2
                ;;

            -rq|--req[_-]flg)
                req_flg=true
                shift 1
                ;;

            -um|--unal[_-]mode)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                unal_mode="${2,,}"
                unal_mode_set=true
                shift 2
                ;;

            -ix|--index)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                index="${2}"
                shift 2
                ;;

            -ci|--csv[_-]fil_in)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                csv_fil_in="${2}"
                shift 2
                ;;

            -do|--dir[_-]out)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                dir_out="${2}"
                shift 2
                ;;

            -ox|--out[_-]ext)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                out_ext="${2,,}"
                shift 2
                ;;

            -qn|--qname)
                qname=true
                shift 1
                ;;

            -sxs|--sfx[_-]se|--suffix[_-]se)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                sfx_se="${2}"
                sfx_se_set=true
                shift 2
                ;;

            -sxp|--sfx[_-]pe|--suffix[_-]pe)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                sfx_pe="${2}"
                sfx_pe_set=true
                shift 2
                ;;

            -deo|--dir[_-]eo)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                dir_eo="${2}"
                shift 2
                ;;

            -nj|--nam[_-]job)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                nam_job="${2}"
                shift 2
                ;;

            -mj|--max[_-]job)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                max_job="${2}"
                shift 2
                ;;

            -sl|--slurm)
                slurm=true
                shift 1
                ;;

            -tm|--time)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_align_fastqs >&2
                    return 1
                }
                time="${2}"
                time_set=true
                shift 2
                ;;

            *)
                echo_err "unknown option/parameter passed: '${1}'."
                echo >&2
                help_execute_align_fastqs >&2
                return 1
                ;;
        esac
    done
}


# Per 'HELP.PARAMETER.APPLICABILITY', refuse or warn about options that have no
# effect with these settings.
function check_opts_mode() {
    local re_se=';[^;,]+;'  # Matches a single-end entry, which has no comma.

    # Each aligner takes only its own options.
    check_opt_applies \
        refuse \
        --aligner "${aligner}" \
        bowtie2 \
        --bt2_mode "${bt2_mode_set}" \
        --bt2_X "${bt2_X_set}" \
        --bt2_inherited "${bt2_inherited}" \
        --bt2_relaxed "${bt2_relaxed}" \
        || return 1

    # The inherited call passes no '-X', so '--bt2_X' would change nothing.
    if [[ "${bt2_X_set}" == "true" && "${bt2_inherited}" == "true" ]]; then
        echo_err \
            "'--bt2_X' has no effect with '--bt2_inherited', which passes no" \
            "'-X'."
        return 1
    fi

    # Each makes its own paired-end call, so they cannot be combined.
    if [[ "${bt2_relaxed}" == "true" && "${bt2_inherited}" == "true" ]]; then
        echo_err \
            "'--bt2_relaxed' cannot be combined with '--bt2_inherited'; each" \
            "makes its own Bowtie 2 paired-end call."
        return 1
    fi

    # The inherited call keeps '--no-unal', so Bowtie 2 writes no unaligned
    # reads to separate.
    if [[ "${unal_mode}" == "separate" && "${bt2_inherited}" == "true" ]]
    then
        echo_err \
            "'--unal_mode separate' has no effect with '--bt2_inherited'," \
            "whose call writes no unaligned reads."
        return 1
    fi

    # Relaxed pairing is a paired-end call; with no paired-end entry, it has
    # nothing to change.
    if [[ "${bt2_relaxed}" == "true" && "${csv_fil_in}" != *,* ]]; then
        echo_err \
            "'--bt2_relaxed' is for paired-end input; it has no effect with" \
            "single-end input."
        return 1
    fi

    # 'bwa-mem2' has only 'mem', so asking for it changes nothing; anything
    # else is refused.
    if [[ "${aligner}" == "bwa-mem2" && "${bwa_alg}" == "mem" ]]; then
        check_opt_applies \
            warn \
            --aligner "${aligner}" \
            bwa \
            --bwa_alg "${bwa_alg_set}"
    else
        check_opt_applies \
            refuse \
            --aligner "${aligner}" \
            bwa \
            --bwa_alg "${bwa_alg_set}" \
            || return 1
    fi

    # Only CRAM output reads the reference, so it is not passed on otherwise.
    check_opt_applies \
        warn \
        --out_ext "${out_ext}" \
        cram \
        --ref_fa "${ref_fa}"

    if [[ "${out_ext}" != "cram" ]]; then ref_fa=""; fi

    # A paired-end entry holds two comma-separated files; with none, there are
    # no pairs to require.
    if [[ "${req_flg}" == "true" && "${csv_fil_in}" != *,* ]]; then
        echo_warn \
            "'--req_flg' has no effect with single-end input and is ignored."
        req_flg=false
    fi

    if [[ "${bt2_X_set}" == "true" && "${csv_fil_in}" != *,* ]]; then
        echo_warn \
            "'--bt2_X' has no effect with single-end input and is ignored."
        bt2_X_set=false
    fi

    if [[ "${bt2_inherited}" == "true" && "${csv_fil_in}" != *,* ]]; then
        echo_warn \
            "'--bt2_inherited' has no effect with single-end input and is" \
            "ignored."
        bt2_inherited=false
    fi

    # Say at submission what each job's log also says.
    if [[ "${bt2_relaxed}" == "true" ]]; then
        echo_warn \
            "'--bt2_relaxed' makes the relaxed Bowtie 2 paired-end call; its" \
            "output measures pairing and is not for signal or scaling."
    fi

    if [[ "${unal_mode}" == "separate" ]]; then
        echo_warn \
            "'--unal_mode separate' writes the records that the alignment" \
            "file leaves out to diagnostic files, which are not for signal or" \
            "scaling."
    fi

    # Each suffix names the files of one layout, so it is required when an
    # entry has that layout and is not passed on otherwise; only a suffix given
    # on the command line draws a warning.
    if [[ ";${csv_fil_in};" =~ ${re_se} ]]; then
        validate_var "sfx_se" "${sfx_se}" || return 1
    else
        if [[ "${sfx_se_set}" == "true" ]]; then
            echo_warn \
                "'--sfx_se' has no effect with paired-end input and is" \
                "ignored."
        fi

        sfx_se=""
    fi

    if [[ "${csv_fil_in}" == *,* ]]; then
        validate_var "sfx_pe" "${sfx_pe}" || return 1
    else
        if [[ "${sfx_pe_set}" == "true" ]]; then
            echo_warn \
                "'--sfx_pe' has no effect with single-end input and is" \
                "ignored."
        fi

        sfx_pe=""
    fi
}


# Validate scalar arguments and assign derived scalar defaults.
function validate_args() {
    validate_var "env_nam" "${env_nam}" || return 1
    check_env_installed "${env_nam}" || return 1

    validate_var_dir  "dir_scr" "${dir_scr}" 0 false || return 1

    validate_var_file "scr_sub" "${scr_sub}" || return 1

    validate_var "threads" "${threads}" || return 1
    check_int_pos "${threads}" "threads" || return 1

    case "${aligner}" in
        bowtie2|bwa|bwa-mem2) : ;;
        *)
            echo_err \
                "'--aligner' must be 'bowtie2', 'bwa', or 'bwa-mem2':" \
                "'${aligner}'."
            return 1
            ;;
    esac

    case "${out_ext}" in
        bam|cram) : ;;
        *)
            echo_err \
                "'--out_ext' must be 'bam' or 'cram': '${out_ext}'."
            return 1
            ;;
    esac

    check_opts_mode || return 1

    case "${aligner}" in
        bowtie2)
            case "${bt2_mode}" in
                local|global|end-to-end) : ;;
                *)
                    echo_err \
                        "'--bt2_mode' must be 'local', 'global', or" \
                        "'end-to-end': '${bt2_mode}'."
                    return 1
                    ;;
            esac

            if [[ "${bt2_X_set}" == "true" ]]; then
                check_int_pos "${bt2_X}" "bt2_X" || return 1
            fi
            ;;

        bwa)
            case "${bwa_alg}" in
                mem|aln) : ;;
                *)
                    echo_err \
                        "'--bwa_alg' must be 'mem' or 'aln': '${bwa_alg}'."
                    return 1
                    ;;
            esac
            ;;
    esac

    validate_var "mapq" "${mapq}" || return 1

    case "${unal_mode}" in
        remove|separate) : ;;
        *)
            echo_err \
                "'--unal_mode' must be 'remove' or 'separate': '${unal_mode}'."
            return 1
            ;;
    esac
    check_int_nonneg "${mapq}" "mapq" || return 1

    if [[ "${out_ext}" == "cram" ]]; then
        validate_var_file "ref_fa" "${ref_fa}" || return 1
    fi

    validate_var "index" "${index}" || return 1
    validate_var_dir "index parent directory" "$(dirname "${index}")" 0 false \
        || return 1

    if [[ "${aligner}" =~ ^(bwa|bwa-mem2)$ ]]; then
        validate_var_file "index" "${index}" || return 1
    fi

    validate_var "csv_fil_in" "${csv_fil_in}" || return 1
    validate_var_dir "csv_fil_in parent directory" \
        "$(dirname "${csv_fil_in%%[,;]*}")" 0 false || return 1

    validate_var_dir "dir_out" "${dir_out}" || return 1

    if [[ -z "${dir_eo}" ]]; then dir_eo="${dir_out}/logs"; fi
    validate_var_dir "dir_eo" "${dir_eo}" || return 1

    validate_var "nam_job" "${nam_job}" || return 1
}


# Parse input FASTQ vector.
function prepare_vecs() {
    unset arr_fil_in && declare -ga arr_fil_in
    IFS=';' read -r -a arr_fil_in <<< "${csv_fil_in}"
}


# Validate parsed FASTQ vector.
function validate_vecs() {
    check_arr_nonempty "arr_fil_in" "csv_fil_in" || return 1
    check_string_fastqs "${csv_fil_in}" "${sfx_se}" "${sfx_pe}" || return 1
}


# Configure local, GNU Parallel, or Slurm execution.
function config_exec() {
    validate_var "max_job" "${max_job}" || return 1
    check_int_pos "${max_job}" "max_job" || return 1

    # Only a Slurm job has a time limit.
    if [[ "${slurm}" != "true" && "${time_set}" == "true" ]]; then
        echo_warn "'--time' has no effect without '--slurm' and is ignored."
    fi

    if [[ "${slurm}" == "true" ]]; then
        max_job="$(reset_max_job "${max_job}" "${#arr_fil_in[@]}")"

        validate_var "time" "${time}" || return 1
        check_format_time "${time}" || return 1
    elif [[ "${max_job}" -le 1 ]]; then
        # Serial local execution does not require parallel job detection.
        par_job=1
        unset max_job time
    else
        IFS=';' read -r threads par_job < <(
            set_params_parallel "${threads}" "${max_job}"
        ) || return 1
        unset max_job time

        validate_var "par_job" "${par_job}" || return 1
        check_int_pos "${par_job}" "par_job" || return 1
    fi

    if [[ "${verbose}" == "true" ]]; then
        print_parallel_info \
            "${slurm}" "${max_job:-UNSET}" "${par_job:-UNSET}" "${threads}" \
            "arr_fil_in" \
            || return 1
    fi
}


# Activate environment.
function setup_env() {
    local -a arr_env_msg

    arr_env_msg=(
        "'handle_env' failed for 'env_nam=${env_nam}'. Check that"
        "Conda/Mamba are available and that the environment exists."
    )

    if [[ "${verbose}" == "true" ]]; then
        if ! handle_env "${env_nam}"; then
            echo_err "${arr_env_msg[*]}"
            return 1
        fi

        echo
    else
        if ! handle_env "${env_nam}" > /dev/null 2>&1; then
            echo_err "${arr_env_msg[*]}"
            return 1
        fi
    fi
}


# Check tools needed by the selected dispatch mode.
function check_tools() {
    case "${aligner}" in
        bowtie2)  check_pgrm_path bowtie2  || return 1 ;;
        bwa)      check_pgrm_path bwa      || return 1 ;;
        bwa-mem2) check_pgrm_path bwa-mem2 || return 1 ;;
    esac

    check_pgrm_path md5sum || return 1
    check_pgrm_path samtools || return 1

    if [[ "${slurm}" == "true" ]]; then
        check_pgrm_path sbatch || return 1
    elif [[ "${par_job}" -gt 1 ]]; then
        check_pgrm_path parallel || return 1
    fi
}


# Report argument variable assignments if in verbose mode.
function print_state_debug() {
    if [[ "${verbose}" == "true" ]]; then
        print_banner_pretty "Hardcoded variable assignments"
        echo
        echo "env_nam=${env_nam}"
        echo "dir_scr=${dir_scr}"
        echo "scr_sub=${scr_sub}"
        echo "par_job=${par_job:-UNSET}"
        echo
        echo

        print_banner_pretty "Argument variable assignments"
        echo
        echo "verbose=${verbose}"
        echo "dry_run=${dry_run}"
        echo "threads=${threads}"
        echo "aligner=${aligner}"
        echo "bt2_mode=${bt2_mode}"
        echo "bt2_X=${bt2_X}"
        echo "bt2_inherited=${bt2_inherited}"
        echo "bt2_relaxed=${bt2_relaxed}"
        echo "bwa_alg=${bwa_alg}"
        echo "ref_fa=${ref_fa}"
        echo "out_ext=${out_ext}"
        echo "mapq=${mapq}"
        echo "req_flg=${req_flg}"
        echo "unal_mode=${unal_mode}"
        echo "index=${index}"
        echo "csv_fil_in=${csv_fil_in}"
        echo "dir_out=${dir_out}"
        echo "qname=${qname}"
        echo "sfx_se=${sfx_se}"
        echo "sfx_pe=${sfx_pe}"
        echo "dir_eo=${dir_eo}"
        echo "nam_job=${nam_job}"
        echo "max_job=${max_job:-UNSET}"
        echo "slurm=${slurm}"
        echo "time=${time:-UNSET}"
        echo
        echo

        print_banner_pretty "Array derived from variable"
        echo
        echo "arr_fil_in=( ${arr_fil_in[*]} )"
        echo
        echo
    fi
}


# Dispatch Slurm, GNU Parallel, or serial jobs.
function run_jobs() {
    local config idx log_err log_out
    local -a arr_cmd_slurm

    if [[ "${slurm}" == "true" ]]; then
        # Slurm execution.
        build_cmd "UNSET" || return 1

        arr_cmd_slurm=(
            sbatch
                --job-name="${nam_job}"
                --nodes=1
                --cpus-per-task="${threads}"
                --time="${time}"
                --error="${dir_eo}/${nam_job}.%A-%a.stderr.txt"
                --output="${dir_eo}/${nam_job}.%A-%a.stdout.txt"
                --array="1-${#arr_fil_in[@]}%${max_job}"
                "${arr_cmd_bld[@]}"
        )

        if [[ "${dry_run}" == "true" || "${verbose}" == "true" ]]; then
            print_banner_pretty "Call to 'sbatch'"
            echo
            printf '%q ' "${arr_cmd_slurm[@]}"
            echo
            echo
        fi

        if [[ "${dry_run}" == "false" ]]; then
            "${arr_cmd_slurm[@]}" || return 1
        fi
    else
        # Non-Slurm execution: GNU Parallel ('par_job > 1') or serial
        # ('par_job == 1').
        if [[ "${par_job}" -gt 1 ]]; then
            config="${dir_eo}/${nam_job}.config_parallel.txt"

            if [[ -f "${config}" ]]; then rm "${config}"; fi

            for idx in "${!arr_fil_in[@]}"; do
                build_cmd "${idx}" || return 1
                arr_cmd_bld=( "${BASH}" "${arr_cmd_bld[@]}" )

                IFS=';' read -r log_out log_err < <(
                    get_submit_logs "${arr_fil_in[idx]}"
                )

                {
                    print_built_cmd "${log_out}" "${log_err}"
                } >> "${config}" || {
                    echo_err "failed to write command, index no. '${idx}'."
                    return 1
                }
            done

            if [[ "${dry_run}" == "true" || "${verbose}" == "true" ]]; then
                print_banner_pretty "GNU Parallel execution"
                echo
                parallel --jobs "${par_job}" --dryrun < "${config}" \
                    || return 1
                echo
                echo
            fi

            if [[ "${dry_run}" == "false" ]]; then
                parallel --jobs "${par_job}" < "${config}" || return 1
            fi
        else
            # Serial execution.
            build_cmd "UNSET" || return 1
            arr_cmd_bld=( "${BASH}" "${arr_cmd_bld[@]}" )

            log_out="${dir_eo}/${nam_job}_ser.stdout.txt"
            log_err="${dir_eo}/${nam_job}_ser.stderr.txt"

            if [[ "${dry_run}" == "true" || "${verbose}" == "true" ]]; then
                print_banner_pretty "Serial execution"
                echo
                print_built_cmd "${log_out}" "${log_err}"
                echo
            fi

            if [[ "${dry_run}" == "false" ]]; then
                "${arr_cmd_bld[@]}" >> "${log_out}" 2>> "${log_err}" \
                    || return 1
            fi
        fi
    fi

    # After the dispatch preview, a dry run makes one local call of the submit
    # script with '--dry_run', in every mode, so it also shows the commands
    # each entry would run; nothing is submitted, run, or written.
    if [[ "${dry_run}" == "true" ]]; then
        build_cmd "UNSET" || return 1
        print_banner_pretty "Dry run of 'submit_align_fastqs.sh'"

        env -u SLURM_ARRAY_TASK_ID \
            "${BASH}" "${arr_cmd_bld[@]}" --dry_run \
            || return 1

        echo
    fi
}


# Main script execution.
function main() {
    init_defs

    # Add this script to the call path that alignment-file records give
    # ('OUTPUT.ALIGNMENT.RECORD') by name, since Slurm runs a renamed copy.
    PIPELINE_CALLS="${PIPELINE_CALLS:+${PIPELINE_CALLS} > }"
    PIPELINE_CALLS+="execute_align_fastqs.sh"
    export PIPELINE_CALLS
    source_helpers_execute || return 1

    if [[ -z "${1:-}" || "${1}" =~ ^(-h|--h[e]?lp)$ ]]; then
        help_execute_align_fastqs >&2
        return 0
    fi

    parse_args "$@"   || return 1
    validate_args     || return 1
    prepare_vecs      || return 1
    validate_vecs     || return 1
    config_exec       || return 1
    setup_env         || return 1
    check_tools       || return 1
    print_state_debug || return 1
    run_jobs          || return 1
}


main "$@"
