#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: execute_download_fastqs.sh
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

# Set the path to the maintained entrypoint directory.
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
        help/help_execute_download_fastqs \
        workflows/download_fastqs \
        wrap_cmd \
        || {
            echo "error($(basename "${BASH_SOURCE[0]}")::${FUNCNAME[0]}):" \
                "failed to source required helper scripts." >&2
            return 1
        }
}


function build_cmd() {
    local idx="${1:-}"
    local i show_help
    local -a arr_opt

    unset arr_cmd_bld && declare -ga arr_cmd_bld

    show_help=$(cat << EOM
Usage
-----
  build_cmd
    [--help] idx

  Construct the command array 'arr_cmd_bld' for one call to 'submit_download_fastqs.sh'.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  idx : int
    Zero-based index into the unique parsed download arrays.

Expected globals
----------------
  scr_sub : file
    Submission script path.

  arr_job_acc : array of str
    Parsed accession values.

  arr_job_url_1 : array of str
    Parsed read-1 URL values.

  arr_job_url_2 : array of str
    Parsed read-2 URL values.

  arr_job_md5_1, arr_job_md5_2 : array of str
    Parsed read-1 and read-2 MD5 values, respectively ('NA' when absent).

  arr_job_siz_1, arr_job_siz_2 : array of str
    Parsed read-1 and read-2 file sizes in bytes, respectively ('NA' when absent).

  dir_out : dir
    Download-output directory.

  dir_sym : dir
    Symlink-output directory.

  use_existing : bool
    Whether files already in 'dir_out' are checked instead of downloaded.

  keep_names : bool
    Whether the archive's read names are kept.

  arr_job_cus : array of str
    Parsed custom-name values.

  dir_eo : dir
    Directory for stderr and stdout log files.

  nam_job : str
    Job-name prefix.

Generated globals
-----------------
  arr_cmd_bld : array of str
    Indexed array containing one call to 'submit_download_fastqs.sh'.

Returns
-------
  0 if 'arr_cmd_bld' is constructed successfully; otherwise 1.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  - The submit wrapper receives '--dir_scr' for bootstrap helper sourcing, followed by one keyword option per worker value.
  - '--url_2' and the MD5 and size options are passed only when their value is not 'NA'; '--use_existing' and '--keep_names' only when true.

Examples
--------
  1. Display the builder contract before wrapper state is initialized.
    '''bash
    build_cmd --help
    '''

  2. Build the first prepared download job and inspect its command array.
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
        echo_err \
            "positional argument 1, 'idx', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    check_int_nonneg "${idx}" "idx" || return 1

    arr_cmd_bld=(
        "${scr_sub}"
            --dir_scr "${dir_scr}"
            --srr "${arr_job_acc[idx]}"
            --url_1 "${arr_job_url_1[idx]}"
    )

    # Pass the optional values only when the TSV gives them ('NA' otherwise),
    # so a single-end entry gets no second-mate options.
    arr_opt=(
        --url_2 "${arr_job_url_2[idx]}"
        --md5_1 "${arr_job_md5_1[idx]}"
        --md5_2 "${arr_job_md5_2[idx]}"
        --siz_1 "${arr_job_siz_1[idx]}"
        --siz_2 "${arr_job_siz_2[idx]}"
    )

    for (( i = 0; i < ${#arr_opt[@]}; i += 2 )); do
        if [[ "${arr_opt[i + 1]}" != "NA" ]]; then
            arr_cmd_bld+=( "${arr_opt[i]}" "${arr_opt[i + 1]}" )
        fi
    done

    arr_cmd_bld+=(
        --dir_out "${dir_out}"
        --dir_sym "${dir_sym}"
    )

    if [[ "${use_existing}" == "true" ]]; then
        arr_cmd_bld+=( --use_existing )
    fi

    if [[ "${keep_names}" == "true" ]]; then
        arr_cmd_bld+=( --keep_names )
    fi

    # shellcheck disable=SC2034
    arr_cmd_bld+=(
        --nam_cus "${arr_job_cus[idx]}"
        --dir_eo "${dir_eo}"
        --nam_job "${nam_job}"
    )
}


# Initialize hardcoded argument variables.
function init_args_hardcoded() {
    env_nam="env_protocol"
    scr_sub="${dir_scr}/submit_download_fastqs.sh"
}


# Initialize argument variables, assigning default values where applicable.
function init_arg_defs() {
    verbose=false
    dry_run=false
    threads=1
    fil_in=""
    dir_out=""
    dir_sym=""
    use_existing=false
    keep_names=false
    nam_job="download_fastqs"
    dir_eo=""
    slurm=false
    time="3:00:00"
    time_set=false
    config=""
    has_dup_dl=false

    unset arr_acc arr_url_1 arr_url_2 arr_cus
    unset arr_md5_1 arr_md5_2 arr_siz_1 arr_siz_2
    unset arr_job_acc arr_job_url_1 arr_job_url_2 arr_job_cus
    unset arr_job_md5_1 arr_job_md5_2 arr_job_siz_1 arr_job_siz_2
    unset arr_cmd_bld

    declare -ga arr_acc arr_url_1 arr_url_2 arr_cus
    declare -ga arr_md5_1 arr_md5_2 arr_siz_1 arr_siz_2
    declare -ga arr_job_acc arr_job_url_1 arr_job_url_2 arr_job_cus
    declare -ga arr_job_md5_1 arr_job_md5_2 arr_job_siz_1 arr_job_siz_2
    declare -ga arr_cmd_bld
}


# Initialize all script defaults.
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
                    help_execute_download_fastqs >&2
                    return 1
                }
                env_nam="${2}"
                shift 2
                ;;

            -t|--thr|--threads)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_download_fastqs >&2
                    return 1
                }
                threads="${2}"
                shift 2
                ;;

            -fi|--fil[_-]in)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_download_fastqs >&2
                    return 1
                }
                fil_in="${2}"
                shift 2
                ;;

            -do|--dir[_-]out)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_download_fastqs >&2
                    return 1
                }
                dir_out="${2}"
                shift 2
                ;;

            -dy|--dir[_-]sym|--dir[_-]symlink)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_download_fastqs >&2
                    return 1
                }
                dir_sym="${2}"
                shift 2
                ;;

            -ue|--use[_-]existing)
                use_existing=true
                shift 1
                ;;

            -kn|--keep[_-]names)
                keep_names=true
                shift 1
                ;;

            -nj|--nam[_-]job)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_download_fastqs >&2
                    return 1
                }
                nam_job="${2}"
                shift 2
                ;;

            -deo|--dir[_-]eo)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_download_fastqs >&2
                    return 1
                }
                dir_eo="${2}"
                shift 2
                ;;

            -sl|--slurm)
                slurm=true
                shift 1
                ;;

            -tm|--time)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_download_fastqs >&2
                    return 1
                }
                time="${2}"
                time_set=true
                shift 2
                ;;

            *)
                echo_err "unknown option/parameter passed: '${1}'."
                echo >&2
                help_execute_download_fastqs >&2
                return 1
                ;;
        esac
    done
}


# Check parsed argument values.
function validate_args() {
    validate_var "env_nam" "${env_nam}" || return 1
    check_env_installed "${env_nam}" || return 1

    validate_var_dir "dir_scr" "${dir_scr}" 0 false || return 1

    validate_var_file "scr_sub" "${scr_sub}" || return 1

    validate_var "threads" "${threads}" || return 1
    check_int_pos "${threads}" "threads" || return 1

    validate_var_file "fil_in" "${fil_in}" || return 1

    validate_var_dir "dir_out" "${dir_out}" || return 1
    dir_out="$(cd "${dir_out}" > /dev/null 2>&1 && pwd -P)" || {
        echo_err "failed to resolve output directory: '${dir_out}'."
        return 1
    }

    validate_var_dir "dir_sym" "${dir_sym}" || return 1
    dir_sym="$(cd "${dir_sym}" > /dev/null 2>&1 && pwd -P)" || {
        echo_err "failed to resolve symlink directory: '${dir_sym}'."
        return 1
    }

    validate_var "nam_job" "${nam_job}" || return 1

    if [[ -z "${dir_eo}" ]]; then dir_eo="${dir_out}/logs"; fi
    validate_var_dir "dir_eo" "${dir_eo}" || return 1
    dir_eo="$(cd "${dir_eo}" > /dev/null 2>&1 && pwd -P)" || {
        echo_err "failed to resolve log directory: '${dir_eo}'."
        return 1
    }

    # Only a Slurm job has a time limit.
    if [[ "${slurm}" != "true" && "${time_set}" == "true" ]]; then
        echo_warn "'--time' has no effect without '--slurm' and is ignored."
    fi

    if [[ "${slurm}" == "true" ]]; then
        validate_var "time" "${time}" || return 1
        check_format_time "${time}" || return 1
    fi
}


# Activate environment.
function setup_env() {
    local out
    local -a arr_env_msg

    # TODO: this environment activation block is repeated verbatim across many
    # 'execute_*.sh' scripts, so modularize it.
    arr_env_msg=(
        "'handle_env' failed for 'env_nam=${env_nam}'. Check that Conda/Mamba"
        "are available and that the environment exists."
    )

    if [[ "${verbose}" == "true" ]]; then
        if
            out="$(handle_env "${env_nam}")"
        then
            print_banner_pretty \
                -tx "${out:-"${env_nam} already active."}" \
                -w "%"
            echo
            echo
        else
            echo_err "${arr_env_msg[*]}"
            return 1
        fi
    else
        if
            ! handle_env "${env_nam}" > /dev/null 2>&1
        then
            echo_err "${arr_env_msg[*]}"
            return 1
        fi
    fi
}


# Check tools needed by the selected dispatch mode.
function check_tools() {
    check_pgrm_path cut  || return 1
    check_pgrm_path gzip || return 1
    check_pgrm_path ln   || return 1
    check_pgrm_path wget || return 1

    if [[ "${slurm}" == "true" ]]; then
        check_pgrm_path sbatch || return 1
    fi

    if [[ "${threads}" -gt 1 ]]; then
        check_pgrm_path parallel || return 1
    fi
}


# Parse the download metadata TSV into raw vectors.
function parse_tbl_dl() {
    local run_acc_idx=""
    local custom_name_idx=""
    local url_col_idx=""
    local md5_idx=""
    local siz_idx=""
    local iter=0
    local n_fq=0
    local n_fq_md5=0
    local line i
    local run_acc custom_name urls
    local -a arr_hdr arr_url_fq arr_md5 arr_siz

    unset arr_acc arr_url_1 arr_url_2 arr_cus
    unset arr_md5_1 arr_md5_2 arr_siz_1 arr_siz_2
    declare -ga arr_acc arr_url_1 arr_url_2 arr_cus
    declare -ga arr_md5_1 arr_md5_2 arr_siz_1 arr_siz_2

    while IFS=$'\t' read -r line || [[ -n "${line}" ]]; do
        (( iter++ )) || true

        if [[ "${verbose}" == "true" ]]; then
            echo "Processing line #${iter}: ${line}"
        fi

        if [[ "${iter}" -eq 1 ]]; then
            IFS=$'\t' read -r -a arr_hdr <<< "${line}"

            for i in "${!arr_hdr[@]}"; do
                case "${arr_hdr[i]}" in
                    "run_accession") run_acc_idx=${i}     ;;
                    "custom_name")   custom_name_idx=${i} ;;
                    "fastq_ftp")     url_col_idx=${i}     ;;
                    "fastq_https")   url_col_idx=${i}     ;;
                    "fastq_md5")     md5_idx=${i}         ;;
                    "fastq_bytes")   siz_idx=${i}         ;;
                esac
            done

            if [[ -z "${run_acc_idx}" ]]; then
                echo_err \
                    "required column 'run_accession' was not found in header."
                return 1
            elif [[ -z "${custom_name_idx}" ]]; then
                echo_err \
                    "required column 'custom_name' was not found in header."
                return 1
            elif [[ -z "${url_col_idx}" ]]; then
                echo_err \
                    "no valid URL column found in header. Expected" \
                    "'fastq_ftp' or 'fastq_https'."
                return 1
            fi

            continue
        fi

        run_acc=$(echo "${line}" | cut -f $(( run_acc_idx + 1 )))
        custom_name=$(echo "${line}" | cut -f $(( custom_name_idx + 1 )))
        urls=$(echo "${line}" | cut -f $(( url_col_idx + 1 )))

        if [[ -z "${run_acc}" || "${run_acc}" == "NA" ]]; then
            run_acc="SRR_undefined_${iter}"
        fi

        if [[ -z "${custom_name}" || "${custom_name}" == "NA" ]]; then
            echo_err \
                "missing required custom_name for TSV line '${iter}'" \
                "('${run_acc}')."
            return 1
        fi

        if [[ -z "${urls}" || "${urls}" == "NA" ]]; then
            echo_err \
                "missing required FASTQ URL field for TSV line '${iter}'" \
                "('${run_acc}')."
            return 1
        fi

        IFS=';' read -r -a arr_url_fq <<< "${urls}"

        parse_fld_opt \
            "${line}" \
            "${md5_idx}" \
            "${#arr_url_fq[@]}" \
            "fastq_md5" \
            "${iter}" \
            "${run_acc}" \
            arr_md5 \
            || return 1

        parse_fld_opt \
            "${line}" \
            "${siz_idx}" \
            "${#arr_url_fq[@]}" \
            "fastq_bytes" \
            "${iter}" \
            "${run_acc}" \
            arr_siz \
            || return 1

        arr_acc+=( "${run_acc}" )
        arr_cus+=( "${custom_name}" )
        arr_md5_1+=( "${arr_md5[0]}" )
        arr_md5_2+=( "${arr_md5[1]}" )
        arr_siz_1+=( "${arr_siz[0]}" )
        arr_siz_2+=( "${arr_siz[1]}" )

        if [[ ${#arr_url_fq[@]} -eq 1 ]]; then
            if [[ -z "${arr_url_fq[0]}" || "${arr_url_fq[0]}" == "NA" ]]; then
                echo_err \
                    "missing FASTQ URL for TSV line '${iter}'" \
                    "('${run_acc}')."
                return 1
            fi

            arr_url_1+=( "${arr_url_fq[0]}" )
            arr_url_2+=( "NA" )
        elif [[ ${#arr_url_fq[@]} -eq 2 ]]; then
            if [[ -z "${arr_url_fq[0]}" || -z "${arr_url_fq[1]}" ]]; then
                echo_err \
                    "missing one or more paired-end FASTQ URLs for TSV line" \
                    "'${iter}' ('${run_acc}')."
                return 1
            fi

            arr_url_1+=( "${arr_url_fq[0]}" )
            arr_url_2+=( "${arr_url_fq[1]}" )
        else
            echo_err "unexpected number of FASTQ URLs for '${run_acc}'."
            return 1
        fi

        for i in "${!arr_url_fq[@]}"; do
            (( n_fq++ )) || true

            if [[ "${arr_md5[i]}" != "NA" ]]; then
                (( n_fq_md5++ )) || true
            fi
        done
    done < "${fil_in}"

    if (( n_fq_md5 < n_fq )); then
        echo_warn \
            "$(( n_fq - n_fq_md5 )) of ${n_fq} FASTQ files have no MD5" \
            "('fastq_md5') in '${fil_in}', so their downloads are checked" \
            "only with 'gzip -t'."
    fi

    if (( n_fq_md5 > 0 )); then
        check_pgrm_path md5sum || return 1
    fi
}


# Read one optional ';'-separated column into a two-element array whose values
# match the URLs; an absent column, or an empty or 'NA' field, gives 'NA' for
# each.
function parse_fld_opt() {
    local line="${1}"
    local idx="${2}"
    local n_url="${3}"
    local col="${4}"
    local iter="${5}"
    local run_acc="${6}"
    local -n ref_arr="${7}"
    local fld
    local -a arr_fld

    ref_arr=( "NA" "NA" )

    if [[ -z "${idx}" ]]; then
        return 0
    fi

    fld=$(echo "${line}" | cut -f $(( idx + 1 )))

    if [[ -z "${fld}" || "${fld}" == "NA" ]]; then
        return 0
    fi

    IFS=';' read -r -a arr_fld <<< "${fld}"

    if (( ${#arr_fld[@]} != n_url )); then
        echo_err \
            "column '${col}' has ${#arr_fld[@]} value(s) but there are" \
            "${n_url} URL(s) for TSV line '${iter}' ('${run_acc}')."
        return 1
    fi

    # shellcheck disable=SC2034  # 'ref_arr' names the caller's array.
    ref_arr=( "${arr_fld[0]:-NA}" "${arr_fld[1]:-NA}" )
}


# Validate raw download vectors.
function validate_vecs_dl() {
    check_arr_nonempty "arr_acc"   "download entries"         || return 1
    check_arr_nonempty "arr_url_1" "FASTQ URL entries"        || return 1
    check_arr_nonempty "arr_url_2" "second FASTQ URL entries" || return 1
    check_arr_nonempty "arr_cus"   "custom-name entries"      || return 1

    check_arr_lengths "arr_acc" "arr_url_1" || return 1
    check_arr_lengths "arr_acc" "arr_url_2" || return 1
    check_arr_lengths "arr_acc" "arr_cus"   || return 1
    check_arr_lengths "arr_acc" "arr_md5_1" || return 1
    check_arr_lengths "arr_acc" "arr_md5_2" || return 1
    check_arr_lengths "arr_acc" "arr_siz_1" || return 1
    check_arr_lengths "arr_acc" "arr_siz_2" || return 1
}


# Build the unique raw-download job vectors.
function parse_jobs_uniq() {
    local i key
    local -A map_seen_key_acc map_seen_cus

    unset arr_job_acc arr_job_url_1 arr_job_url_2 arr_job_cus
    unset arr_job_md5_1 arr_job_md5_2 arr_job_siz_1 arr_job_siz_2

    declare -ga arr_job_acc arr_job_url_1 arr_job_url_2 arr_job_cus
    declare -ga arr_job_md5_1 arr_job_md5_2 arr_job_siz_1 arr_job_siz_2

    has_dup_dl=false

    for i in "${!arr_acc[@]}"; do
        key="${arr_url_1[i]}"$'\t'"${arr_url_2[i]}"
        key+=$'\t'"${arr_md5_1[i]}"$'\t'"${arr_md5_2[i]}"
        key+=$'\t'"${arr_siz_1[i]}"$'\t'"${arr_siz_2[i]}"

        if [[ -n "${map_seen_cus[${arr_cus[i]}]:-}" ]]; then
            echo_err "duplicate custom_name in input TSV: '${arr_cus[i]}'."
            return 1
        fi
        map_seen_cus["${arr_cus[i]}"]=1

        if [[ -n "${map_seen_key_acc[${arr_acc[i]}]:-}" ]]; then
            if [[ "${map_seen_key_acc[${arr_acc[i]}]}" != "${key}" ]]; then
                echo_err \
                    "run_accession '${arr_acc[i]}' appears with conflicting" \
                    "FASTQ URL, MD5, or size values."
                return 1
            fi
            has_dup_dl=true
            continue
        fi

        map_seen_key_acc["${arr_acc[i]}"]="${key}"
        arr_job_acc+=( "${arr_acc[i]}" )
        arr_job_url_1+=( "${arr_url_1[i]}" )
        arr_job_url_2+=( "${arr_url_2[i]}" )
        arr_job_cus+=( "${arr_cus[i]}" )
        arr_job_md5_1+=( "${arr_md5_1[i]}" )
        arr_job_md5_2+=( "${arr_md5_2[i]}" )
        arr_job_siz_1+=( "${arr_siz_1[i]}" )
        arr_job_siz_2+=( "${arr_siz_2[i]}" )
    done

    check_arr_nonempty "arr_job_acc" "unique download entries" || return 1
    check_arr_lengths  "arr_job_acc" "arr_job_url_1"           || return 1
    check_arr_lengths  "arr_job_acc" "arr_job_url_2"           || return 1
    check_arr_lengths  "arr_job_acc" "arr_job_cus"             || return 1
    check_arr_lengths  "arr_job_acc" "arr_job_md5_1"           || return 1
    check_arr_lengths  "arr_job_acc" "arr_job_md5_2"           || return 1
    check_arr_lengths  "arr_job_acc" "arr_job_siz_1"           || return 1
    check_arr_lengths  "arr_job_acc" "arr_job_siz_2"           || return 1

    if [[ "${slurm}" == "true" && "${has_dup_dl}" == "true" ]]; then
        echo_err \
            "duplicate run_accession rows require local execution so" \
            "symlinks for all custom_name values can be created after the" \
            "unique download finishes."
        return 1
    fi
}


# Report current scalar and vector state in verbose mode.
function print_state_debug() {
    local el

    if [[ "${verbose}" != "true" ]]; then
        return 0
    fi

    print_banner_pretty "Hardcoded variable assignments"
    echo
    echo "env_nam=${env_nam}"
    echo "dir_scr=${dir_scr}"
    echo "scr_sub=${scr_sub}"
    echo
    echo
    print_banner_pretty "Argument variable assignments"
    echo
    echo "verbose=${verbose}"
    echo "dry_run=${dry_run}"
    echo "threads=${threads}"
    echo "fil_in=${fil_in}"
    echo "dir_out=${dir_out}"
    echo "dir_sym=${dir_sym}"
    echo "use_existing=${use_existing}"
    echo "keep_names=${keep_names}"
    echo "nam_job=${nam_job}"
    echo "dir_eo=${dir_eo}"
    echo "slurm=${slurm}"
    echo "time=${time}"
    echo

    echo
    print_banner_pretty "arr_acc elements"
    echo
    for el in "${arr_acc[@]}"; do echo "${el}"; done
    echo
    echo

    print_banner_pretty "arr_cus elements"
    echo
    for el in "${arr_cus[@]}"; do echo "${el}"; done
    echo
    echo

    print_banner_pretty "arr_url_1 elements"
    echo
    for el in "${arr_url_1[@]}"; do echo "${el}"; done
    echo
    echo

    print_banner_pretty "arr_url_2 elements"
    echo
    for el in "${arr_url_2[@]}"; do echo "${el}"; done
    echo
    echo

    print_banner_pretty "arr_md5_1 elements"
    echo
    for el in "${arr_md5_1[@]}"; do echo "${el}"; done
    echo
    echo

    print_banner_pretty "arr_md5_2 elements"
    echo
    for el in "${arr_md5_2[@]}"; do echo "${el}"; done
    echo
    echo

    print_banner_pretty "arr_siz_1 elements"
    echo
    for el in "${arr_siz_1[@]}"; do echo "${el}"; done
    echo
    echo

    print_banner_pretty "arr_siz_2 elements"
    echo
    for el in "${arr_siz_2[@]}"; do echo "${el}"; done
    echo
    echo
}


# Create a command file for GNU Parallel-backed execution if needed.
function prepare_config_parallel() {
    local i

    if [[ "${threads}" -le 1 ]]; then
        return 0
    fi

    config="${dir_eo}/${nam_job}.config_parallel.txt"

    if [[ -f "${config}" ]]; then
        rm -- "${config}" || {
            echo_err "failed to reset GNU Parallel config: '${config}'."
            return 1
        }
    fi

    for i in "${!arr_job_acc[@]}"; do
        build_cmd "${i}" || return 1
        arr_cmd_bld=( "${BASH}" "${arr_cmd_bld[@]}" )

        {
            print_built_cmd
        } >> "${config}" || {
            echo_err "failed to write command, index no. '${i}'."
            return 1
        }
    done
}


# Create all requested custom-name symlinks after local unique downloads.
function link_names_custom() {
    local i layout

    for i in "${!arr_acc[@]}"; do
        layout=se

        if [[ "${arr_url_2[i]}" != "NA" ]]; then
            layout=pe
        fi

        link_fastqs \
            "${dir_out}" \
            "${arr_acc[i]}" \
            "${dir_sym}" \
            "${arr_cus[i]}" \
            "${layout}" \
            || return 1
    done
}


# Dispatch Slurm, GNU Parallel, or serial download work.
function run_jobs() {
    local i cmd_wrap
    local -a arr_cmd_para arr_cmd_slurm

    if [[ "${slurm}" == "true" ]]; then
        if [[ "${threads}" -gt 1 ]]; then
            arr_cmd_para=(
                parallel
                    --jobs "${threads}"
            )

            cmd_wrap="$(
                printf '%q ' "${arr_cmd_para[@]}"
                printf '< %q' "${config}"
            )"

            arr_cmd_slurm=(
                sbatch
                    --job-name="${nam_job}"
                    --nodes=1
                    --cpus-per-task="${threads}"
                    --time="${time}"
                    --error="${config%.config_parallel.txt}.%A.stderr.txt"
                    --output="${config%.config_parallel.txt}.%A.stdout.txt"
                    --wrap="${cmd_wrap}"
            )

            if [[ "${dry_run}" == "true" || "${verbose}" == "true" ]]; then
                print_banner_pretty "Call to 'sbatch'"
                echo
                printf '%q ' "${arr_cmd_slurm[@]}"
                echo
                echo
            fi

            if [[ "${dry_run}" == "false" ]]; then
                "${arr_cmd_slurm[@]}" || {
                    echo_err "Slurm submission failed."
                    return 1
                }
            fi
        else
            echo_err \
                "Slurm submissions require 'threads > 1'; current value:" \
                "threads=${threads}."
            return 1
        fi
    else
        if [[ "${threads}" -gt 1 ]]; then
            if [[ "${dry_run}" == "true" || "${verbose}" == "true" ]]; then
                print_banner_pretty "GNU Parallel execution"
                echo
                parallel --jobs "${threads}" --dryrun < "${config}" || {
                    echo_err "GNU Parallel preview failed."
                    return 1
                }
                echo
                echo
            fi

            if [[ "${dry_run}" == "false" ]]; then
                parallel --jobs "${threads}" < "${config}" || {
                    echo_err "GNU Parallel execution failed."
                    return 1
                }
                link_names_custom || return 1
            fi
        else
            for i in "${!arr_job_acc[@]}"; do
                build_cmd "${i}" || return 1
                arr_cmd_bld=( "${BASH}" "${arr_cmd_bld[@]}" )

                if [[ "${dry_run}" == "true" || "${verbose}" == "true" ]]; then
                    print_banner_pretty "Serial execution"
                    echo
                    print_built_cmd
                    echo
                fi

                if [[ "${dry_run}" == "false" ]]; then
                    "${arr_cmd_bld[@]}" || {
                        echo_err \
                            "serial download worker failed for accession" \
                            "'${arr_job_acc[i]}'."
                        return 1
                    }
                fi
            done

            if [[ "${dry_run}" == "false" ]]; then
                link_names_custom || return 1
            fi
        fi
    fi
}


# Main script execution.
function main() {
    init_defs
    source_helpers_execute || return 1

    if [[ -z "${1:-}" || "${1}" =~ ^(-h|--h[e]?lp)$ ]]; then
        help_execute_download_fastqs >&2
        return 0
    fi

    parse_args "$@"         || return 1
    validate_args           || return 1
    setup_env               || return 1
    check_tools             || return 1
    parse_tbl_dl            || return 1
    validate_vecs_dl        || return 1
    parse_jobs_uniq         || return 1
    print_state_debug       || return 1
    prepare_config_parallel || return 1
    run_jobs                || return 1
}


main "$@"
