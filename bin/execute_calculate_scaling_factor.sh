#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: execute_calculate_scaling_factor.sh
#
# Copyright 2024-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-4- and GPT-5-series models; most recent:
#   GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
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
        help/help_execute_calculate_scaling_factor \
        manage_parallel \
        wrap_cmd \
        || {
            echo "error($(basename "${BASH_SOURCE[0]}")::${FUNCNAME[0]}):" \
                "failed to source required helper scripts." >&2
            return 1
        }
}


function build_cmd() {
    local idx="${1:-}"
    local csv_mip_i csv_min_i csv_sip_i="" csv_sin_i=""
    local len_mip_i len_min_i
    local dep_mip_i dep_min_i dep_sip_i="" dep_sin_i=""
    local lst_aln
    local show_help

    unset arr_cmd_bld && declare -ga arr_cmd_bld

    show_help=$(cat << EOM
Usage
-----
  build_cmd
    [--help] [idx]

  Construct the command array 'arr_cmd_bld' for one call to 'submit_calculate_scaling_factor.sh'.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  idx : int
    Optional zero-based sample index.

    If omitted or set to 'UNSET', construct a non-indexed command using the current scalar/global argument values.

    If an index is supplied, construct a per-sample command using indexed values from reconstructed input arrays and broadcastable override arrays.

Expected globals
----------------
  scr_sub, fil_out, tbl_met, cfg_met : file
    Submission-script, output-table, metadata-table, and metadata-configuration paths, respectively.

  dir_scr, dir_eo : dir
    Script and wrapper-log directories, respectively.

  env_nam, mode, method, csv_sip, csv_sin, eqn, aln_typ, nam_job : str
    Environment, mode, method, serialized spike-IP inputs, serialized spike-input inputs, equation, alignment type, and job-name values, respectively.

  threads, dp : int
    Thread count and significant digits kept in output values, respectively.

  ref_fa : file
    Optional reference FASTA path.

  fil_mask : file
    Optional path of the regions to exclude.

  mode_mask : str
    How the mask is applied; used only with 'fil_mask'.

  chr_siz : file
    Optional chromosome sizes path.

  len_def : int
    Optional default fragment length.

  csv_len_mip : str
    Optional serialized main-IP fragment-length override.

  csv_len_min : str
    Optional serialized main-input fragment-length override.

  csv_dep_mip : str
    Optional serialized main-IP depth override.

  csv_dep_min : str
    Optional serialized main-input depth override.

  csv_dep_sip : str
    Optional serialized spike-IP depth override.

  csv_dep_sin : str
    Optional serialized spike-input depth override.

  arr_mip : array of file
    Reconstructed main-IP input paths for indexed calls.

  arr_min : array of file
    Reconstructed main-input paths for indexed calls.

  arr_sip : array of file
    Reconstructed spike-IP input paths for indexed calls.

  arr_sin : array of file
    Reconstructed spike-input paths for indexed calls.

  arr_len_mip : array of int
    Broadcastable main-IP fragment-length overrides.

  arr_len_min : array of int
    Broadcastable main-input fragment-length overrides.

  arr_dep_mip : array of int
    Broadcastable main-IP depth overrides.

  arr_dep_min : array of int
    Broadcastable main-input depth overrides.

  arr_dep_sip : array of int
    Broadcastable spike-IP depth overrides.

  arr_dep_sin : array of int
    Broadcastable spike-input depth overrides.

Returns
-------
  0 if 'arr_cmd_bld' is constructed successfully; 1 if argument parsing fails.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  - 'arr_cmd_bld' is written as a global indexed array.
  - Broadcastable override arrays may have length 0, 1, or n, where n is the number of samples.

Examples
--------
  1. Build the non-indexed submit command from validated scalar globals.
    '''bash
    build_cmd
    declare -p arr_cmd_bld
    '''

  2. Build the first per-sample command from prepared input and override arrays.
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

    if [[ "${idx}" != "UNSET" ]]; then
        check_int_nonneg "${idx}" "idx" || return 1
    fi

    csv_mip_i="${csv_mip}"
    csv_min_i="${csv_min}"

    len_mip_i="${csv_len_mip}"
    len_min_i="${csv_len_min}"
    dep_mip_i="${csv_dep_mip}"
    dep_min_i="${csv_dep_min}"

    if [[ "${mode}" == "spike" ]]; then
        csv_sip_i="${csv_sip}"
        csv_sin_i="${csv_sin}"
        dep_sip_i="${csv_dep_sip}"
        dep_sin_i="${csv_dep_sin}"
    fi

    if [[ "${idx}" != "UNSET" ]]; then
        csv_mip_i="${arr_mip[idx]}"
        csv_min_i="${arr_min[idx]}"

        if [[ "${mode}" == "spike" ]]; then
            csv_sip_i="${arr_sip[idx]}"
            csv_sin_i="${arr_sin[idx]}"
        fi

        if [[ ${#arr_len_mip[@]} -gt 0 ]]; then
            len_mip_i="${arr_len_mip[idx]}"
        fi

        if [[ ${#arr_len_min[@]} -gt 0 ]]; then
            len_min_i="${arr_len_min[idx]}"
        fi

        if [[ ${#arr_dep_mip[@]} -gt 0 ]]; then
            dep_mip_i="${arr_dep_mip[idx]}"
        fi

        if [[ ${#arr_dep_min[@]} -gt 0 ]]; then
            dep_min_i="${arr_dep_min[idx]}"
        fi

        if [[ ${#arr_dep_sip[@]} -gt 0 ]]; then
            dep_sip_i="${arr_dep_sip[idx]}"
        fi

        if [[ ${#arr_dep_sin[@]} -gt 0 ]]; then
            dep_sin_i="${arr_dep_sin[idx]}"
        fi
    fi

    arr_cmd_bld=(
        "${scr_sub}"
        --env_nam "${env_nam}"
        --dir_scr "${dir_scr}"
        --mode "${mode}"
    )

    # A job given every count reads no file, so it takes no threads or layout.
    if [[ "${all_cnt}" != "true" ]]; then
        arr_cmd_bld+=( --threads "${threads}" )
    fi

    if [[ "${mode}" == "spike" ]]; then
        arr_cmd_bld+=( --method "${method}" )
    fi

    if [[ "${all_cnt}" != "true" ]]; then
        arr_cmd_bld+=( --aln_typ "${aln_typ}" )
    fi

    # Pass the reference only to a call that reads CRAM, so a sample with BAM
    # files alone draws no warning.
    lst_aln=",${csv_mip_i},${csv_min_i},${csv_sip_i},${csv_sin_i},"
    if [[ -n "${ref_fa}" && "${lst_aln,,}" == *.cram,* ]]; then
        arr_cmd_bld+=( --ref_fa "${ref_fa}" )
    fi

    if [[ -n "${fil_mask}" ]]; then
        arr_cmd_bld+=( --fil_mask "${fil_mask}" --mode_mask "${mode_mask}" )
    fi

    if [[ -n "${chr_siz}" ]]; then
        arr_cmd_bld+=( --chr_siz "${chr_siz}" )
    fi

    arr_cmd_bld+=(
        --csv_mip "${csv_mip_i}"
        --csv_min "${csv_min_i}"
    )

    if [[ "${mode}" == "spike" ]]; then
        arr_cmd_bld+=(
            --csv_sip "${csv_sip_i}"
            --csv_sin "${csv_sin_i}"
        )
    fi

    arr_cmd_bld+=( --fil_out "${fil_out}" )

    if [[ "${idx}" != "UNSET" ]]; then
        arr_cmd_bld+=( --idx_out "${idx}" )
    fi

    if [[ "${mode}" == "siq" ]]; then
        arr_cmd_bld+=(
            --tbl_met "${tbl_met}"
            --cfg_met "${cfg_met}"
            --eqn "${eqn}"
        )
    fi

    if [[ -n "${len_def}" ]]; then
        arr_cmd_bld+=( --len_def "${len_def}" )
    fi

    if [[ -n "${len_mip_i}" ]]; then
        arr_cmd_bld+=( --csv_len_mip "${len_mip_i}" )
    fi
    if [[ -n "${len_min_i}" ]]; then
        arr_cmd_bld+=( --csv_len_min "${len_min_i}" )
    fi
    if [[ -n "${dep_mip_i}" ]]; then
        arr_cmd_bld+=( --csv_dep_mip "${dep_mip_i}" )
    fi
    if [[ -n "${dep_min_i}" ]]; then
        arr_cmd_bld+=( --csv_dep_min "${dep_min_i}" )
    fi
    if [[ -n "${dep_sip_i}" ]]; then
        arr_cmd_bld+=( --csv_dep_sip "${dep_sip_i}" )
    fi
    if [[ -n "${dep_sin_i}" ]]; then
        arr_cmd_bld+=( --csv_dep_sin "${dep_sin_i}" )
    fi
    if [[ -n "${dp}" ]]; then
        arr_cmd_bld+=( --dp "${dp}" )
    fi

    arr_cmd_bld+=(
        --dir_eo "${dir_eo}"
        --nam_job "${nam_job}"
    )
}


# Build the ordered part-file vector and final-table combiner command.
function build_cmd_cmb() {
    local idx idx_pad

    unset arr_prt arr_arg_cmb arr_cmd_cmb
    declare -ga arr_prt arr_arg_cmb arr_cmd_cmb

    for idx in "${!arr_mip[@]}"; do
        printf -v idx_pad '%06d' "${idx}"
        arr_prt+=( "${fil_out}.part.${idx_pad}" )
    done

    csv_prt="$(IFS=','; echo "${arr_prt[*]}")"

    arr_arg_cmb=(
        --mode "${mode}"
        --csv_fil_in "${csv_prt}"
        --fil_out "${fil_out}"
    )

    if [[ "${force}" == "true" ]]; then
        arr_arg_cmb+=( --force )
    fi

    if [[ "${no_parts}" == "true" ]]; then
        arr_arg_cmb+=( --no_parts )
    fi

    arr_cmd_cmb=( "${BASH}" "${scr_cmb}" "${arr_arg_cmb[@]}" )
}


# Build the final-table header command.
function build_cmd_hdr() {
    unset arr_cmd_hdr && declare -ga arr_cmd_hdr

    arr_cmd_hdr=(
        "${BASH}" "${scr_hdr}"
            --mode "${mode}"
            --fil_in "${fil_out}"
            --in_place
    )
}


# Build the Slurm command for dependent final-table assembly.
function build_cmd_cmb_slurm() {
    local id_dep="${1:-}"

    if [[ -z "${id_dep}" ]]; then
        echo_err "missing Slurm dependency job ID for part-file combination."
        return 1
    fi

    unset arr_cmd_cmb_slurm && declare -ga arr_cmd_cmb_slurm
    arr_cmd_cmb_slurm=(
        sbatch
            --parsable
            --job-name="${nam_job}_combine"
            --nodes=1
            --cpus-per-task=1
            --time="${time}"
            --output="${dir_eo}/${nam_job}_combine.%j.stdout.txt"
            --error="${dir_eo}/${nam_job}_combine.%j.stderr.txt"
            --dependency="afterok:${id_dep}"
            "${scr_cmb}"
                --dir_scr "${dir_scr}"
                "${arr_arg_cmb[@]}"
    )
}


# Build the Slurm command for dependent final-table header insertion.
function build_cmd_hdr_slurm() {
    local id_dep="${1:-}"

    if [[ -z "${id_dep}" ]]; then
        echo_err "missing Slurm dependency job ID for header insertion."
        return 1
    fi

    unset arr_cmd_hdr_slurm && declare -ga arr_cmd_hdr_slurm
    arr_cmd_hdr_slurm=(
        sbatch
            --parsable
            --job-name="${nam_job}_header"
            --nodes=1
            --cpus-per-task=1
            --time="${time}"
            --output="${dir_eo}/${nam_job}_header.%j.stdout.txt"
            --error="${dir_eo}/${nam_job}_header.%j.stderr.txt"
            --dependency="afterok:${id_dep}"
            "${scr_hdr}"
                --dir_scr "${dir_scr}"
                --mode "${mode}"
                --fil_in "${fil_out}"
                --in_place
    )
}


# Initialize hardcoded argument variables.
function init_args_hardcoded() {
    env_nam="env_protocol"
    scr_cmb="${dir_scr}/combine_parts_scaling_factor.sh"
    scr_hdr="${dir_scr}/write_header.sh"
    scr_sub="${dir_scr}/submit_calculate_scaling_factor.sh"
    par_job=""
}


# Initialize argument variables, assigning default values where applicable.
function init_arg_defs() {
    verbose=false
    dry_run=false
    force=false
    no_parts=false
    no_header=false

    threads=1
    threads_set=false

    mode="spike"
    method=""

    aln_typ="auto"
    aln_typ_set=false
    ref_fa=""
    fil_mask=""
    mode_mask=""       # clip; empty until '--fil_mask' is known
    chr_siz=""

    csv_mip=""
    csv_min=""
    csv_sip=""
    csv_sin=""

    fil_out=""

    tbl_met=""
    cfg_met=""
    eqn="6nd"
    eqn_set=false

    len_def=""
    csv_len_mip=""
    csv_len_min=""
    csv_dep_mip=""
    csv_dep_min=""
    csv_dep_sip=""
    csv_dep_sin=""

    dp=""

    dir_eo=""
    nam_job=""
    max_job=6
    slurm=false
    time="0:30:00"
    time_set=false

    unset arr_mip arr_min arr_sip arr_sin arr_len_mip arr_len_min
    unset arr_dep_mip arr_dep_min arr_dep_sip arr_dep_sin
    unset arr_prt arr_arg_cmb arr_cmd_bld arr_cmd_cmb arr_cmd_hdr

    declare -ga arr_mip arr_min arr_sip arr_sin
    declare -ga arr_len_mip arr_len_min
    declare -ga arr_dep_mip arr_dep_min arr_dep_sip arr_dep_sin
    declare -ga arr_prt arr_arg_cmb arr_cmd_bld arr_cmd_cmb arr_cmd_hdr
}


# Initialize hardcoded arguments and user-facing argument defaults.
function init_defs() {
    init_args_hardcoded
    init_arg_defs
}


# Parse arguments.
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
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                env_nam="${2}"
                shift 2
                ;;

            -t|--thr|--threads)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                threads="${2}"
                threads_set=true
                shift 2
                ;;

            -md|--mode)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                mode="${2,,}"
                shift 2
                ;;

            -me|--method)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                method="${2,,}"
                shift 2
                ;;

            -at|--align[_-]typ|--aln[_-]typ)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                aln_typ="${2,,}"
                aln_typ_set=true
                shift 2
                ;;

            -rf|--ref[_-]fa)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                ref_fa="${2}"
                shift 2
                ;;

            -fm|--fil[_-]mask)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor
                    return 1
                }
                fil_mask="${2}"
                shift 2
                ;;

            -mm|--mode[_-]mask)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor
                    return 1
                }
                mode_mask="${2}"
                shift 2
                ;;

            -cs|--chr[_-]siz)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor
                    return 1
                }
                chr_siz="${2}"
                shift 2
                ;;

            -cmip|--csv[_-]mip)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_mip="${2}"
                shift 2
                ;;

            -cmin|--csv[_-]min)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_min="${2}"
                shift 2
                ;;

            -csip|--csv[_-]sip)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_sip="${2}"
                shift 2
                ;;

            -csin|--csv[_-]sin)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_sin="${2}"
                shift 2
                ;;

            -fo|--fil[_-]out)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                fil_out="${2}"
                shift 2
                ;;

            -f|--force)
                force=true
                shift 1
                ;;

            -np|--no[_-]parts)
                no_parts=true
                shift 1
                ;;

            -nh|--no[_-]header)
                no_header=true
                shift 1
                ;;

            -tb|--tbl[_-]met)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                tbl_met="${2}"
                shift 2
                ;;

            -cm|--cfg[_-]met)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                cfg_met="${2}"
                shift 2
                ;;

            -eq|--eqn)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                eqn="${2,,}"
                eqn_set=true
                shift 2
                ;;

            -ld|--len[_-]def)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                len_def="${2}"
                shift 2
                ;;

            -clmp|--csv[_-]len[_-]mip)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_len_mip="${2}"
                shift 2
                ;;

            -clmn|--csv[_-]len[_-]min)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_len_min="${2}"
                shift 2
                ;;

            -cdmp|--csv[_-]dep[_-]mip)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_dep_mip="${2}"
                shift 2
                ;;

            -cdmn|--csv[_-]dep[_-]min)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_dep_min="${2}"
                shift 2
                ;;

            -cdsp|--csv[_-]dep[_-]sip)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_dep_sip="${2}"
                shift 2
                ;;

            -cdsn|--csv[_-]dep[_-]sin)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                csv_dep_sin="${2}"
                shift 2
                ;;

            -dp|--dp)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                dp="${2}"
                shift 2
                ;;

            -deo|--dir[_-]eo)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                dir_eo="${2}"
                shift 2
                ;;

            -nj|--nam[_-]job)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                nam_job="${2}"
                shift 2
                ;;

            -mj|--max[_-]job)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_execute_calculate_scaling_factor >&2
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
                    help_execute_calculate_scaling_factor >&2
                    return 1
                }
                time="${2}"
                time_set=true
                shift 2
                ;;

            *)
                echo_err "unknown option/parameter passed: '${1}'."
                echo >&2
                help_execute_calculate_scaling_factor >&2
                return 1
                ;;
        esac
    done
}


# Canonicalize mode and method aliases.
function canonicalize_args() {
    case "${mode}" in
        siq) : ;;

        spike|spk)
            mode="spike"

            if [[ -z "${method}" ]]; then
                method="chiprx_alpha_ratio"
            fi

            # TODO: comprehensive assessment/reassessment.
            case "${method}" in
                fractional|bioprotocol|bio_protocol|s)
                    # TODO: phase out hidden test alias 's' unless it remains
                    # useful for manuscript/blog drafting.
                    method="fractional"
                    ;;
                main_per_spike|main_spike_ratio|mps|m)
                    method="main_per_spike"
                    ;;
                chiprx_alpha_ratio|alpha_chiprx_ratio|chiprx_ratio|r)
                    # TODO: decide whether to keep hidden test alias 'r'.
                    method="chiprx_alpha_ratio"
                    ;;
                chiprx_alpha_ip|alpha_chiprx_ip|chiprx_ip)
                    method="chiprx_alpha_ip"
                    ;;
                chiprx_alpha_in|alpha_chiprx_in|chiprx_in)
                    method="chiprx_alpha_in"
                    ;;
                rxinput_alpha|alpha_rxinput|rxi_alpha|alpha_rxi|rxinput|rxi)
                    method="rxinput_alpha"
                    ;;
                *)
                    echo_err \
                        "'--method' must be 'fractional', 'main_per_spike'," \
                        "'chiprx_alpha_ratio', 'chiprx_alpha_ip'," \
                        "'chiprx_alpha_in', or 'rxinput_alpha': '${method}'."
                    return 1
                    ;;
            esac
            ;;

        *)
            echo_err "'--mode' must be 'siq' or 'spike': '${mode}'."
            return 1
            ;;
    esac

    check_opts_mode || return 1

    case "${aln_typ}" in
        pe|paired) aln_typ="pe" ;;
        se|single) aln_typ="se" ;;
        auto) : ;;
        *)
            echo_err \
                "'--aln_typ' must be 'pe', 'se', or 'auto': '${aln_typ}'."
            return 1
            ;;
    esac
}


# Per 'HELP.PARAMETER.APPLICABILITY', refuse options that have no effect in
# this mode.
function check_opts_mode() {
    local nam

    # Spike-in files, depths, and methods are for spike mode.
    check_opt_applies \
        refuse \
        --mode "${mode}" \
        spike \
        --method "${method}" \
        --csv_sip "${csv_sip}" \
        --csv_sin "${csv_sin}" \
        --csv_dep_sip "${csv_dep_sip}" \
        --csv_dep_sin "${csv_dep_sin}" \
        || return 1

    # Metadata, equations, and fragment lengths are for siQ mode.
    check_opt_applies \
        refuse \
        --mode "${mode}" \
        siq \
        --tbl_met "${tbl_met}" \
        --cfg_met "${cfg_met}" \
        --eqn "${eqn_set}" \
        --len_def "${len_def}" \
        --csv_len_mip "${csv_len_mip}" \
        --csv_len_min "${csv_len_min}" \
        || return 1

    # A supplied count does not say whether a mask was applied to it, while the
    # table says that the mask was applied to each of its counts.
    if [[ -n "${fil_mask}" ]]; then
        for nam in csv_dep_mip csv_dep_min csv_dep_sip csv_dep_sin; do
            if [[ -n "${!nam}" ]]; then
                echo_err \
                    "'--${nam}' cannot be used with '--fil_mask', under which" \
                    "every depth is counted from the alignment files."
                return 1
            fi
        done
    fi

    # '--len_def' is only the fallback length for single-end files that lack a
    # per-sample length; '--csv_len_mip'/'--csv_len_min' override any layout.
    if [[ -n "${len_def}" ]]; then
        case "${aln_typ}" in
            pe|paired)
                check_opt_applies \
                    warn \
                    --aln_typ "${aln_typ}" \
                    se,auto \
                    --len_def "${len_def}"
                len_def=""
                ;;

            *)
                if [[ -n "${csv_len_mip}" && -n "${csv_len_min}" ]]; then
                    echo_warn \
                        "'--len_def' has no effect with both '--csv_len_mip'" \
                        "and '--csv_len_min' and is ignored."
                    len_def=""
                fi
                ;;
        esac
    fi

    # With every count supplied, no alignment file is read: its layout and the
    # reference that decodes CRAM do nothing.
    all_cnt=false
    cnd_cnt=""

    if [[ -n "${csv_dep_mip}" && -n "${csv_dep_min}" ]]; then
        case "${mode}" in
            spike)
                if [[ -n "${csv_dep_sip}" && -n "${csv_dep_sin}" ]]; then
                    all_cnt=true
                    cnd_cnt="all four '--csv_dep_*' lists"
                fi
                ;;

            siq)
                if [[ -n "${csv_len_mip}" && -n "${csv_len_min}" ]]; then
                    all_cnt=true
                    cnd_cnt="both '--csv_dep_*' and both '--csv_len_*' lists"
                fi
                ;;
        esac
    fi

    if [[ "${all_cnt}" == "true" ]]; then
        if [[ "${aln_typ_set}" == "true" ]]; then
            echo_warn \
                "'--aln_typ' has no effect with ${cnd_cnt} and is ignored."
            aln_typ="auto"
        fi

        if [[ -n "${ref_fa}" ]]; then
            echo_warn \
                "'--ref_fa' has no effect with ${cnd_cnt} and is ignored."
            ref_fa=""
        fi
    fi
}


# Validate scalar arguments and assign derived scalar defaults.
function validate_args() {
    validate_var "env_nam" "${env_nam}" || return 1
    check_env_installed "${env_nam}" || return 1

    validate_var_dir  "dir_scr" "${dir_scr}" 0 false || return 1

    validate_var_file "scr_cmb" "${scr_cmb}" || return 1

    validate_var_file "scr_hdr" "${scr_hdr}" || return 1

    validate_var_file "scr_sub" "${scr_sub}" || return 1

    # With every count supplied, jobs read no file, so threads matter only for
    # sizing Slurm or parallel jobs, not for a serial local run.
    if [[
        "${all_cnt}" == "true"
            && "${slurm}" != "true"
            && "${max_job}" == "1"
    ]]; then
        if [[ "${threads_set}" == "true" ]]; then
            echo_warn \
                "'--threads' has no effect with ${cnd_cnt} in a serial local" \
                "run and is ignored."
        fi
    else
        validate_var "threads" "${threads}" || return 1
        check_int_pos "${threads}" "threads" || return 1
    fi

    validate_var "csv_mip" "${csv_mip}" || return 1
    validate_var_dir "csv_mip parent directory" \
        "$(dirname "${csv_mip%%[,;]*}")" 0 false || return 1
    check_str_delim "csv_mip" "${csv_mip}" || return 1

    validate_var "csv_min" "${csv_min}" || return 1
    validate_var_dir "csv_min parent directory" \
        "$(dirname "${csv_min%%[,;]*}")" 0 false || return 1
    check_str_delim "csv_min" "${csv_min}" || return 1

    if [[ "${mode}" == "spike" ]]; then
        validate_var "csv_sip" "${csv_sip}" || return 1
        validate_var_dir "csv_sip parent directory" \
            "$(dirname "${csv_sip%%[,;]*}")" 0 false || return 1
        check_str_delim "csv_sip" "${csv_sip}" || return 1

        validate_var "csv_sin" "${csv_sin}" || return 1
        validate_var_dir "csv_sin parent directory" \
            "$(dirname "${csv_sin%%[,;]*}")" 0 false || return 1
        check_str_delim "csv_sin" "${csv_sin}" || return 1
    fi

    validate_var "fil_out" "${fil_out}" || return 1

    if [[ "${fil_out}" == "-" ]]; then
        echo_err "'-' is not allowed for '--fil_out' in this wrapper."
        return 1
    fi

    validate_var_dir "fil_out parent directory" "$(dirname "${fil_out}")" \
        || return 1

    check_opts_mask false "${fil_out}" || return 1

    if [[ -e "${fil_out}" && "${force}" == "false" ]]; then
        echo_err \
            "output file already exists: '${fil_out}'." \
            "Supply '--force' to replace it."
        return 1
    fi

    if [[ "${mode}" == "siq" ]]; then
        validate_var_file "tbl_met" "${tbl_met}" || return 1

        validate_var_file "cfg_met" "${cfg_met}" || return 1

        validate_var "eqn" "${eqn}" || return 1

        case "${eqn}" in
            5|5nd|6|6nd) : ;;
            *)
                echo_err \
                    "'--eqn' must be '5', '5nd', '6', or '6nd': '${eqn}'."
                return 1
                ;;
        esac

        if [[
            "${aln_typ}" == "se"
                &&   -z "${len_def}"
                && ( -z "${csv_len_mip}" || -z "${csv_len_min}" )
        ]]; then
            echo_err \
                "for '--mode siq' with SE data, supply '--len_def' or both" \
                "'--csv_len_mip' and '--csv_len_min'."
            return 1
        fi

        unset csv_sip csv_sin csv_dep_sip csv_dep_sin
    else
        unset tbl_met cfg_met eqn
    fi

    if [[ -n "${len_def}" ]]; then
        check_int_pos "${len_def}" "len_def" || return 1
    fi

    if [[ -n "${dp}" ]]; then
        check_int_pos "${dp}" "dp" || return 1
    fi

    if [[ -z "${dir_eo}" ]]; then dir_eo="$(dirname "${fil_out}")/logs"; fi
    validate_var_dir "dir_eo" "${dir_eo}" || return 1

    if [[ -z "${nam_job}" ]]; then
        if [[ "${mode}" == "siq" ]]; then
            nam_job="calc_sf_siq_${eqn}"
        else
            nam_job="calc_sf_spike_${method}"
        fi
    fi

    validate_var "nam_job" "${nam_job}" || return 1
}


# Parse input and optional override vectors.
function prepare_vecs() {
    unset arr_mip arr_min && declare -ga arr_mip arr_min
    IFS=',' read -r -a arr_mip <<< "${csv_mip}"
    IFS=',' read -r -a arr_min <<< "${csv_min}"

    if [[ "${mode}" == "spike" ]]; then
        unset arr_sip arr_sin && declare -ga arr_sip arr_sin

        IFS=',' read -r -a arr_sip <<< "${csv_sip}"
        IFS=',' read -r -a arr_sin <<< "${csv_sin}"
    fi

    # Parse optional override vectors.
    unset \
        arr_len_mip arr_len_min \
        arr_dep_mip arr_dep_min arr_dep_sip arr_dep_sin
    declare -ga \
        arr_len_mip=() arr_len_min=() \
        arr_dep_mip=() arr_dep_min=() arr_dep_sip=() arr_dep_sin=()

    if [[ -n "${csv_len_mip}" ]]; then
        IFS=',' read -r -a arr_len_mip <<< "${csv_len_mip}"
    fi

    if [[ -n "${csv_len_min}" ]]; then
        IFS=',' read -r -a arr_len_min <<< "${csv_len_min}"
    fi

    if [[ -n "${csv_dep_mip}" ]]; then
        IFS=',' read -r -a arr_dep_mip <<< "${csv_dep_mip}"
    fi

    if [[ -n "${csv_dep_min}" ]]; then
        IFS=',' read -r -a arr_dep_min <<< "${csv_dep_min}"
    fi

    if [[ "${mode}" == "spike" && -n "${csv_dep_sip}" ]]; then
        IFS=',' read -r -a arr_dep_sip <<< "${csv_dep_sip}"
    fi

    if [[ "${mode}" == "spike" && -n "${csv_dep_sin}" ]]; then
        IFS=',' read -r -a arr_dep_sin <<< "${csv_dep_sin}"
    fi
}


# Validate prepared input and override vectors.
function validate_vecs() {
    check_arr_nonempty "arr_mip" "csv_mip" || return 1
    check_arr_nonempty "arr_min" "csv_min" || return 1
    check_arr_lengths  "arr_mip" "arr_min" || return 1

    for file in "${arr_mip[@]}" "${arr_min[@]}"; do
        validate_var_file "file" "${file}" || return 1
    done
    unset file

    if [[ "${mode}" == "spike" ]]; then
        check_arr_nonempty "arr_sip" "csv_sip" || return 1
        check_arr_nonempty "arr_sin" "csv_sin" || return 1
        check_arr_lengths  "arr_sip" "arr_sin" || return 1
        check_arr_lengths  "arr_sip" "arr_mip" || return 1

        for file in "${arr_sip[@]}" "${arr_sin[@]}"; do
            validate_var_file "file" "${file}" || return 1
        done
        unset file
    fi

    need_ref=false
    arr_aln=( "${arr_mip[@]}" "${arr_min[@]}" )

    if [[ "${mode}" == "spike" ]]; then
        arr_aln+=( "${arr_sip[@]}" "${arr_sin[@]}" )
    fi

    for file in "${arr_aln[@]}"; do
        if [[ "${file,,}" == *.cram ]]; then
            need_ref=true
            break
        fi
    done
    unset arr_aln file

    # A CRAM file is decoded only when a count is derived from it.
    if [[
        "${need_ref}" == "true"
            && -z "${ref_fa}"
            && "${all_cnt}" != "true"
    ]]; then
        echo_err "'--ref_fa' is required when an input alignment file is CRAM."
        return 1
    elif [[ "${need_ref}" == "false" && -n "${ref_fa}" ]]; then
        echo_warn \
            "'--ref_fa' has no effect without CRAM input and is ignored."
        ref_fa=""
    fi

    if [[ -n "${ref_fa}" ]]; then
        validate_var_file "ref_fa" "${ref_fa}" || return 1
    fi
    unset need_ref

    expand_arr_bcst \
        "${#arr_mip[@]}" \
        arr_len_mip arr_len_min arr_dep_mip arr_dep_min \
        || return 1

    if [[ "${mode}" == "spike" ]]; then
        expand_arr_bcst \
            "${#arr_mip[@]}" \
            arr_dep_sip arr_dep_sin \
            || return 1
    fi

    # Check optional override-vector values after broadcast-compatible lengths
    # are known.
    if (( ${#arr_len_mip[@]} > 0 )); then
        check_arr_num_pos arr_len_mip csv_len_mip || return 1
    fi

    if (( ${#arr_len_min[@]} > 0 )); then
        check_arr_num_pos arr_len_min csv_len_min || return 1
    fi

    if (( ${#arr_dep_mip[@]} > 0 )); then
        check_arr_int_pos arr_dep_mip csv_dep_mip || return 1
    fi

    if (( ${#arr_dep_min[@]} > 0 )); then
        check_arr_int_pos arr_dep_min csv_dep_min || return 1
    fi

    if [[ "${mode}" == "spike" ]]; then
        if (( ${#arr_dep_sip[@]} > 0 )); then
            check_arr_int_pos arr_dep_sip csv_dep_sip || return 1
        fi

        if (( ${#arr_dep_sin[@]} > 0 )); then
            check_arr_int_pos arr_dep_sin csv_dep_sin || return 1
        fi
    fi
}


# Build final-table combination and header commands.
function build_final_cmds() {
    build_cmd_cmb || return 1
    build_cmd_hdr || return 1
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
        max_job="$(reset_max_job "${max_job}" "${#arr_mip[@]}")"

        validate_var "time" "${time}" || return 1
        check_format_time "${time}" || return 1
    elif [[ "${max_job}" -le 1 ]]; then
        # Serial local execution does not require parallel job detection.
        par_job=1
        unset time

        validate_var "par_job" "${par_job}" || return 1
        check_int_pos "${par_job}" "par_job" || return 1
    else
        IFS=';' read -r threads par_job < <(
            set_params_parallel "${threads}" "${max_job}"
        ) || return 1
        unset time

        validate_var "par_job" "${par_job}" || return 1
        check_int_pos "${par_job}" "par_job" || return 1
    fi

    # Debug parallelization information.
    if [[ "${mode}" == "spike" ]]; then
        unset arr_extra && typeset -a arr_extra
        arr_extra=( "arr_sip" "arr_sin" )
    fi

    print_parallel_info \
        "${slurm}" "${max_job:-UNSET}" "${par_job:-UNSET}" "${threads}" \
        "arr_mip" "arr_min" "${arr_extra[@]}" \
        || return 1

    if [[ "${mode}" == "spike" ]]; then unset arr_extra; fi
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
    check_pgrm_path awk || return 1
    check_pgrm_path calculate_scaling_factor_siqchip || return 1
    check_pgrm_path calculate_scaling_factor_spike || return 1
    check_pgrm_path parse_metadata_siqchip || return 1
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
        echo "dir_scr=${dir_scr}"
        echo "scr_sub=${scr_sub}"
        echo "scr_cmb=${scr_cmb}"
        echo "scr_hdr=${scr_hdr}"
        echo "par_job=${par_job:-UNSET}"
        echo
        echo

        print_banner_pretty "Argument variable assignments"
        echo
        echo "verbose=${verbose}"
        echo "dry_run=${dry_run}"
        echo "env_nam=${env_nam}"
        echo "threads=${threads}"
        echo
        echo "mode=${mode}"
        echo "method=${method:-UNSET}"
        echo
        echo "aln_typ=${aln_typ}"
        echo "ref_fa=${ref_fa:-UNSET}"
        echo "fil_mask=${fil_mask:-UNSET}"
        echo "mode_mask=${mode_mask:-UNSET}"
        echo "chr_siz=${chr_siz:-UNSET}"
        echo "csv_mip=${csv_mip}"
        echo "csv_min=${csv_min}"
        echo "csv_sip=${csv_sip:-UNSET}"
        echo "csv_sin=${csv_sin:-UNSET}"
        echo "fil_out=${fil_out}"
        echo "force=${force}"
        echo "no_parts=${no_parts}"
        echo "no_header=${no_header}"
        echo
        echo "tbl_met=${tbl_met:-UNSET}"
        echo "cfg_met=${cfg_met:-UNSET}"
        echo "eqn=${eqn:-UNSET}"
        echo
        echo "len_def=${len_def:-UNSET}"
        echo "csv_len_mip=${csv_len_mip:-UNSET}"
        echo "csv_len_min=${csv_len_min:-UNSET}"
        echo "csv_dep_mip=${csv_dep_mip:-UNSET}"
        echo "csv_dep_min=${csv_dep_min:-UNSET}"
        echo "csv_dep_sip=${csv_dep_sip:-UNSET}"
        echo "csv_dep_sin=${csv_dep_sin:-UNSET}"
        echo
        echo "dp=${dp:-UNSET}"
        echo "dir_eo=${dir_eo}"
        echo "nam_job=${nam_job}"
        echo "max_job=${max_job:-UNSET}"
        echo "slurm=${slurm}"
        echo "time=${time:-UNSET}"
        echo
        echo

        print_banner_pretty "Arrays derived from variables"
        echo
        echo "arr_mip=( ${arr_mip[*]} )"
        echo
        echo "arr_min=( ${arr_min[*]} )"
        echo

        if [[ "${mode}" == "spike" ]]; then
            echo "arr_sip=( ${arr_sip[*]} )"
            echo
            echo "arr_sin=( ${arr_sin[*]} )"
            echo
        fi

        echo "arr_len_mip=( ${arr_len_mip[*]} )"
        echo
        echo "arr_len_min=( ${arr_len_min[*]} )"
        echo
        echo "arr_dep_mip=( ${arr_dep_mip[*]} )"
        echo
        echo "arr_dep_min=( ${arr_dep_min[*]} )"
        echo

        if [[ "${mode}" == "spike" ]]; then
            echo "arr_dep_sip=( ${arr_dep_sip[*]} )"
            echo
            echo "arr_dep_sin=( ${arr_dep_sin[*]} )"
            echo
        fi

        echo "arr_prt=( ${arr_prt[*]} )"
        echo

        echo
    fi
}


# Dispatch Slurm, GNU Parallel, or serial jobs.
function run_jobs() {
    if [[ "${slurm}" == "true" ]]; then
        # Slurm execution.
        build_cmd "UNSET" || return 1

        unset arr_cmd_slurm && declare -a arr_cmd_slurm
        arr_cmd_slurm=(
            sbatch
                --parsable
                --job-name="${nam_job}"
                --nodes=1
                --cpus-per-task="${threads}"
                --time="${time}"
                --output="${dir_eo}/${nam_job}.%A-%a.stdout.txt"
                --error="${dir_eo}/${nam_job}.%A-%a.stderr.txt"
                --array="1-${#arr_mip[@]}%${max_job}"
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
            if ! raw_job="$("${arr_cmd_slurm[@]}")"; then
                echo_err "failed to submit scaling-factor Slurm array."
                return 1
            fi

            id_job="${raw_job%%;*}"

            if ! [[ "${id_job}" =~ ^[1-9][0-9]*$ ]]; then
                echo_err \
                    "could not resolve Slurm array job ID from sbatch output:" \
                    "'${raw_job}'."
                return 1
            fi

            echo "Submitted batch job ${id_job}"

            build_cmd_cmb_slurm "${id_job}" || return 1

            if [[ "${verbose}" == "true" ]]; then
                print_banner_pretty "Call to dependent combiner 'sbatch'"
                echo
                printf '%q ' "${arr_cmd_cmb_slurm[@]}"
                echo
                echo
            fi

            if ! raw_cmb="$("${arr_cmd_cmb_slurm[@]}")"; then
                echo_err \
                    "submitted scaling-factor Slurm array '${id_job}' but" \
                    "failed to submit its dependent combiner job."
                echo "Run the combiner manually after array completion:" >&2
                printf '  %q ' "${arr_cmd_cmb[@]}" >&2
                echo >&2
                return 1
            fi

            id_cmb="${raw_cmb%%;*}"

            if ! [[ "${id_cmb}" =~ ^[1-9][0-9]*$ ]]; then
                echo_err \
                    "could not resolve dependent combiner job ID from sbatch" \
                    "output: '${raw_cmb}'."
                return 1
            fi

            echo "Submitted dependent combiner job ${id_cmb}"

            if [[ "${no_header}" == "false" ]]; then
                build_cmd_hdr_slurm "${id_cmb}" || return 1

                if [[ "${verbose}" == "true" ]]; then
                    print_banner_pretty "Call to dependent header 'sbatch'"
                    echo
                    printf '%q ' "${arr_cmd_hdr_slurm[@]}"
                    echo
                    echo
                fi

                if ! raw_hdr="$("${arr_cmd_hdr_slurm[@]}")"; then
                    echo_err \
                        "submitted dependent combiner job '${id_cmb}' but" \
                        "failed to submit its dependent header job."
                    echo \
                        "Write the header manually after combiner completion:" \
                        >&2
                    printf '  %q ' "${arr_cmd_hdr[@]}" >&2
                    echo >&2
                    return 1
                fi

                id_hdr="${raw_hdr%%;*}"

                if ! [[ "${id_hdr}" =~ ^[1-9][0-9]*$ ]]; then
                    echo_err \
                        "could not resolve dependent header job ID from" \
                        "sbatch output: '${raw_hdr}'."
                    return 1
                fi

                echo "Submitted dependent header job ${id_hdr}"
            fi
        else
            build_cmd_cmb_slurm "<array_job_id>" || return 1

            print_banner_pretty "Call to dependent combiner 'sbatch'"
            echo
            printf '%q ' "${arr_cmd_cmb_slurm[@]}"
            echo
            echo

            if [[ "${no_header}" == "false" ]]; then
                build_cmd_hdr_slurm "<combine_job_id>" || return 1

                print_banner_pretty "Call to dependent header 'sbatch'"
                echo
                printf '%q ' "${arr_cmd_hdr_slurm[@]}"
                echo
                echo
            fi
        fi
    else
        # Non-Slurm execution: GNU Parallel ('par_job > 1') or serial
        # ('par_job == 1').
        if [[ "${par_job}" -gt 1 ]]; then
            config="${dir_eo}/${nam_job}.config_parallel.txt"

            if [[ -f "${config}" ]]; then rm "${config}"; fi

            for idx in "${!arr_mip[@]}"; do
                build_cmd "${idx}" || return 1
                arr_cmd_bld=( "${BASH}" "${arr_cmd_bld[@]}" )

                IFS=';' read -r log_out log_err < <(
                    get_submit_logs "${arr_mip[idx]}"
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
                parallel --jobs "${par_job}" --dryrun < "${config}" || return 1
                echo
                echo
            fi

            if [[ "${dry_run}" == "false" ]]; then
                parallel --jobs "${par_job}" < "${config}" || return 1
            fi
        else
            if [[ "${dry_run}" == "true" || "${verbose}" == "true" ]]; then
                print_banner_pretty "Serial execution"
                echo

                for idx in "${!arr_mip[@]}"; do
                    build_cmd "${idx}" || return 1
                    arr_cmd_bld=( "${BASH}" "${arr_cmd_bld[@]}" )

                    IFS=';' read -r log_out log_err < <(
                        get_submit_logs "${arr_mip[idx]}"
                    )
                    print_built_cmd "${log_out}" "${log_err}"
                    echo
                done

                echo
            fi

            if [[ "${dry_run}" == "false" ]]; then
                for idx in "${!arr_mip[@]}"; do
                    build_cmd "${idx}" || return 1
                    arr_cmd_bld=( "${BASH}" "${arr_cmd_bld[@]}" )

                    IFS=';' read -r log_out log_err < <(
                        get_submit_logs "${arr_mip[idx]}"
                    )
                    "${arr_cmd_bld[@]}" >> "${log_out}" 2>> "${log_err}" \
                        || return 1
                done
            fi
        fi

        if [[ "${dry_run}" == "true" || "${verbose}" == "true" ]]; then
            print_banner_pretty "Scaling-factor part combination"
            echo
            printf '%q ' "${arr_cmd_cmb[@]}"
            echo
            echo

            if [[ "${no_header}" == "false" ]]; then
                print_banner_pretty "Scaling-factor header insertion"
                echo
                printf '%q ' "${arr_cmd_hdr[@]}"
                echo
                echo
            fi
        fi

        if [[ "${dry_run}" == "false" ]]; then
            "${arr_cmd_cmb[@]}" || return 1

            if [[ "${no_header}" == "false" ]]; then
                "${arr_cmd_hdr[@]}" || return 1
            fi
        fi
    fi
}


# Main script execution.
function main() {
    init_defs
    source_helpers_execute || return 1

    if [[ -z "${1:-}" || "${1}" =~ ^(-h|--h[e]?lp)$ ]]; then
        help_execute_calculate_scaling_factor >&2
        return 0
    fi

    parse_args "$@"   || return 1
    canonicalize_args || return 1
    validate_args     || return 1
    prepare_vecs      || return 1
    validate_vecs     || return 1
    build_final_cmds  || return 1
    config_exec       || return 1
    setup_env         || return 1
    check_tools       || return 1
    print_state_debug || return 1
    run_jobs          || return 1
}


main "$@"
