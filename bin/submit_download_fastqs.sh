#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: submit_download_fastqs.sh
#
# Copyright 2024-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-4- and GPT-5-series models; most recent:
#   GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5).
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

# 'sbatch' copies this script, so '--dir_scr' must outrank 'BASH_SOURCE'.
function resolve_dir_scr() {
    local -a arr_args=( "$@" )
    local i

    for (( i = 0; i < ${#arr_args[@]}; i++ )); do
        case "${arr_args[i]}" in
            -ds|--dir[_-]scr)
                if
                    (( i + 1 < ${#arr_args[@]} )) \
                        && [[ -n "${arr_args[i + 1]}" ]] \
                        && [[ "${arr_args[i + 1]}" != -* ]]
                then
                    printf '%s\n' "${arr_args[i + 1]}"
                    return 0
                fi
                ;;
        esac
    done

    cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd
}


dir_scr="$(resolve_dir_scr "$@")" || {
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "failed to resolve the script directory." >&2
    exit 1
}

fil_hlp="${dir_scr}/../lib/bash/help/help_submit_download_fastqs.sh"

# 'sbatch' runs a copy, so 'BASH_SOURCE' can resolve outside the repo; if so,
# fail here rather than at a subsequent 'source'.
if [[ ! -d "${dir_scr}/../lib/bash" ]]; then
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "cannot locate helper libraries from '${dir_scr}'; pass '--dir_scr'" \
        "when this script is run from a copy." >&2
    exit 1
fi

# shellcheck source=lib/bash/help/help_submit_download_fastqs.sh
source "${fil_hlp}" || {
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "failed to source main help." >&2
    exit 1
}
unset fil_hlp


# Initialize argument variables.
function init_defs() {
    hlp_req="false"
    srr=""
    url_1=""
    url_2=""
    md5_1=""
    md5_2=""
    siz_1=""
    siz_2=""
    dir_out=""
    dir_sym=""
    use_existing="false"
    keep_names="false"
    nam_cus=""
    dir_eo=""
    nam_job=""
    dir_fnc=""
}


# Detect terminal help before resolving bootstrap arguments.
function scan_help_args() {
    local arg

    for arg in "$@"; do
        case "${arg}" in
            -h|--hlp|--help)
                hlp_req="true"
                return 0
                ;;
        esac
    done
}


# Source shared helpers after bootstrap argument parsing.
function source_helpers_submit() {
    local scr="${1:-}"
    local dir_scr_arg="${2:-}"
    local fnc_src

    if (( $# < 2 )); then
        echo "error(${scr:-unknown_script}::${FUNCNAME[0]}):" \
            "expected at least two arguments: 'scr' and 'dir_scr_arg'." >&2
        return 1
    fi

    if [[ -z "${scr}" ]]; then
        scr="unknown_script"
    fi

    if [[ -z "${dir_scr_arg}" ]]; then
        echo "error(${scr}::${FUNCNAME[0]}):" \
            "positional argument 2, 'dir_scr_arg', is missing." >&2
        return 1
    elif [[ ! -d "${dir_scr_arg}" ]]; then
        echo "error(${scr}::${FUNCNAME[0]}):" \
            "script directory not found: '${dir_scr_arg}'." >&2
        return 1
    fi

    dir_scr="${dir_scr_arg}"
    dir_fnc="${dir_scr_arg}/../lib/bash"
    fnc_src="${dir_fnc}/core/source_helpers.sh"

    if [[ ! -f "${fnc_src}" ]]; then
        echo "error(${scr}::${FUNCNAME[0]}):" \
            "script not found: '${fnc_src}'." >&2
        return 1
    fi

    # shellcheck disable=SC1090
    source "${fnc_src}" || {
        echo "error(${scr}::${FUNCNAME[0]}):" \
            "failed to source '${fnc_src}'." >&2
        return 1
    }

    source_helpers "${dir_fnc}" \
        check_args \
        check_env \
        check_inputs \
        format_outputs \
        workflows/download_fastqs \
        || {
            echo "error(${scr}::${FUNCNAME[0]}):" \
                "failed to source required helper scripts." >&2
            return 1
        }
}


# Parse the keyword submit interface.
function parse_args() {
    while [[ "$#" -gt 0 ]]; do
        case "${1}" in
            -h|--hlp|--help)
                hlp_req="true"
                return 0
                ;;

            -ds|--dir[_-]scr)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                dir_scr="${2}"
                shift 2
                ;;

            -sr|--srr)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                srr="${2}"
                shift 2
                ;;

            -u1|--url[_-]1)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                url_1="${2}"
                shift 2
                ;;

            -u2|--url[_-]2)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                url_2="${2}"
                shift 2
                ;;

            -m1|--md5[_-]1)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                md5_1="${2}"
                shift 2
                ;;

            -m2|--md5[_-]2)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                md5_2="${2}"
                shift 2
                ;;

            -s1|--siz[_-]1)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                siz_1="${2}"
                shift 2
                ;;

            -s2|--siz[_-]2)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                siz_2="${2}"
                shift 2
                ;;

            -do|--dir[_-]out)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                dir_out="${2}"
                shift 2
                ;;

            -dy|--dir[_-]sym|--dir[_-]symlink)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                dir_sym="${2}"
                shift 2
                ;;

            -ue|--use[_-]existing)
                use_existing="true"
                shift 1
                ;;

            -kn|--keep[_-]names)
                keep_names="true"
                shift 1
                ;;

            -nc|--nam[_-]cus)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                nam_cus="${2}"
                shift 2
                ;;

            -deo|--dir[_-]eo)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                dir_eo="${2}"
                shift 2
                ;;

            -nj|--nam[_-]job)
                require_optarg "${1}" "${2:-}" "main" || {
                    echo >&2
                    help_submit_download_fastqs >&2
                    return 1
                }
                nam_job="${2}"
                shift 2
                ;;

            *)
                echo_err "unknown option/parameter passed: '${1}'."
                echo >&2
                help_submit_download_fastqs >&2
                return 1
                ;;
        esac
    done
}


# Main script execution.
function main() {
    local i
    local -a arr_opt arr_cmd_dl

    init_defs
    scan_help_args "$@"

    if [[ "${hlp_req}" == "true" ]]; then
        help_submit_download_fastqs
        return 0
    fi

    if [[ -z "${1:-}" ]]; then
        help_submit_download_fastqs
        return 0
    fi

    source_helpers_submit "${0##*/}" "${dir_scr}" || return 1
    parse_args "$@"                               || return 1

    if [[ "${hlp_req}" == "true" ]]; then
        help_submit_download_fastqs
        return 0
    fi

    # Pass only the values given, so 'download_fastqs' reports a missing one.
    arr_opt=(
        --srr "${srr}"
        --url_1 "${url_1}"
        --url_2 "${url_2}"
        --md5_1 "${md5_1}"
        --md5_2 "${md5_2}"
        --siz_1 "${siz_1}"
        --siz_2 "${siz_2}"
        --dir_out "${dir_out}"
        --dir_sym "${dir_sym}"
        --nam_cus "${nam_cus}"
        --dir_eo "${dir_eo}"
        --nam_job "${nam_job}"
    )

    for (( i = 0; i < ${#arr_opt[@]}; i += 2 )); do
        if [[ -n "${arr_opt[i + 1]}" ]]; then
            arr_cmd_dl+=( "${arr_opt[i]}" "${arr_opt[i + 1]}" )
        fi
    done

    if [[ "${use_existing}" == "true" ]]; then
        arr_cmd_dl+=( --use_existing )
    fi

    if [[ "${keep_names}" == "true" ]]; then
        arr_cmd_dl+=( --keep_names )
    fi

    download_fastqs "${arr_cmd_dl[@]}"
}


main "$@"
