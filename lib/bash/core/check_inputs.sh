#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: check_inputs.sh
#
# Copyright 2024-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-4- and GPT-5-series models; most recent:
#   GPT-5.6);
# - Anthropic Claude Code (Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


# validate_var
# validate_file
# validate_dir
# validate_var_file
# validate_var_dir
# debug_var
# check_arr_files
# check_arr_lengths
# check_file_dir_exists
# debug_arr_contents
# check_arr_nonempty
# check_arr_len_bcst
# expand_arr_bcst
# check_opts_mask


# Require Bash >= 4.4 before defining functions.
if [[ -z "${BASH_VERSION:-}" ]]; then
    echo "error(shell):" \
        "this script must be sourced or run under Bash >= 4.4." >&2

    if [[ "${BASH_SOURCE[0]}" != "${0}" ]]; then
        return 1
    else
        exit 1
    fi
elif ((
    BASH_VERSINFO[0] < 4
        || ( BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 4 )
)); then
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "this script requires Bash >= 4.4; current version is" \
        "'${BASH_VERSION}'." >&2

    if [[ "${BASH_SOURCE[0]}" != "${0}" ]]; then
        return 1
    else
        exit 1
    fi
fi

# Source required helper functions if needed.
{
    _dir_src_in="$(
        cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd
    )"

    # shellcheck source=lib/bash/core/source_helpers.sh
    source "${_dir_src_in}/source_helpers.sh" || {
        echo "error($(basename "${BASH_SOURCE[0]}")):" \
            "failed to source '${_dir_src_in}/source_helpers.sh'." >&2

        if [[ "${BASH_SOURCE[0]}" != "${0}" ]]; then
            return 1
        else
            exit 1
        fi
    }

    source_helpers "${_dir_src_in}" \
        check_source format_outputs || {
            echo "error($(basename "${BASH_SOURCE[0]}")):" \
                "failed to source required helper dependencies." >&2

            if [[ "${BASH_SOURCE[0]}" != "${0}" ]]; then
                return 1
            else
                exit 1
            fi
        }

    unset _dir_src_in
}


function validate_var() {
    local var_nam="${1:-}"  # Variable name (for error messages)
    local var_val="${2:-}"  # Value to check for emptiness/unset state
    local idx="${3:-0}"     # Optional index (for arrays); defaults to '0'
    local show_help         # Help message

    show_help=$(cat << EOM
Usage
-----
  validate_var
    [--help] var_nam var_val [idx]

  Check that a variable value is non-empty.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  var_nam : str
    Variable name to use in error messages.

  2  var_val : str
    Value to check.

  3  idx : int
    Optional array index for error messages (default: 0).

Returns
-------
  0 if 'var_val' is non-empty; otherwise 1.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. After sourcing this file, accept a nonempty scalar value.
    '''bash
    validate_var "mode" "signal"
    '''

  2. Reject an empty value at a reported array index.
    '''bash
    if ! \\
        validate_var "csv_fil_in" "" 2
    then
        echo "csv_fil_in element 2 is empty" >&2
    fi
    '''
EOM
    )

    if [[ "${var_nam}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${var_nam}" ]]; then
        echo_err \
            "positional argument 1, 'var_nam', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if [[ -z "${var_val}" ]]; then
        if [[ "${idx}" -ne 0 ]]; then
            echo_err \
                "'${var_nam}' is empty or unset for array index '${idx}'."
        else
            echo_err \
                "'${var_nam}' is empty or unset."
        fi
        return 1
    fi
}


function validate_file() {
    local var_nam="${1:-}"    # Variable name (for error messages)
    local var_val="${2:-}"    # Value (file) to check for existence
    local idx="${3:-0}"       # Optional index (for arrays); defaults to '0'
    local chk_r="${4:-false}"  # If true, require file to be readable
    local show_help           # Help message

    show_help=$(cat << EOM
Usage
-----
  validate_file
    [--help] var_nam var_val [idx] [chk_r]

  Check that a file path assigned to a variable exists as a regular file.
  Optionally check that the file is readable.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  var_nam : str
    Variable name to use in error messages.

  2  var_val : file
    File path to check.

  3  idx : int
    Optional array index for error messages (default: 0).

  4  chk_r : bool
    Whether to require readability: case-insensitive Boolean-like true|t|yes|y|1 or false|f|no|n|0 (default: false).

Returns
-------
  0 if 'var_val' exists as a regular file and, when 'chk_r=true', is readable; otherwise 1.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  Accepted true-like values: true, t, yes, y, 1. Accepted false-like values: false, f, no, n, 0. Matching is case-insensitive; surrounding whitespace and empty values are invalid. Successful normalization emits 'true' or 'false'.

Examples
--------
  1. Require the sourced helper file to exist and be readable.
    '''bash
    validate_file "helper" "\${BASH_SOURCE[0]}" 0 "true"
    '''

  2. Reject a path that is not a regular file.
    '''bash
    if ! \\
        validate_file "fil_in" "/path/that/does/not/exist"
    then
        echo "fil_in is unavailable" >&2
    fi
    '''
EOM
    )

    if [[ "${var_nam}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${var_nam}" ]]; then
        echo_err \
            "positional argument 1, 'var_nam', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${var_val}" ]]; then
        echo_err \
            "positional argument 2, 'var_val', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    chk_r="$(normalize_bool "${chk_r}" "chk_r")" || return 1

    if [[ ! -f "${var_val}" ]]; then
        if [[ "${idx}" -ne 0 ]]; then
            echo_err \
                "'${var_nam}' does not exist as a regular file for array" \
                "index '${idx}'."
        else
            echo_err \
                "'${var_nam}' does not exist as a regular file."
        fi
        return 1
    elif [[ "${chk_r}" == "true" && ! -r "${var_val}" ]]; then
        if [[ "${idx}" -ne 0 ]]; then
            echo_err \
                "'${var_nam}' is not readable for array index '${idx}'."
        else
            echo_err \
                "'${var_nam}' is not readable."
        fi
        return 1
    fi
}


function validate_dir() {
    local var_nam="${1:-}"    # Variable name (for error messages)
    local var_val="${2:-}"    # Value (directory) to check
    local idx="${3:-0}"       # Optional index (for arrays); defaults to '0'
    local chk_w="${4:-true}"  # If true, require directory to be writable
    local show_help           # Help message

    show_help=$(cat << EOM
Usage
-----
  validate_dir
    [--help] var_nam var_val [idx] [chk_w]

  Check that a directory path assigned to a variable exists and, by default, is writable.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  var_nam : str
    Variable name to use in error messages.

  2  var_val : dir
    Directory path to check.

  3  idx : int
    Optional array index for error messages (default: 0).

  4  chk_w : bool
    Whether to require writability: case-insensitive Boolean-like true|t|yes|y|1 or false|f|no|n|0 (default: true).

Returns
-------
  0 if 'var_val' exists as a directory and, when 'chk_w=true', is writable; otherwise 1.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  Accepted true-like values: true, t, yes, y, 1. Accepted false-like values: false, f, no, n, 0. Matching is case-insensitive; surrounding whitespace and empty values are invalid. Successful normalization emits 'true' or 'false'.

Examples
--------
  1. Require the current directory to exist and be writable.
    '''bash
    validate_dir "dir_out" "\${PWD}" 0 "true"
    '''

  2. Reject a path that is not a directory.
    '''bash
    if ! \\
        validate_dir "dir_out" "/path/that/does/not/exist"
    then
        echo "dir_out is unavailable" >&2
    fi
    '''
EOM
    )

    if [[ "${var_nam}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${var_nam}" ]]; then
        echo_err \
            "positional argument 1, 'var_nam', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${var_val}" ]]; then
        echo_err \
            "positional argument 2, 'var_val', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    chk_w="$(normalize_bool "${chk_w}" "chk_w")" || return 1

    if [[ ! -d "${var_val}" ]]; then
        if [[ "${idx}" -ne 0 ]]; then
            echo_err \
                "directory for '${var_nam}' does not exist for array index" \
                "'${idx}'."
        else
            echo_err \
                "directory for '${var_nam}' does not exist."
        fi
        return 1
    elif [[ "${chk_w}" == "true" && ! -w "${var_val}" ]]; then
        if [[ "${idx}" -ne 0 ]]; then
            echo_err \
                "directory for '${var_nam}' is not writable for array index" \
                "'${idx}'."
        else
            echo_err \
                "directory for '${var_nam}' is not writable."
        fi
        return 1
    fi
}


function validate_var_file() {
    local var_nam="${1:-}"    # Variable name to use in error messages
    local pth_fil="${2:-}"    # File path to validate
    local idx="${3:-0}"       # Optional index (for arrays); defaults to '0'
    local chk_r="${4:-false}"  # If true, require file to be readable
    local show_help           # Help message

    show_help=$(cat << EOM
Usage
-----
  validate_var_file
    [--help] var_nam pth_fil [idx] [chk_r]

  Check that a variable value is set/non-empty and points to an existing
  regular file. Optionally check that the file is readable.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  var_nam : str
    Variable name to use in error messages.

  2  pth_fil : file
    File path to validate.

  3  idx : int
    Optional array index for error messages (default: 0).

  4  chk_r : bool
    Whether to require readability: case-insensitive Boolean-like true|t|yes|y|1 or false|f|no|n|0 (default: false).

Returns
-------
  0 if the value is non-empty and the file exists as a regular file and, when 'chk_r=true', is readable; otherwise 1.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  Accepted true-like values: true, t, yes, y, 1. Accepted false-like values: false, f, no, n, 0. Matching is case-insensitive; surrounding whitespace and empty values are invalid. Successful normalization emits 'true' or 'false'.

Examples
--------
  1. Validate a nonempty readable helper-file path.
    '''bash
    validate_var_file "helper" "\${BASH_SOURCE[0]}" 0 "true"
    '''

  2. Reject an empty required file value.
    '''bash
    if ! \\
        validate_var_file "fil_in" ""
    then
        echo "fil_in is required" >&2
    fi
    '''
EOM
    )

    if [[ "${var_nam}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${var_nam}" ]]; then
        echo_err \
            "positional argument 1, 'var_nam', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${pth_fil}" ]]; then
        echo_err \
            "positional argument 2, 'pth_fil', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    validate_var  "${var_nam}" "${pth_fil}" "${idx}" || return 1
    validate_file "${var_nam}" "${pth_fil}" "${idx}" "${chk_r}" || return 1
}


function validate_var_dir() {
    local var_nam="${1:-}"    # Variable name to use in error messages
    local pth_dir="${2:-}"    # Directory path to validate
    local idx="${3:-0}"       # Optional index (for arrays); defaults to '0'
    local chk_w="${4:-true}"  # If true, require directory to be writable
    local show_help           # Help message

    show_help=$(cat << EOM
Usage
-----
  validate_var_dir
    [--help] var_nam pth_dir [idx] [chk_w]

  Check that a variable value is set/non-empty and points to an existing directory. By default, also check that the directory is writable.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  var_nam : str
    Variable name to use in error messages.

  2  pth_dir : dir
    Directory path to validate.

  3  idx : int
    Optional array index for error messages (default: 0).

  4  chk_w : bool
    Whether to require writability: case-insensitive Boolean-like true|t|yes|y|1 or false|f|no|n|0 (default: true).

Returns
-------
  0 if the value is non-empty and the directory exists and, when 'chk_w=true', is writable; otherwise 1.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  Accepted true-like values: true, t, yes, y, 1. Accepted false-like values: false, f, no, n, 0. Matching is case-insensitive; surrounding whitespace and empty values are invalid. Successful normalization emits 'true' or 'false'.

Examples
--------
  1. Validate a nonempty writable output directory.
    '''bash
    validate_var_dir "dir_out" "\${PWD}" 0 "true"
    '''

  2. Reject an empty required directory value.
    '''bash
    if ! \\
        validate_var_dir "dir_out" ""
    then
        echo "dir_out is required" >&2
    fi
    '''
EOM
    )

    if [[ "${var_nam}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${var_nam}" ]]; then
        echo_err \
            "positional argument 1, 'var_nam', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${pth_dir}" ]]; then
        echo_err \
            "positional argument 2, 'pth_dir', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    validate_var "${var_nam}" "${pth_dir}" "${idx}" || return 1
    validate_dir "${var_nam}" "${pth_dir}" "${idx}" "${chk_w}" || return 1
}


# Print one or more variable-assignment strings to stderr.
function debug_var() { printf "%s\n\n" "$@" >&2; }


function check_arr_files() {
    local desc="${1:-}"  # Description of the file group being checked
    local file           # File path to validate
    local status=0       # Exit status: 1 once any file fails
    local show_help      # Help message

    show_help=$(cat << EOM
Usage
-----
  check_arr_files
    [--help] desc file1 [file2 ...]

  Check that all supplied file paths exist as nonempty regular files.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1   desc : str
    Short description of the file group being validated; used in error messages.

  2   file1 : file
    First file path to validate.

  3+  file2 : file
    Additional file path(s) to validate.

Returns
-------
  0 if all supplied files exist and are nonempty; otherwise 1, after naming each missing or empty file.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Validate the sourced helper file as a one-file group.
    '''bash
    check_arr_files "helper" "\${BASH_SOURCE[0]}"
    '''

  2. Reject a group containing a missing file.
    '''bash
    if ! \\
        check_arr_files "input BAM" "\${BASH_SOURCE[0]}" "/missing.bam"
    then
        echo "input BAM group is incomplete" >&2
    fi
    '''
EOM
    )

    if [[ "${desc}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${desc}" ]]; then
        echo_err \
            "positional argument 1, 'desc', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    shift

    # Check that files were supplied.
    if (( $# < 1 )); then
        echo_err \
            "no files supplied to validate for '${desc}'."
        return 1
    fi

    # Check each supplied file path, naming every one that fails.
    for file in "$@"; do
        if [[ ! -f "${file}" ]]; then
            echo_err \
                "'${desc}' file does not exist as a regular file: '${file}'."
            status=1
        elif [[ ! -s "${file}" ]]; then
            echo_err \
                "'${desc}' file is empty: '${file}'."
            status=1
        fi
    done

    return "${status}"
}


function check_arr_lengths() {
    local nam_arr_1="${1:-}"  # Name of first indexed array
    local nam_arr_2="${2:-}"  # Name of second indexed array
    local len_1               # Size of first array
    local len_2               # Size of second array
    local decl
    local show_help           # Help message

    show_help=$(cat << EOM
Usage
-----
  check_arr_lengths
    [--help] nam_arr_1 nam_arr_2

  Check that two named indexed arrays exist and have matching lengths.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  nam_arr_1 : str
    Name of the first indexed array.

  2  nam_arr_2 : str
    Name of the second indexed array.

Returns
-------
  0 if both arrays exist, are indexed arrays, and have the same length; otherwise 1.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  - Array names must be valid Bash variable names.
  - This helper uses namerefs and is intended for indexed arrays.

Examples
--------
  1. Accept two indexed arrays with matching lengths.
    '''bash
    arr_fil_in=( "a.bam" "b.bam" )
    arr_fil_out=( "a.bedGraph" "b.bedGraph" )
    check_arr_lengths "arr_fil_in" "arr_fil_out"
    '''

  2. Reject indexed arrays with different lengths.
    '''bash
    arr_fil_in=( "a.bam" "b.bam" )
    arr_fil_out=( "a.bedGraph" )
    if ! \\
        check_arr_lengths "arr_fil_in" "arr_fil_out"
    then
        echo "input and output arrays differ in length" >&2
    fi
    '''
EOM
    )

    if [[ "${nam_arr_1}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${nam_arr_1}" ]]; then
        echo_err \
            "positional argument 1, 'nam_arr_1', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${nam_arr_2}" ]]; then
        echo_err \
            "positional argument 2, 'nam_arr_2', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if [[
        ! "${nam_arr_1}" =~ ^[a-zA-Z_][a-zA-Z0-9_]*$
            || ! "${nam_arr_2}" =~ ^[a-zA-Z_][a-zA-Z0-9_]*$
    ]]; then
        echo_err \
            "invalid array name '${nam_arr_1}' and/or '${nam_arr_2}'."
        return 1
    fi

    if
        ! decl="$(declare -p "${nam_arr_1}" 2> /dev/null)"
    then
        echo_err \
            "'${nam_arr_1}' is unset."
        return 1
    elif [[ "${decl}" != declare\ -a* ]]; then
        echo_err \
            "'${nam_arr_1}' is not an indexed array."
        return 1
    fi

    if
        ! decl="$(declare -p "${nam_arr_2}" 2> /dev/null)"
    then
        echo_err \
            "'${nam_arr_2}' is unset."
        return 1
    elif [[ "${decl}" != declare\ -a* ]]; then
        echo_err \
            "'${nam_arr_2}' is not an indexed array."
        return 1
    fi

    local -n ref_1="${nam_arr_1}"
    local -n ref_2="${nam_arr_2}"

    len_1="${#ref_1[@]}"
    len_2="${#ref_2[@]}"

    if (( len_1 != len_2 )); then
        echo_err \
            "array length mismatch. '${nam_arr_1}' has '${len_1}'" \
            "element(s), whereas '${nam_arr_2}' has '${len_2}'."
        return 1
    fi

    return 0
}


# TODO: retire this function once all call sites have been moved to the
# 'validate_*' family.
function check_file_dir_exists() {
    local type="${1:-}"   # Item type: 'f' for file or 'd' for directory
    local item="${2:-}"   # File or directory path to check
    local name="${3:-}"   # Optional argument name for error messages
    local typ_itm msg
    # local check_flag
    local show_help

    show_help=$(cat << EOM
Usage
-----
  check_file_dir_exists
    [--help] type item [name]

  Check the existence of a file or directory based on the provided type.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  type : str
    Type to check for existence: 'f' for file or 'd' for directory.

  2  item : path
    File or directory path to check.

  3  name : str
    Optional argument name to associate with the item in error messages.

Returns
-------
  0 if the file or directory exists; otherwise, 1 and an error message.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Check an existing regular file.
    '''bash
    check_file_dir_exists "f" "\${BASH_SOURCE[0]}" "fil_in"
    '''

  2. Check an existing directory.
    '''bash
    check_file_dir_exists "d" "\${PWD}" "dir_out"
    '''
EOM
    )

    # Parse and check function parameters.
    if [[ "${type}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${type}" ]]; then
        echo_err \
            "positional argument 1, 'type', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${item}" ]]; then
        echo_err \
            "positional argument 2, 'item', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    # Validate 'type'.
    if [[ "${type}" != "f" && "${type}" != "d" ]]; then
        echo_err \
            "positional argument 1, 'type', is invalid: '${type}'. Expected" \
            "'f' for file or 'd' for directory."
        return 1
    fi

    # Check file or directory existence; construct and return error message if
    # applicable.
    if [[ "${type}" == "f" ]]; then
        typ_itm="file"
        msg="file does not exist"
    else
        typ_itm="directory"
        msg="directory does not exist"
    fi

    if [[ -n "${name}" ]]; then
        msg="${typ_itm} associated with '--${name}' does not exist"
    fi

    case "${type}" in
        f)
            if [[ ! -f "${item}" ]]; then
                echo_err \
                    "${msg}: '${item}'."
                return 1
            fi
            ;;
        d)
            if [[ ! -d "${item}" ]]; then
                echo_err \
                    "${msg}: '${item}'."
                return 1
            fi
            ;;
    esac
}


function debug_arr_contents() {
    local nam_arr    # Name of array variable to inspect
    local decl
    local show_help  # Help message

    show_help=$(cat << EOM
Usage
-----
  debug_arr_contents
    [--help] arr1 [arr2 ...]

  Print the contents of one or more named indexed arrays to stderr.

  For each supplied name, this helper
    - skips invalid variable names,
    - skips unset variables,
    - skips variables that are not indexed arrays, and
    - prints non-empty indexed arrays in a compact debug form.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1   arr1 : str
    Name of the first indexed array to inspect.

  2+  arr2 : str
    Name(s) of additional indexed arrays to inspect.

Returns
-------
  0; invalid, unset, or non-indexed variables are skipped silently.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Print one nonempty indexed array.
    '''bash
    arr_fil_in=( "a.bam" "b.bam" )
    debug_arr_contents "arr_fil_in"
    '''

  2. Inspect several arrays while silently skipping an unset name.
    '''bash
    arr_fil_in=( "a.bam" )
    arr_fil_out=( "a.bedGraph" )
    debug_arr_contents "arr_fil_in" "arr_fil_out" "arr_unset"
    '''
EOM
    )

    if [[ "${1:-}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${1:-}" ]]; then
        echo_err \
            "at least one array name must be supplied."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    for nam_arr in "$@"; do
        if ! [[ "${nam_arr}" =~ ^[a-zA-Z_][a-zA-Z0-9_]*$ ]]; then
            continue
        fi

        if
            ! decl="$(declare -p "${nam_arr}" 2> /dev/null)"
        then
            continue
        elif [[ "${decl}" != declare\ -a* ]]; then
            continue
        fi

        local -n ref_arr="${nam_arr}"
        if (( ${#ref_arr[@]} > 0 )); then
            echo "  - ${nam_arr}=( ${ref_arr[*]} )" >&2
        fi
    done
}


function check_arr_nonempty() {
    local nam_arr="${1:-}"
    local src_nam="${2:-}"
    local len_arr=0
    local decl
    local show_help

    show_help=$(cat << EOM
Usage
-----
  check_arr_nonempty
    [--help] nam_arr src_nam

  Check that reconstructed array 'nam_arr' has at least one element after being built from serialized source variable 'src_nam'.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  nam_arr : str
    Name of the reconstructed array variable to check.

  2  src_nam : str
    Name of the serialized source variable from which the array was reconstructed.

Returns
-------
  0 if the reconstructed array is non-empty; 1 if argument parsing fails or if the array is empty.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Accept a reconstructed array with one element.
    '''bash
    arr_fil_in=( "sample.bam" )
    check_arr_nonempty "arr_fil_in" "csv_fil_in"
    '''

  2. Reject an empty reconstructed array.
    '''bash
    arr_fil_in=()
    if ! \\
        check_arr_nonempty "arr_fil_in" "csv_fil_in"
    then
        echo "csv_fil_in produced no entries" >&2
    fi
    '''
EOM
    )

    if [[ "${nam_arr}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${nam_arr}" ]]; then
        echo_err \
            "positional argument 1, 'nam_arr', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${src_nam}" ]]; then
        echo_err \
            "positional argument 2, 'src_nam', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if ! [[ "${nam_arr}" =~ ^[a-zA-Z_][a-zA-Z0-9_]*$ ]]; then
        echo_err \
            "invalid array name '${nam_arr}'."
        return 1
    fi

    if
        ! decl="$(declare -p "${nam_arr}" 2> /dev/null)"
    then
        echo_err \
            "reconstructed array '${nam_arr}' is unset. Check input for" \
            "serialized variable '${src_nam}'."
        return 1
    elif [[ "${decl}" != declare\ -a* ]]; then
        echo_err \
            "'${nam_arr}' is not an indexed array."
        return 1
    fi

    local -n ref_arr="${nam_arr}"
    len_arr="${#ref_arr[@]}"

    if (( len_arr == 0 )); then
        echo_err \
            "reconstructed array '${nam_arr}' is empty. Check input for" \
            "serialized variable '${src_nam}'."
        return 1
    fi

    return 0
}


function check_arr_len_bcst() {
    local n_req="${1:-}"  # Required full length for per-sample arrays
    local nam_arr         # Name of array being checked
    local len_arr         # Length of current array
    local decl
    local show_help       # Help message

    show_help=$(cat << EOM
Usage
-----
  check_arr_len_bcst
    [--help] n_req arr1 [arr2 ...]

  Check that each named array has length 0, 1, or 'n_req'.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1   n_req : int
    Required full length for per-sample arrays.

  2   arr1 : str
    Name of the first array variable to check.

  3+  arr2 : str
    Name(s) of additional array variable(s) to check.

Returns
-------
  0 if every named array has length 0, 1, or 'n_req'; 1 if argument parsing fails or if any array has an invalid length.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Accept a single broadcast value for three samples.
    '''bash
    arr_scl_fct=( "1" )
    check_arr_len_bcst 3 "arr_scl_fct"
    '''

  2. Reject a two-element array for three samples.
    '''bash
    arr_scl_fct=( "1" "2" )
    if ! \\
        check_arr_len_bcst 3 "arr_scl_fct"
    then
        echo "scaling-factor vector cannot broadcast" >&2
    fi
    '''
EOM
    )

    if [[ "${n_req}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${n_req}" ]]; then
        echo_err \
            "positional argument 1, 'n_req', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ $# -lt 2 ]]; then
        echo_err \
            "at least one array name must be supplied after 'n_req'."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if ! [[ "${n_req}" =~ ^[0-9]+$ ]]; then
        echo_err \
            "positional argument 1, 'n_req', must be a non-negative integer."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    shift

    for nam_arr in "$@"; do
        if ! [[ "${nam_arr}" =~ ^[a-zA-Z_][a-zA-Z0-9_]*$ ]]; then
            echo_err \
                "invalid array name '${nam_arr}'."
            return 1
        fi

        if
            ! decl="$(declare -p "${nam_arr}" 2> /dev/null)"
        then
            echo_err \
                "array '${nam_arr}' is unset."
            return 1
        elif [[ "${decl}" != declare\ -a* ]]; then
            echo_err \
                "'${nam_arr}' is not an indexed array."
            return 1
        fi

        local -n ref_arr="${nam_arr}"

        if [[ -v "ref_arr[@]" ]]; then
            len_arr="${#ref_arr[@]}"
        else
            len_arr=0
        fi

        if (( len_arr != 0 && len_arr != 1 && len_arr != n_req )); then
            echo_err \
                "array '${nam_arr}' has length '${len_arr}', but expected 0," \
                "1, or ${n_req}."
            return 1
        fi
    done

    return 0
}


function expand_arr_bcst() {
    local n_req="${1:-}"
    local nam_arr val idx
    local show_help

    show_help=$(cat << EOM
Usage
-----
  expand_arr_bcst
    [--help] n_req arr1 [arr2 ...]

  Expand each named single-element array to 'n_req' copies of its element.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1   n_req : int
    Required full length for per-sample arrays.

  2   arr1 : str
    Name of the first array variable to expand.

  3+  arr2 : str
    Name(s) of additional array variable(s) to expand.

Returns
-------
  0 if every named array has length 0, 1, or 'n_req' and single-element arrays were expanded; 1 if argument parsing fails or if any array has an invalid length.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  - Lengths are checked with 'check_arr_len_bcst' before anything is changed.
  - Arrays of length 0 or 'n_req' are left as they are.

Examples
--------
  1. Broadcast one scaling factor to three samples.
    '''bash
    arr_scl_fct=( "2" )
    expand_arr_bcst 3 "arr_scl_fct"
    '''

  2. Reject a two-element array for three samples.
    '''bash
    arr_usr_frg=( "200" "250" )
    if ! \\
        expand_arr_bcst 3 "arr_usr_frg"
    then
        echo "fragment-length vector cannot broadcast" >&2
    fi
    '''
EOM
    )

    if [[ "${n_req}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ $# -lt 2 ]]; then
        echo_err \
            "'n_req' and at least one array name are required."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    check_arr_len_bcst "$@" || return 1
    shift

    for nam_arr in "$@"; do
        local -n ref_bcst="${nam_arr}"

        if
            [[ -v "ref_bcst[@]" ]] && (( ${#ref_bcst[@]} == 1 && n_req > 1 ))
        then
            val="${ref_bcst[0]}"

            for (( idx = 1; idx < n_req; idx++ )); do
                ref_bcst+=( "${val}" )
            done
        fi

        unset -n ref_bcst
    done
}


# Check the three options of a mask, which every driver that takes one shares.
function check_opts_mask() {
    local use_siz="${1:-}"
    local nam pth out
    local show_help

    show_help=$(cat << EOM
Usage
-----
  check_opts_mask
    [--help] use_siz [fil_out]...

  Check '--fil_mask', '--mode_mask', and '--chr_siz' before any work.

  '--mode_mask' without '--fil_mask' is refused. '--chr_siz' without it is ignored with a warning, unless the run uses it otherwise. The rows of the mask are checked where the alignment files are read.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1   use_siz : bool
    Whether the run also uses '--chr_siz' without a mask: case-insensitive Boolean-like true|t|yes|y|1 or false|f|no|n|0.

  2+  fil_out : file
    Output files of the run. None may be the mask or the chromosome sizes file.

Expected globals
----------------
  fil_mask : file
    Value of '--fil_mask', or empty.

  mode_mask : str
    Value of '--mode_mask', or empty. Under a mask, it is set to 'clip' if it is empty.

  chr_siz : file
    Value of '--chr_siz', or empty. It is emptied if it is ignored.

Returns
-------
  0 if the options can be used; 1 if one is refused or an argument is invalid.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  Accepted true-like values: true, t, yes, y, 1. Accepted false-like values: false, f, no, n, 0. Matching is case-insensitive; surrounding whitespace and empty values are invalid. Successful normalization emits 'true' or 'false'.

Examples
--------
  1. Check a mask before a run that writes one table.
    '''bash
    fil_mask=regions.bed mode_mask="" chr_siz=""
    check_opts_mask false scaling.tsv
    '''

  2. Refuse a mode without a mask.
    '''bash
    fil_mask="" mode_mask=clip chr_siz=""
    if ! \\
        check_opts_mask false
    then
        echo "a mode needs a mask" >&2
    fi
    '''
EOM
    )

    if [[ "${use_siz}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    fi

    use_siz="$(normalize_bool "${use_siz}" "use_siz")" || return 1

    if (( $# > 0 )); then shift; fi

    if [[ -z "${fil_mask}" ]]; then
        if [[ -n "${mode_mask}" ]]; then
            echo_err \
                "'--mode_mask' is for '--fil_mask'; it has no effect with no" \
                "mask."
            return 1
        fi

        if [[ -n "${chr_siz}" && "${use_siz}" == "false" ]]; then
            echo_warn \
                "'--chr_siz' has no effect without '--fil_mask' and is" \
                "ignored."
            chr_siz=""
        fi

        return 0
    fi

    mode_mask="${mode_mask:-clip}"

    if [[ "${mode_mask}" != "clip" ]]; then
        echo_err "'--mode_mask' must be 'clip': '${mode_mask}'."
        return 1
    fi

    for nam in fil_mask chr_siz; do
        pth="${!nam}"

        if [[ -z "${pth}" ]]; then continue; fi

        validate_var_file "${nam}" "${pth}" || return 1

        for out in "$@"; do
            if [[ "${out}" -ef "${pth}" ]]; then
                echo_err "output file is also the '--${nam}' file: '${pth}'."
                return 1
            fi
        done
    done
}


# Print an error message when function script is executed directly.
if [[ "${BASH_SOURCE[0]}" == "${0}" ]]; then
    err_source_only "${BASH_SOURCE[0]}"
fi
