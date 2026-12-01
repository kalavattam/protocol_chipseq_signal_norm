#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: format_outputs.sh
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


# echo_err
# echo_err_func
# echo_note
# echo_note_func
# echo_warn
# echo_warn_func
# format_print_cmd
# print_banner_pretty
# print_cmd_array
# print_cmd_pretty
# print_context_diag
# summarize_sig_depo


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
    BASH_VERSINFO[0] < 4 || ( BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 4 )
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
    _dir_src_fmt="$(
        cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd
    )"

    # shellcheck source=lib/bash/core/source_helpers.sh
    source "${_dir_src_fmt}/source_helpers.sh" || {
        echo "error($(basename "${BASH_SOURCE[0]}")):" \
            "failed to source '${_dir_src_fmt}/source_helpers.sh'." >&2

        if [[ "${BASH_SOURCE[0]}" != "${0}" ]]; then
            return 1
        else
            exit 1
        fi
    }

    source_helpers "${_dir_src_fmt}" \
        check_args check_source || {
            echo "error($(basename "${BASH_SOURCE[0]}")):" \
                "failed to source required helper dependencies." >&2

            if [[ "${BASH_SOURCE[0]}" != "${0}" ]]; then
                return 1
            else
                exit 1
            fi
        }

    unset _dir_src_fmt
}


# Print diagnostic context as prescribed by 'SHELL.DIAGNOSTIC.FORM':
# '<file>::<function>' for the function that called the 'echo_*' helper or for
# 'fun' when it is given; the run script and '>' are first when '<file>' is not
# the run script. 'dep' is the index of the caller in 'FUNCNAME', which is 2
# when an 'echo_*' helper calls this function.
function print_context_diag() {
    local dep="${1}"
    local fun="${2:-}"
    local run="${0##*/}"
    local bot=$(( ${#FUNCNAME[@]} - 1 ))
    local src=""
    local ctx

    run="${run#-}"

    if [[ -z "${fun}" ]]; then
        fun="${FUNCNAME[dep]:-}"
        src="${BASH_SOURCE[dep]:-}"

        # A script's top level ('main' in the bottom frame) and a sourced
        # file's top level ('source') are not functions.
        if [[
            "${fun}" == "source" || ( "${fun}" == "main" && dep -eq bot )
        ]]; then
            fun=""
        fi
    else
        # A named function is looked up where it was defined.
        src="$(shopt -s extdebug; declare -F "${fun}")" || src=""
        src="${src#* * }"
    fi

    if [[ -z "${src}" || "${src}" == "${0}" ]]; then
        ctx="${run}"
    else
        ctx="${run}>${src##*/}"
    fi

    if [[ -n "${fun}" ]]; then
        ctx+="::${fun}"
    fi

    echo "${ctx}"
}


# Write an error message to stderr in the caller's context.
function echo_err() {
    echo "error($(print_context_diag 2)):" \
        "$*" >&2
}


# Write an error message to stderr for function 'func', or for the caller when
# 'func' is empty.
function echo_err_func() {
    local func="${1:-}"
    shift || true
    echo "error($(print_context_diag 2 "${func}")):" \
        "$*" >&2
}


# Write a warning message to stderr in the caller's context.
function echo_warn() {
    echo "warning($(print_context_diag 2)):" \
        "$*" >&2
}


# Write a warning message to stderr for function 'func', or for the caller when
# 'func' is empty.
function echo_warn_func() {
    local func="${1:-}"
    shift || true
    echo "warning($(print_context_diag 2 "${func}")):" \
        "$*" >&2
}


# Write a note to stderr in the caller's context: information that needs no
# action.
function echo_note() {
    echo "note($(print_context_diag 2)):" \
        "$*" >&2
}


# Write a note to stderr for function 'func', or for the caller when 'func' is
# empty.
function echo_note_func() {
    local func="${1:-}"
    shift || true
    echo "note($(print_context_diag 2 "${func}")):" \
        "$*" >&2
}


# TODO: use the below wording around "Boolean-like strings" throughout the repo
# code and documentation.
function format_print_cmd() {
    local slurm="${1:-}"  # Boolean-like: Slurm 'sbatch' command or not.
    local scr="${2:-}"    # Script path for Slurm 'sbatch' command.
    local show_help       # Help message.

    show_help=$(cat << EOM
Usage
-----
  format_print_cmd
    [--help] slurm [scr]

  Format and pretty-print a single command line for display, with indentation and line breaks.

  This helper is intended to be used with function 'build_cmd' by piping its output into this function.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  slurm : bool
    Submit jobs to the Slurm scheduler. Boolean-like string:
      - true-like: treat the input as an 'sbatch' command and format sbatch flags and script arguments separately.
      - false-like: treat the input as a plain script call.

  2  scr : file
    Script path as it appears in the 'sbatch' command. Required when 'slurm=true', otherwise ignored.

Returns
-------
  Returns the exit status of the selected 'sed' or 'awk' formatter.

Notes
-----
  Runtime requirements:
    - awk (when formatting an 'sbatch' command)
    - bash >= 4.4
    - sed (when formatting a non-Slurm command)

  - This function is display-oriented only. It does not perform robust Shell parsing and should not be used to reconstruct or re-execute commands.
  - Accepted true-like values: true, t, yes, y, 1. Accepted false-like values: false, f, no, n, 0. Matching is case-insensitive; surrounding whitespace and empty values are invalid. Successful normalization emits 'true' or 'false'.
  - For non-Slurm commands, the function does the following:
    + Reads a single-line command string from stdin.
    + Breaks before each '--' and indents the resulting lines.
  - For Slurm-wrapped commands ('sbatch ... <script> ...'), the function:
    + Splits the command into three visual sections:
      - The leading 'sbatch \' line.
      - Indented sbatch flags (e.g., '--cpus-per-task', '--time', etc.).
      - The script path plus its arguments, further indented.
    + Prints a backslash at the end of each non-final line.

Examples
--------
  1. Format a plain wrapper command from one input line.
    '''bash
    printf '%s\n' 'bash bin/execute_compute_signal.sh --method norm' \\
        | format_print_cmd false
    '''

  2. Format an 'sbatch' command and separate its script arguments.
    '''bash
    printf '%s\n' \\
        'sbatch --cpus-per-task 4 bin/execute_compute_signal.sh --method norm' \\
        | format_print_cmd true bin/execute_compute_signal.sh
    '''
EOM
    )

    # Parse and check function arguments.
    if [[ "${slurm}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${slurm}" ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "positional argument 1, 'slurm', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    slurm="$(normalize_bool "${slurm}" "slurm")" || return 1

    if [[ "${slurm}" == "false" ]]; then
        # For non-Slurm commands, break before each '--' and indent.
        sed -E 's| --| \\\n    --|g'  # Only as robust as incoming command str.
    elif [[ "${slurm}" == "true" ]]; then
        # For Slurm commands, require a script path.
        if [[ -z "${scr}" ]]; then
            echo_err_func "${FUNCNAME[0]}" \
                "positional argument 2, 'scr', is missing when 'slurm' is" \
                "true-like."
            echo >&2
            echo "${show_help}" >&2
            return 1
        fi

        # Perform display-oriented formatting; this logic expects the current
        # single-line command layout emitted by 'build_cmd'.
        #
        # Only standard AWK features are used here, so plain 'awk' works
        # whether it resolves to 'gawk' (as in 'env_protocol') or to the system
        # 'awk'.
        awk \
            -v scr="${scr}" '
            BEGIN {
                indent_1 = "    "      # Set indent for sbatch flags
                indent_2 = "        "  # Set indent for script arguments
                in_scr = 0             # Set to 1 after encountering script
            }

            {
                # Split the input string into tokens based on " --".
                n = split($0, a, / --/)

                for (i = 1; i <= n; i++) {
                    token = a[i]

                    # Handle first token: strip and print "sbatch" if present.
                    if (i == 1 && token ~ /^sbatch[[:space:]]*/) {
                        sub(/^sbatch[[:space:]]*/, "", token)
                        print "sbatch \\"
                        if (length(token) > 0) {
                            print indent_1 "--" token " \\"
                        }
                        continue
                    }

                    # If token contains the script path, matched literally
                    # rather than as a regular expression, switch indentation
                    # context.
                    if (index(token, scr) > 0) {
                        print indent_1 scr " \\"
                        in_scr = 1
                        continue
                    }

                    # Print remaining tokens with appropriate indentation.
                    if (length(token) > 0) {
                        # Use script indentation after scr is printed.
                        indent = (in_scr ? indent_2 : indent_1)

                        # Add trailing backslash unless last token.
                        print indent "--" token (i == n ? "" : " \\")
                    }
                }
            }'
    fi
}


function print_banner_pretty() {
    local text=""    # Text to wrap.
    local wrap="#"   # Wrapping character.
    local pad=1      # Spaces between side markers and text.
    local cols=77    # Max text width per line; 0 means no wrapping.
    local show_help  # Help message.

    show_help=$(cat << EOM
Usage
-----
  print_banner_pretty
    [--help] --text <str> [--wrap <str>] [--pad <int>] [--cols <int>]

  Pretty-print a single-line banner around user-provided text.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  -tx, --txt, --text : str
    Text to wrap. If omitted, trailing positional arguments are joined with single spaces and used as text.

  -w, --wrp, --wrap : str
    Wrapping character; only the first character is used (default: '${wrap}').

  -pd, --pad : int
    Number of spaces between the side markers and the text on each side (default: '${pad}').

  -cw, --col, --cols : int
    Maximum text width per line before wrapping. If 0, the text is not wrapped and is printed on a single line (default: '${cols}').

Returns
-------
  Returns 0 after printing the banner; otherwise non-zero if output fails.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  - '--wrap' uses only the first character of its value.
  - For a single line, banner width is as follows: len(text) + (2 * pad) + 4 (for '##' + spaces + text + spaces + '##').

Examples
--------
  1. Print a single-line banner with the default marker and padding.
    '''bash
    print_banner_pretty --text 'Scaling factors complete'
    '''

  2. Wrap trailing text to 30 columns using a percent marker and wider padding.
    '''bash
    print_banner_pretty \\
        --wrap '%' \\
        --pad 2 \\
        --cols 30 \\
        -- \\
        Scaling factor calculation completed for every sample
    '''
EOM
    )

    # Parse and check function arguments.
    if [[ -z "${1:-}" || "${1}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    fi

    while (( $# > 0 )); do
        case "${1}" in
            -tx|--txt|--text)
                require_optarg "${1}" "${2:-}" "${FUNCNAME[0]}" || {
                    echo >&2
                    echo "${show_help}" >&2
                    return 1
                }
                text="${2}"
                shift 2
                ;;

            -w|--wrp|--wrap)
                require_optarg "${1}" "${2:-}" "${FUNCNAME[0]}" || {
                    echo >&2
                    echo "${show_help}" >&2
                    return 1
                }
                wrap="${2}"
                shift 2
                ;;

            -pd|--pad)
                require_optarg "${1}" "${2:-}" "${FUNCNAME[0]}" || {
                    echo >&2
                    echo "${show_help}" >&2
                    return 1
                }
                pad="${2}"
                shift 2
                ;;

            -cw|--col|--cols)
                require_optarg "${1}" "${2:-}" "${FUNCNAME[0]}" || {
                    echo >&2
                    echo "${show_help}" >&2
                    return 1
                }
                cols="${2}"
                shift 2
                ;;

            --)
                shift
                break
                ;;

            *)
                # Treat any leftover args as part of the text.
                if [[ -z "${text}" ]]; then
                    text="${1}"
                else
                    text+=" ${1}"
                fi
                shift
                ;;
        esac
    done

    # Require text.
    if [[ -z "${text}" ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "'--text' is required (or supply text as trailing args). For" \
            "more information, run 'print_banner_pretty -h'."
        return 1
    fi

    # Require wrap character.
    if [[ -z "${wrap}" ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "'--wrap' must not be empty."
        return 1
    fi

    # Check 'pad'.
    if ! [[ ${pad} =~ ^[0-9]+$ ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "'--pad' must be a non-negative integer, but got '${pad}'."
        return 1
    fi

    # Check 'cols' (if set).
    if ! [[ ${cols} =~ ^[0-9]+$ ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "'--cols' must be a non-negative integer, but got '${cols}'."
        return 1
    fi

    # Use only the first character of '--wrap'.
    local ch="${wrap:0:1}"
    local side="${ch}${ch}"

    # Split text into wrapped lines.
    local -a arr_lines

    if (( cols > 0 )); then
        # Word-wrapping to 'cols' characters per line (for text only).
        local -a arr_words=()
        local w

        # Basic whitespace splitting; newlines are treated as spaces.
        for w in ${text}; do
            arr_words+=( "${w}" )
        done

        local cur=""
        for w in "${arr_words[@]}"; do
            if [[ -z "${cur}" ]]; then
                cur="${w}"
            elif (( ${#cur} + 1 + ${#w} <= cols )); then
                cur+=" ${w}"
            else
                arr_lines+=( "${cur}" )
                cur="${w}"
            fi
        done
        [[ -n "${cur}" ]] && arr_lines+=( "${cur}" )
    else
        arr_lines=( "${text}" )
    fi

    # Determine maximum line length.
    local len_max=0 line
    for line in "${arr_lines[@]}"; do
        if (( ${#line} > len_max )); then
            len_max=${#line}
        fi
    done

    # Compute full banner width:
    #   2 (side) + pad + len_max + pad + 2 (side)
    local width=$(( len_max + 2 * pad + 4 ))

    # Build border line.
    local border="" i
    for (( i = 0; i < width; i++ )); do
        border+="${ch}"
    done

    # Print banner.
    echo "${border}"

    # For each line, pad out to 'len_max' so the block is rectangular.
    local spc_r pad_spc extra

    # Precompute padding spaces (pad spaces).
    pad_spc=""
    for (( i = 0; i < pad; i++ )); do pad_spc+=" "; done

    for line in "${arr_lines[@]}"; do
        local len_line=${#line}
        extra=$(( len_max - len_line ))
        spc_r=""
        for (( i = 0; i < extra; i++ )); do
            spc_r+=" "
        done
        # side + pad + text + (extra) + pad + side
        printf '%s%s%s%s%s%s\n' \
            "${side}" \
            "${pad_spc}" \
            "${line}" \
            "${spc_r}" \
            "${pad_spc}" \
            "${side}"
    done

    echo "${border}"
}


function print_cmd_array() {
    local nam_arr="${1:-}"  # Name of command array to print.
    local decl              # Output from 'declare -p' for array validation.
    local show_help         # Help message.

    show_help=$(cat << EOM
Usage
-----
  print_cmd_array
    [--help] nam_arr

  Pretty-print a command array as a Shell-escaped single-line command.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  nam_arr : str
    Name of the indexed array variable to print.

Returns
-------
  0 after printing the Shell-escaped array contents to stdout; 1 if 'nam_arr' is missing, invalid, unset, or not an indexed array.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Print an indexed command array with Shell escaping.
    '''bash
    arr_cmd=( bash bin/find_files.sh --dir_fnd tests --pattern '*.bam' )
    print_cmd_array arr_cmd
    '''

  2. Confirm that an associative array is rejected.
    '''bash
    declare -A cmd_by_mode=( [bam]='samtools view' )
    if ! print_cmd_array cmd_by_mode; then
        printf '%s\n' 'associative array rejected as expected'
    fi
    '''
EOM
    )

    if [[ "${nam_arr}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${nam_arr}" ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "positional argument 1, 'nam_arr', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if ! [[ "${nam_arr}" =~ ^[a-zA-Z_][a-zA-Z0-9_]*$ ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "invalid array name '${nam_arr}'."
        return 1
    fi

    if ! decl="$(declare -p "${nam_arr}" 2> /dev/null)"; then
        echo_err_func "${FUNCNAME[0]}" \
            "array '${nam_arr}' is unset."
        return 1
    elif [[ "${decl}" != declare\ -a* ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "'${nam_arr}' is not an indexed array."
        return 1
    fi

    local -n ref_cmd="${nam_arr}"

    if (( ${#ref_cmd[@]} == 0 )); then
        echo_err_func "${FUNCNAME[0]}" \
            "array '${nam_arr}' is empty."
        return 1
    fi

    printf '%q ' "${ref_cmd[@]}"
    printf '\n'

    return 0
}


function print_cmd_pretty() {
    local first_n=2       # Number of tokens on first line.
    local pair_flg=false  # Boolean-like: print flag token plus next token.
    local indent=""       # Extra indentation.
    local cont="    "     # Extra indentation: continuation lines.
    local show_help       # Help message.

    show_help=$(cat << EOM
Usage
-----
  print_cmd_pretty
    [--help] [--head <int>] [--pair_flg] [--indent]
    cmd arg1 arg2 ...

  Pretty-print a command in a readable, multi-line form.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  -hd, --hd, --head : int
    Number of tokens to keep on the first line (default: ${first_n}).

  -pf, --pair_flg : flag
    On continuation lines, if the first token starts with '-' or '--', print that token plus the next token on the same line.

  -it, --indnt, --indent : flag
    Use extra indentation suitable for, e.g., embedding inside a "Command:" block.

Returns
-------
  Returns 0 after printing the formatted command; otherwise 1 for invalid arguments.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Print a command using the default two tokens on its first line.
    '''bash
    print_cmd_pretty bash bin/find_files.sh tests '*.bam'
    '''

  2. Pair flag values and indent a Slurm-oriented command block.
    '''bash
    print_cmd_pretty \\
        --pair_flg \\
        --indent \\
        --head 1 \\
        sbatch \\
        bin/submit_compute_signal.sh \\
        signal \\
        norm
    '''
EOM
    )

    # Parse and check function arguments.
    if [[ -z "${1:-}" || "${1}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    fi

    while (( $# > 0 )); do
        case "${1}" in
            -hd|--hd|--head)
                require_optarg "${1}" "${2:-}" "${FUNCNAME[0]}" || {
                    echo >&2
                    echo "${show_help}" >&2
                    return 1
                }
                first_n="${2}"
                shift 2
                ;;

            -pf|--pair[_-]flg)
                pair_flg=true
                shift
                ;;

            -it|--indnt|--indent)
                indent="  "
                cont="      "
                shift
                ;;

            --)
                shift
                break
                ;;

            *)
                if [[ "${1}" == -* ]]; then
                    echo_err_func "${FUNCNAME[0]}" \
                        "unknown option/parameter passed: '${1}'."
                    echo >&2
                    echo "${show_help}" >&2
                    return 1
                fi

                # First non-option is the command.
                break
                ;;
        esac
    done

    # Check that 'first_n' is a non-negative integer.
    if ! [[ ${first_n} =~ ^[0-9]+$ ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "'first_n' ('--head <int>') must be a non-negative integer, but" \
            "got '${first_n}'."
        return 1
    elif (( first_n < 1 )); then
        # Handle 'first_n=0'.
        first_n=1
    fi

    # Handle remaining args, which are the actual command.
    local arr_cmd=( "$@" )
    local n=${#arr_cmd[@]}
    if (( n == 0 )); then
        echo_err_func "${FUNCNAME[0]}" \
            "a command must be supplied after any formatting options."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    # Clamp 'first_n' so that it never exceeds the number of tokens.
    if (( first_n > n )); then first_n=${n}; fi

    # First line: print up to 'first_n' tokens.
    local i=0
    printf '%s%q' "${indent}" "${arr_cmd[0]}"
    i=1
    while (( i < n && i < first_n )); do
        printf ' %q' "${arr_cmd[i]}"
        (( i++ ))
    done

    # Handle subsequent lines, including final line.
    if (( i < n )); then
        printf ' \\\n'

        # Handle continuation lines.
        local start_i end_i k
        while (( i < n )); do
            start_i=${i}
            end_i=${i}

            # Pair "flag and value" if requested and possible:
            #   - current token starts with '-' or '--'
            #   - there is a next token
            #   - the next token does not start with '-'
            if
                (
                    [[ ${pair_flg} == "true" ]] \
                    && [[ ${arr_cmd[start_i]} == -* ]] \
                    && (( start_i + 1 < n )) \
                    && [[ ${arr_cmd[start_i+1]} != -* ]]
                )
            then
                end_i=$(( start_i + 1 ))
            fi

            # Print tokens 'arr_cmd[start_i..end_i]'.
            printf '%s%q' "${cont}" "${arr_cmd[start_i]}"
            for (( k = start_i + 1; k <= end_i; k++ )); do
                printf ' %q' "${arr_cmd[k]}"
            done

            if (( end_i == n - 1 )); then
                # Handle last line: no trailing backslash.
                printf '\n'
            else
                printf ' \\\n'
            fi

            i=$(( end_i + 1 ))
        done
    else
        printf '\n'
    fi
}


# MAYBE: 'format_outputs.sh' may not be the best place for this function.
# MAYBE: make this function "private", i.e., '_summarize_sig_depo'.
function summarize_sig_depo() {
    local typ_sig="${1:-}"  # Type of signal computation.
    local scl_fct="${2:-}"  # Scaling factor.
    local typ_sig_lc        # Lowercase signal type for case matching.
    local mth_dep           # Deposition and adjustment message.
    local src_scl           # Scaling-factor message.
    local show_help         # Help message.

    show_help=$(cat << EOM
Usage
-----
  summarize_sig_depo
    [--help] typ_sig [scl_fct]

  Summarize resolved signal-deposition and scaling states for the signal-computation workflow.

  Prints a short human-readable summary indicating (i) which deposition family and adjustment are implied by 'typ_sig' and (ii) whether multiplicative scaling factors were supplied.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  typ_sig : str
    Type of signal computation: 'unadj', 'frag', 'norm' (alias 'nc'), 'count', or 'cpm'.

  2  scl_fct : str
    Scaling factor string. If empty, assumes no explicit '--scl_fct' was supplied.

Returns
-------
  0 after printing the summary to stdout; otherwise 1 if positional argument 1, 'typ_sig', is missing.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Summarize fractional deposition, in which each bin takes its base-pair overlap divided by fragment length and total fragments, with no scaling.
    '''bash
    summarize_sig_depo norm
    '''

  2. Summarize whole-count deposition with explicit scaling.
    '''bash
    summarize_sig_depo count 1.25
    '''
EOM
    )

    # Parse and check function arguments.
    if [[ "${typ_sig}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    elif [[ -z "${typ_sig}" ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "positional argument 1, 'typ_sig', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    # Lowercase-convert signal-type input so case matching is case-insensitive.
    typ_sig_lc="${typ_sig,,}"

    # Determine deposition and adjustment message.
    case "${typ_sig_lc}" in
        unadj)
            mth_dep="Fractional deposition; each bin takes its base-pair"
            mth_dep+=" overlap: '--method ${typ_sig}'."
            ;;

        frag)
            mth_dep="Fractional deposition; each bin takes its base-pair"
            mth_dep+=" overlap divided by fragment length:"
            mth_dep+=" '--method ${typ_sig}'."
            ;;

        norm|nc)
            mth_dep="Fractional deposition; each bin takes its base-pair"
            mth_dep+=" overlap divided by fragment length and total fragments"
            mth_dep+=" (Dickson et al., Sci Rep 2023): '--method ${typ_sig}'."
            ;;

        count)
            mth_dep="Whole-count deposition; one count per touched bin:"
            mth_dep+=" '--method ${typ_sig}'."
            ;;

        cpm)
            mth_dep="Whole-count deposition; rescaled to counts per million:"
            mth_dep+=" '--method ${typ_sig}'."
            ;;

        *)
            mth_dep="Unrecognized method: '--method ${typ_sig}'."
            ;;
    esac

    # Determine scaling factor message.
    if [[ -n "${scl_fct}" ]]; then
        src_scl="Custom multiplicative scaling factor(s):"
        src_scl+=" '--scl_fct ${scl_fct}'."
    else
        src_scl="No multiplicative scaling factor(s)."
    fi

    # Print resolved argument states.
    echo "##############################################"
    echo "## Summary of signal deposition and scaling ##"
    echo "##############################################"
    echo
    echo "- Signal deposition and, if applicable, adjustment: ${mth_dep}"
    echo "- Scaling factor source: ${src_scl}"
    echo
    echo
}


# Derive the report path 'compute_signal' writes beside a track. In the CLI,
# 'resolve_report_path' spells the same rule for a bare '--report_n_frg'. A
# contract test pins them together, as a drift would send the wrappers to
# different paths.
function derive_report_path() {
    local fil_trk="${1:-}"
    local label="${2:-}"
    local base

    if [[ -z "${fil_trk}" || -z "${label}" ]]; then
        echo_err_func "${FUNCNAME[0]}" \
            "a track path and a count label are both required."
        return 1
    fi

    base="${fil_trk}"
    if [[ "${base,,}" == *.gz ]]; then base="${base:0:${#base}-3}"; fi
    base="${base%.*}"

    echo "${base}.${label}.txt"
}


# Print an error message when function script is executed directly.
if [[ "${BASH_SOURCE[0]}" == "${0}" ]]; then
    err_source_only "${BASH_SOURCE[0]}"
fi
