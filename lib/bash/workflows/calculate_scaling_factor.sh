#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: calculate_scaling_factor.sh
#
# Copyright 2025-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-4- and GPT-5-series models; most recent:
#   GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


# _get_len_idx
# _get_dep_idx
# _set_ref_arg_cram
# _detect_typ_aln
# _resolve_typ_fil
# _get_frg_stats
# _get_dep_len
# _get_status_mask
# _compute_scl_fct
# _import_shell_asgmt
# _parse_metadata
# _get_fil_out_part
# check_mask_samps
# process_samp_siq
# process_samp_spike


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

# Source required helper functions.
_dir_src_sf="$(
    cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd
)"

# shellcheck source=lib/bash/core/source_helpers.sh
source "${_dir_src_sf}/../core/source_helpers.sh" || {
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "failed to source '${_dir_src_sf}/../core/source_helpers.sh'." >&2

    if [[ "${BASH_SOURCE[0]}" != "${0}" ]]; then
        return 1
    else
        exit 1
    fi
}

source_helpers "${_dir_src_sf}/.." \
    check_args check_inputs check_source format_outputs run_python || {
        echo "error($(basename "${BASH_SOURCE[0]}")):" \
            "failed to source required helper dependencies." >&2

        if [[ "${BASH_SOURCE[0]}" != "${0}" ]]; then
            return 1
        else
            exit 1
        fi
    }

unset _dir_src_sf


function _get_len_idx() {
    local key="${1:-}"
    local idx="${2:-}"
    local val=""
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _get_len_idx
    [--help] key idx

  Return the per-sample fragment-length override for a given key and sample index.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  key : str
    Key for which to retrieve the override; must be 'mip' or 'min'.

  2  idx : int
    Zero-based sample index.

Returns
-------
  Prints the matching override value if present and valid.

  If no usable override is available for the requested key/index combination, prints an empty line and returns 0.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Select the fourth main-IP fragment-length override.
    '''bash
    arr_len_mip=( 150 160 170 180 )
    _get_len_idx mip 3
    '''

  2. Confirm that an unsupported override key is rejected.
    '''bash
    if ! _get_len_idx unknown 0; then
        printf '%s\n' 'unsupported key rejected as expected'
    fi
    '''
EOM
    )

    if [[ "${key}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${key}" ]]; then
        echo_err \
            "positional argument 1, 'key', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${idx}" ]]; then
        echo_err \
            "positional argument 2, 'idx', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if ! [[ "${idx}" =~ ^[0-9]+$ ]]; then
        echo_err \
            "positional argument 2, 'idx', must be a non-negative integer:" \
            "'${idx}'."
        return 1
    fi

    case "${key}" in
        mip) val="${arr_len_mip[idx]:-}" ;;
        min) val="${arr_len_min[idx]:-}" ;;
        *)
            echo_err \
                "positional argument 1, 'key', is '${key}' but must be" \
                "'mip' or 'min'."
            echo >&2
            echo "${show_help}" >&2
            return 1
            ;;
    esac

    if [[ "${val}" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
        echo "${val}"
        return 0
    fi

    echo
}


function _get_dep_idx() {
    local key="${1:-}"
    local idx="${2:-}"
    local val=""
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _get_dep_idx
    [--help] key idx

  Return the per-sample alignment-depth override for a given key and sample index.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  key : str
    Key for which to retrieve the override; must be 'mip', 'min', 'sip', or 'sin'.

  2  idx : int
    Zero-based sample index.

Returns
-------
  Prints the matching override value if present and valid.

  If no usable override is available for the requested key/index combination, prints an empty line and returns 0.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Select the third spike-input depth override.
    '''bash
    arr_dep_sin=( 120000 135000 142000 )
    _get_dep_idx sin 2
    '''

  2. Confirm that a nonnumeric sample index is rejected.
    '''bash
    if ! _get_dep_idx mip sample_one; then
        printf '%s\n' 'nonnumeric index rejected as expected'
    fi
    '''
EOM
    )

    if [[ "${key}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${key}" ]]; then
        echo_err \
            "positional argument 1, 'key', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${idx}" ]]; then
        echo_err \
            "positional argument 2, 'idx', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if ! [[ "${idx}" =~ ^[0-9]+$ ]]; then
        echo_err \
            "positional argument 2, 'idx', must be a non-negative integer:" \
            "'${idx}'."
        return 1
    fi

    case "${key}" in
        mip) val="${arr_dep_mip[idx]:-}" ;;
        min) val="${arr_dep_min[idx]:-}" ;;
        sip) val="${arr_dep_sip[idx]:-}" ;;
        sin) val="${arr_dep_sin[idx]:-}" ;;
        *)
            echo_err \
                "positional argument 1, 'key', is '${key}' but must be" \
                "'mip', 'min', 'sip', or 'sin'."
            echo >&2
            echo "${show_help}" >&2
            return 1
            ;;
    esac

    if [[ "${val}" =~ ^[1-9][0-9]*$ ]]; then
        echo "${val}"
        return 0
    fi

    echo
}


# Set Samtools reference arguments for one BAM or CRAM input.
function _set_ref_arg_cram() {
    local fil_aln="${1:-}"
    local nam_ref="${2:-}"
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _set_ref_arg_cram
    [--help] fil_aln nam_ref

  Populate a named array with Samtools reference arguments for CRAM input.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  fil_aln : file
    Input BAM or CRAM alignment file.

  2  nam_ref : str
    Name of the caller-owned array to populate.

Returns
-------
  Returns 0 for non-CRAM input or after populating the named array; returns 1 if CRAM input requires 'ref_fa' and validation fails.

Notes
-----
  Runtime requirements:
    - bash >= 4.4
    - Reference FASTA and required index (when processing CRAM)

Examples
--------
  1. Leave the reference-argument array empty for BAM input.
    '''bash
    ref_args=()
    _set_ref_arg_cram sample.bam ref_args
    declare -p ref_args
    '''

  2. Confirm that CRAM input without global 'ref_fa' is rejected.
    '''bash
    unset ref_fa
    ref_args=()
    if ! _set_ref_arg_cram sample.cram ref_args; then
        printf '%s\n' 'missing CRAM reference rejected as expected'
    fi
    '''
EOM
    )

    if [[ "${fil_aln}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        return 0
    fi

    local -n ref_arr="${nam_ref}"

    ref_arr=()

    if [[ "${fil_aln,,}" != *.cram ]]; then
        return 0
    elif [[ -z "${ref_fa:-}" ]]; then
        echo_err \
            "global variable 'ref_fa' is required for CRAM input:" \
            "'${fil_aln}'."
        return 1
    fi

    validate_var_file "ref_fa" "${ref_fa}" || return 1
    # shellcheck disable=SC2034
    ref_arr=( -T "${ref_fa}" )
}


function _detect_typ_aln() {
    local fil_aln="${1:-}"
    local n="${2:-200000}"
    local flag
    local seen=false
    local -a arr_ref_arg=()
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _detect_typ_aln
    [--help] fil_aln [n]

  Detect whether a BAM or CRAM alignment file appears to contain paired-end ("pe") or single-end ("se") alignments by sampling up to 'n' FLAG values from the file.

  If any sampled alignment has bit 0x1 set, the file is treated as paired-end; otherwise it is treated as single-end.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  fil_aln : file
    Input BAM or CRAM alignment file.

  2  n : int
    Maximum number of alignments to sample (default: 200000).

Returns
-------
  Prints 'pe' or 'se'.

Notes
-----
  Runtime requirements:
    - bash >= 4.4
    - cut
    - head
    - Reference FASTA and required index (when processing CRAM)
    - samtools

Examples
--------
  1. Detect the library layout from the default BAM sample size.
    '''bash
    _detect_typ_aln sample.bam
    '''

  2. Detect a CRAM layout from at most 50000 alignments.
    '''bash
    ref_fa=reference.fa
    _detect_typ_aln sample.cram 50000
    '''
EOM
    )

    if [[ "${fil_aln}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${fil_aln}" ]]; then
        echo_err \
            "positional argument 1, 'fil_aln', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    validate_var_file "fil_aln" "${fil_aln}" || return 1

    if ! command -v samtools > /dev/null 2>&1; then
        echo_err \
            "'samtools' is not installed or not in PATH."
        return 1
    fi

    if ! [[ "${n}" =~ ^[1-9][0-9]*$ ]]; then
        echo_err \
            "positional argument 2, 'n', must be a positive integer: '${n}'."
        return 1
    fi

    _set_ref_arg_cram "${fil_aln}" arr_ref_arg || return 1

    while IFS= read -r flag; do
        [[ "${flag}" =~ ^[0-9]+$ ]] || continue
        seen=true

        if (( flag & 1 )); then echo "pe" && return 0; fi
    done < <(
        samtools view "${arr_ref_arg[@]}" "${fil_aln}" 2>/dev/null \
            | head -n "${n}" \
            | cut -f 2
    )

    if [[ "${seen}" != "true" ]]; then
        echo_err \
            "failed to read usable FLAG values from alignment file" \
            "'${fil_aln}'."
        return 1
    fi

    echo "se"
}


function _resolve_typ_fil() {
    local fil_aln="${1:-}"
    local pref="${2:-${aln_typ:-auto}}"
    local typ
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _resolve_typ_fil
    [--help] fil_aln [pref]

  Resolve the desired library end type for a BAM or CRAM file. If 'pref' is 'pe'/'paired' or 'se'/'single', that choice is returned directly. If 'pref' is 'auto' (or empty), the function calls '_detect_typ_aln' to infer the type from the alignment file.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  fil_aln : file
    Input BAM or CRAM alignment file.

  2  pref : str
    Preferred library type; must be 'pe', 'paired', 'se', 'single', 'auto', or empty (default: \${aln_typ:-auto}).

Returns
-------
  Prints 'pe' or 'se'.

Notes
-----
  Runtime requirements:
    - bash >= 4.4
    - cut (when 'pref' is 'auto' or empty)
    - head (when 'pref' is 'auto' or empty)
    - Reference FASTA and required index (when 'pref' is 'auto' or empty and processing CRAM)
    - samtools (when 'pref' is 'auto' or empty)

Examples
--------
  1. Use an explicit paired-end preference without sampling the BAM.
    '''bash
    _resolve_typ_fil sample.bam pe
    '''

  2. Auto-detect the layout of a CRAM using global 'ref_fa'.
    '''bash
    ref_fa=reference.fa
    _resolve_typ_fil sample.cram
    '''
EOM
    )

    if [[ "${fil_aln}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${fil_aln}" ]]; then
        echo_err \
            "positional argument 1, 'fil_aln', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    validate_var_file "fil_aln" "${fil_aln}" || return 1

    case "${pref}" in
        pe|paired) echo "pe" ;;
        se|single) echo "se" ;;
        auto|"")
            typ="$(_detect_typ_aln "${fil_aln}")" || {
                echo_err \
                    "failed to auto-detect library type for alignment file" \
                    "'${fil_aln}'."
                return 1
            }

            case "${typ}" in
                pe|se) echo "${typ}" ;;
                *)
                    echo_err \
                        "unexpected detected library type '${typ}' for" \
                        "alignment file" \
                        "'${fil_aln}'."
                    return 1
                    ;;
            esac
            ;;
        *)
            echo_err \
                "positional argument 2, 'pref', must be 'pe', 'paired'," \
                "'se', 'single', 'auto', or empty: '${pref}'."
            return 1
            ;;
    esac
}


# Count the fragments of one file and average their lengths in one read of it.
function _get_frg_stats() {
    local threads="${1:-}"
    local fil_aln="${2:-}"
    local aln_typ="${3:-}"
    local -a arr_ref_arg=() arr_arg_mask=()
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _get_frg_stats
    [--help] threads fil_aln aln_typ

  Count the fragments in a BAM or CRAM file and average their lengths, reading the file once.

  A fragment is an aligned single-end read, or a proper pair with a length above 0. Secondary, supplementary, and QC-fail records are left out, and duplicates are counted. A pair whose forward read starts exactly where its reverse read ends has a length of 0 and is not counted, although BWA-MEM and bwa-mem2 can call it proper.

  Under a mask, a fragment with any base outside it counts once and with its whole length, and a fragment wholly inside it is left out.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  threads : int
    Number of threads to use. More than one needs an alignment index beside the file; without it, one thread reads the file.

  2  fil_aln : file
    Input BAM or CRAM alignment file.

  3  aln_typ : {'pe', 'se'}
    Alignment layout type for input alignment files: 'pe' or 'se'.

Expected globals
----------------
  ref_fa : file
    Reference FASTA; needed only for CRAM input.

  fil_mask : file
    Regions to exclude; empty or unset for none.

  mode_mask : str
    How the mask is applied; used only with 'fil_mask'.

  chr_siz : file
    Optional chromosome sizes file for a mask of more than one species; used only with 'fil_mask'.

Returns
-------
  Prints the number of fragments and their mean length, separated by a tab. Without fragments, the mean length is 'NA'. Under a mask that has rows, the digest and the mode of the mask follow, each after a tab.

Notes
-----
  Runtime requirements:
    - bash >= 4.4
    - python >= 3.11
    - Reference FASTA and required index (when processing CRAM)

  - The mean length of single-end reads is that of their aligned bases, not of the fragments they come from.

Examples
--------
  1. Count the fragments of a paired-end BAM file with eight threads.
    '''bash
    _get_frg_stats 8 sample.bam pe
    '''

  2. Count the reads of a single-end CRAM file using its reference FASTA.
    '''bash
    ref_fa=reference.fa
    _get_frg_stats 4 sample.cram se
    '''
EOM
    )

    if [[ "${threads}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${threads}" ]]; then
        echo_err \
            "positional argument 1, 'threads', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${fil_aln}" ]]; then
        echo_err \
            "positional argument 2, 'fil_aln', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if ! [[ "${threads}" =~ ^[1-9][0-9]*$ ]]; then
        echo_err \
            "positional argument 1, 'threads', must be a positive integer:" \
            "'${threads}'."
        return 1
    fi

    validate_var_file "fil_aln" "${fil_aln}" || return 1

    case "${aln_typ}" in
        pe|se) : ;;
        *)
            echo_err \
                "positional argument 3, 'aln_typ', must be 'pe' or 'se':" \
                "'${aln_typ}'."
            return 1
            ;;
    esac

    _set_ref_arg_cram "${fil_aln}" arr_ref_arg || return 1

    if [[ -n "${fil_mask:-}" ]]; then
        arr_arg_mask=( "${fil_mask}" "${mode_mask}" "${chr_siz:-}" )
    fi

    # The module that counts fragments has no console command. It takes the
    # reference FASTA without the option that Samtools needs before it.
    PY_INVOKE=module \
    run_py src/protocol_chipseq_signal_norm/utilities/utils_frg.py \
        "${fil_aln}" "${aln_typ}" "${threads}" "${arr_ref_arg[1]:-}" \
        "${arr_arg_mask[@]}" || {
        echo_err \
            "failed while counting fragments in '${fil_aln}' with type" \
            "'${aln_typ}'."
        return 1
    }
}


# Derive the depth and fragment length of one file that are not given.
function _get_dep_len() {
    local fil_aln="${1:-}"
    local dep="${2:-}"
    local len="${3:-}"
    local typ=""
    local stats num avg sta=""
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _get_dep_len
    [--help] fil_aln [dep] [len]

  Print the depth and the mean fragment length of one alignment file, deriving from it only what is not given.

  The file is counted at most once for both values, and is not read if both are given. The length of a single-end library is not in its alignments, so it is taken from 'len_def'.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  fil_aln : file
    Input BAM or CRAM alignment file.

  2  dep : int
    Depth to keep; empty derives it.

  3  len : float
    Fragment length to keep, or 'NA' if none is needed; empty derives it.

Expected globals
----------------
  threads : int
    Number of threads to use.

  aln_typ : str
    Alignment-type override; empty or 'auto' detects the layout from the file.

  len_def : float
    Fragment length of a single-end library; needed only to derive it.

  ref_fa : file
    Reference FASTA; needed only for CRAM input.

  fil_mask : file
    Regions to exclude; empty or unset for none.

  mode_mask : str
    How the mask is applied; used only with 'fil_mask'.

  chr_siz : file
    Optional chromosome sizes file for a mask of more than one species; used only with 'fil_mask'.

Returns
-------
  Prints the depth, the fragment length, and the layout, separated by tabs. The layout is empty if both values are given. If the file was counted under a mask that has rows, the digest and the mode of the mask follow.

Notes
-----
  Runtime requirements:
    - bash >= 4.4
    - cut (when auto-detecting alignment layout)
    - head (when auto-detecting alignment layout)
    - python >= 3.11 (when deriving a value from the file)
    - Reference FASTA and required index (when processing CRAM)
    - samtools (when auto-detecting alignment layout)

Examples
--------
  1. Derive both values of a paired-end BAM file.
    '''bash
    threads=8 aln_typ=pe
    _get_dep_len sample.bam
    '''

  2. Derive only the depth.
    '''bash
    threads=8 aln_typ=auto
    _get_dep_len sample.bam "" NA
    '''
EOM
    )

    if [[ "${fil_aln}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${fil_aln}" ]]; then
        echo_err \
            "positional argument 1, 'fil_aln', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if [[ -n "${dep}" && -n "${len}" ]]; then
        printf '%s\t%s\t\n' "${dep}" "${len}"
        return 0
    fi

    typ="$(_resolve_typ_fil "${fil_aln}")" || {
        echo_err \
            "failed while resolving the layout of '${fil_aln}'."
        return 1
    }

    if [[ -z "${len}" && "${typ}" == "se" ]]; then
        if [[ -z "${len_def:-}" ]]; then
            echo_err \
                "'${fil_aln}' is single-end, so its fragment length cannot be" \
                "derived from it. Set global variable 'len_def'."
            return 1
        elif ! [[ "${len_def}" =~ ^[1-9][0-9]*([.][0-9]+)?$ ]]; then
            echo_err \
                "global variable 'len_def' must be a positive number:" \
                "'${len_def}'."
            return 1
        fi

        len="${len_def}"
    fi

    if [[ -z "${dep}" || -z "${len}" ]]; then
        stats="$(_get_frg_stats "${threads}" "${fil_aln}" "${typ}")" || return 1

        IFS=$'\t' read -r num avg sta <<< "${stats}"
        dep="${dep:-${num}}"
        len="${len:-${avg}}"
    fi

    # Only a derived length reaches here as 'NA' with a layout of 'pe'; a
    # caller that needs no length passes 'NA' itself.
    if [[ -z "${3:-}" && "${len}" == "NA" ]]; then
        echo_err \
            "'${fil_aln}' holds no paired-end fragments, so it has no mean" \
            "fragment length."
        return 1
    fi

    if [[ -n "${sta}" ]]; then sta=$'\t'"${sta}"; fi

    printf '%s\t%s\t%s%s\n' "${dep}" "${len}" "${typ}" "${sta}"
}


# Reduce the mask that each file of a row was counted under to one.
function _get_status_mask() {
    local sta
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _get_status_mask
    [--help] status...

  Print the digest and the mode that the files of one row share, and fail if they differ, as they do if the mask is replaced during the run.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1+  status : str
    Digest and mode of one file, separated by a tab, or empty if no mask was applied to it.

Returns
-------
  Prints the shared digest and mode, or an empty line without a mask. Returns 1 if the files do not share them.

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Reduce two files that were counted without a mask.
    '''bash
    _get_status_mask "" ""
    '''

  2. Reject a masked file beside an unmasked one.
    '''bash
    if ! \\
        _get_status_mask \$'0a1b\\tclip' ""
    then
        echo "one row, two masks" >&2
    fi
    '''
EOM
    )

    if [[ "${1:-}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif (( $# == 0 )); then
        echo_err "at least one status is required."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    for sta in "$@"; do
        if [[ "${sta}" != "${1}" ]]; then
            echo_err \
                "the files of one sample were not counted under the same" \
                "mask. Was '${fil_mask:-}' replaced during the run?"
            return 1
        fi
    done

    printf '%s\n' "${1}"
}


function _compute_scl_fct() {
    local mode="${1:-}"     # Coefficient family: "siq" or "spike".
    local scr_siq="${2:-}"  # Entry point for siQ-ChIP scaling factor.
    local scr_spk="${3:-}"  # Entry point for spike-in scaling factor.
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _compute_scl_fct
    [--help] mode scr_siq scr_spk [args...]

  Compute a scaling coefficient by dispatching to the appropriate Python entry point.

  If 'mode' is 'siq', the function runs 'scr_siq'. If 'mode' is 'spike', the function runs 'scr_spk'. Any additional arguments are passed through unchanged to the selected Python script.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  mode : {'siq', 'spike'}
    Coefficient family; must be 'siq' or 'spike'.

  2  scr_siq : structured string
    Python entry point for siQ-ChIP coefficient calculation.

  3  scr_spk : structured string
    Python entry point for spike-in coefficient calculation.

  4+ args : structured string
    Additional arguments passed to the selected Python entry point.

Returns
-------
  Prints the output produced by the selected Python script.

Notes
-----
  Runtime requirements:
    - bash >= 4.4
    - python >= 3.11

  - In console mode, 'scr_siq' and 'scr_spk' are installed command names.
  - In module mode, they identify CLIs in the bundled package source tree.

Examples
--------
  1. Dispatch an equation-6 calculation to the siQ-ChIP entry point.
    '''bash
    _compute_scl_fct \\
        siq \\
        calculate_scaling_factor_siqchip \\
        calculate_scaling_factor_spike \\
        --eqn 6 \\
        --mass_ip 5 --mass_in 25 --vol_all 50 --vol_in 10 \\
        --dep_ip 120000 --dep_in 110000 --len_ip 160 --len_in 150
    '''

  2. Dispatch a fractional-coefficient calculation to the spike-in entry point.
    '''bash
    _compute_scl_fct \\
        spike \\
        calculate_scaling_factor_siqchip \\
        calculate_scaling_factor_spike \\
        --coef fractional \\
        --main_ip 120000 --spike_ip 30000 \\
        --main_in 110000 --spike_in 25000
    '''
EOM
    )

    if [[ "${mode}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${mode}" ]]; then
        echo_err \
            "positional argument 1, 'mode', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${scr_siq}" ]]; then
        echo_err \
            "positional argument 2, 'scr_siq', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${scr_spk}" ]]; then
        echo_err \
            "positional argument 3, 'scr_spk', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    shift 3
    local arr_param=( "$@" )

    case "${mode}" in
        siq)   run_py "${scr_siq}" "${arr_param[@]}" ;;
        spike) run_py "${scr_spk}" "${arr_param[@]}" ;;
        *)
            echo_err \
                "positional argument 1, 'mode', is '${mode}' but must be" \
                "either 'siq' or 'spike'."
            return 1
            ;;
    esac
}


function _import_shell_asgmt() {
    local func="${1:-}"
    local nam_ref="${2:-}"
    shift 2

    local -A map_allowed=()
    local line nam rhs stmt
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _import_shell_asgmt
    [--help] func nam_ref allowed_name [allowed_name ...]

  Import validated Shell assignments from an array of Python-emitted lines.

  Each non-empty input line must have the form:

      export name=value

  Only variable names explicitly listed in the allowed-name argument list are accepted.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  func : str
    Calling-function name for error reporting.

  2  nam_ref : str
    Name of array variable containing Shell-assignment lines.

  3+ allowed_name : str
    One or more allowed variable names.

Returns
-------
  Assigns validated values into the current shell and returns 0 on success.

Notes
-----
  Runtime requirements:
    bash >= 4.4

  - This helper is intentionally restrictive.
  - It rejects unexpected variable names and selected unsafe Shell constructs.

Examples
--------
  1. Import two explicitly allowed metadata assignments.
    '''bash
    arr_shell=( 'export mass_ip=5' 'export mass_in=25' )
    _import_shell_asgmt _parse_metadata arr_shell mass_ip mass_in
    '''

  2. Confirm that an unexpected assignment name is rejected.
    '''bash
    arr_shell=( 'export unexpected=5' )
    if ! _import_shell_asgmt _parse_metadata arr_shell mass_ip; then
        printf '%s\n' 'unexpected assignment rejected as expected'
    fi
    '''
EOM
    )

    if [[ "${func}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${func}" ]]; then
        echo_err \
            "positional argument 1, 'func', is missing."
        return 1
    elif [[ -z "${nam_ref}" ]]; then
        echo_err \
            "positional argument 2, 'nam_ref', is missing."
        return 1
    elif [[ ! "${nam_ref}" =~ ^[A-Za-z_][A-Za-z0-9_]*$ ]]; then
        echo_err \
            "positional argument 2, 'nam_ref', is not a valid Shell" \
            "identifier: '${nam_ref}'."
        return 1
    elif [[ "$#" -eq 0 ]]; then
        echo_err \
            "at least one allowed variable name must be supplied."
        return 1
    fi

    local -n ref_line="${nam_ref}"

    for nam in "$@"; do
        if [[ ! "${nam}" =~ ^[A-Za-z_][A-Za-z0-9_]*$ ]]; then
            echo_err \
                "allowed variable name is not a valid Shell identifier:" \
                "'${nam}'."
            return 1
        fi
        map_allowed["${nam}"]=1
    done

    for line in "${ref_line[@]}"; do
        [[ -z "${line}" ]] && continue

        if [[
            ! "${line}" =~ ^export[[:space:]]+([A-Za-z_][A-Za-z0-9_]*)=(.*)$
        ]]; then
            echo_err_func "${func}" \
                "metadata parser emitted unsupported Shell assignment:" \
                "'${line}'."
            return 1
        fi

        nam="${BASH_REMATCH[1]}"
        rhs="${BASH_REMATCH[2]}"

        if [[ -z "${map_allowed[${nam}]+x}" ]]; then
            echo_err_func "${func}" \
                "metadata parser attempted to assign unexpected variable" \
                "'${nam}'."
            return 1
        fi

        # shellcheck disable=SC2016
        if [[
            "${rhs}" == *'$('*
                || "${rhs}" == *'`'*
                || "${rhs}" == *';'*
        ]]; then
            echo_err_func "${func}" \
                "metadata parser emitted unsafe Shell value for variable" \
                "'${nam}': '${rhs}'."
            return 1
        fi

        stmt="${nam}=${rhs}"

        if
            ! eval "${stmt}"
        then
            echo_err_func "${func}" \
                "failed to import parsed metadata assignment for variable" \
                "'${nam}'."
            return 1
        fi
    done
}


function _parse_metadata() {
    local scr_met="${1:-}"  # Python entry point for parsing metadata.
    local fil_aln="${2:-}"  # Alignment file to process.
    local tbl_met="${3:-}"  # siQ-ChIP metadata table.
    local cfg_met="${4:-}"  # YAML configuration for metadata parsing.
    local -a arr_shell      # Python-emitted Shell assignment lines.
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _parse_metadata
    [--help] scr_met fil_aln tbl_met cfg_met

  Use the siQ-ChIP metadata Python parser to extract metadata values for an alignment file and assign them in the current shell.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  scr_met : structured string
    Python entry point for parsing siQ-ChIP metadata.

  2  fil_aln : file
    Input BAM or CRAM alignment file for which metadata should be retrieved.

  3  tbl_met : file
    siQ-ChIP metadata table.

  4  cfg_met : file
    YAML configuration file for metadata parsing.

Returns
-------
  Assigns parsed metadata variables in the current shell's environment from validated 'export key=value' lines emitted by the Python helper.

Notes
-----
  Runtime requirements:
    - bash >= 4.4
    - python >= 3.11

Examples
--------
  1. Import metadata for one BAM through the configured table schema.
    '''bash
    _parse_metadata \\
        parse_metadata_siqchip \\
        sample.bam \\
        metadata.tsv \\
        metadata.yaml
    '''

  2. Confirm that omitting the metadata configuration is rejected.
    '''bash
    if ! _parse_metadata \
        parse_metadata_siqchip sample.bam metadata.tsv
    then
        printf '%s\n' 'missing configuration rejected as expected'
    fi
    '''
EOM
    )

    if [[ "${scr_met}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${scr_met}" ]]; then
        echo_err \
            "positional argument 1, 'scr_met', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${fil_aln}" ]]; then
        echo_err \
            "positional argument 2, 'fil_aln', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${tbl_met}" ]]; then
        echo_err \
            "positional argument 3, 'tbl_met', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    elif [[ -z "${cfg_met}" ]]; then
        echo_err \
            "positional argument 4, 'cfg_met', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    validate_var_file "fil_aln" "${fil_aln}" || return 1
    validate_var_file "tbl_met" "${tbl_met}" || return 1
    validate_var_file "cfg_met" "${cfg_met}" || return 1

    # shellcheck disable=SC2034
    if
        ! mapfile -t arr_shell < <(
            run_py "${scr_met}" \
                --verbose \
                --alignment "${fil_aln}" \
                --tbl_met "${tbl_met}" \
                --cfg "${cfg_met}" \
                --shell
        )
    then
        echo_err \
            "failed to use script '${scr_met}' with configuration" \
            "'${cfg_met}' to parse siQ-ChIP metadata in '${tbl_met}' for" \
            "file '${fil_aln}'."
        return 1
    fi

    _import_shell_asgmt \
        "${FUNCNAME[0]}" \
        arr_shell \
        vol_in vol_all mass_in mass_ip \
        conc_in conc_ip len_in len_ip lib_vol_in lib_vol_ip dep_in dep_ip \
        || return 1
}


function _get_fil_out_part() {
    local fil_out="${1:-}"
    local idx="${2:-}"
    local idx_pad
    local show_help

    show_help=$(cat << EOM
Usage
-----
  _get_fil_out_part
    [--help] fil_out idx

  Construct the per-sample part-file path derived from a base output-table path.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  fil_out : file
    Output file path. Base output-table path.

  2  idx : int
    Zero-based, zero-padded sample index.

Returns
-------
  Prints a path of the form:

      <fil_out>.part.<idx>

Notes
-----
  Runtime requirements:
    bash >= 4.4

Examples
--------
  1. Derive the first zero-padded part-file name.
    '''bash
    _get_fil_out_part results.tsv 0
    '''

  2. Confirm that a nonnumeric part index is rejected.
    '''bash
    if ! _get_fil_out_part results.tsv sample_one; then
        printf '%s\n' 'nonnumeric index rejected as expected'
    fi
    '''
EOM
    )

    if [[ "${fil_out}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${fil_out}" ]]; then
        echo_err \
            "positional argument 1, 'fil_out', is missing."
        return 1
    elif [[ -z "${idx}" ]]; then
        echo_err \
            "positional argument 2, 'idx', is missing."
        return 1
    elif [[ ! "${idx}" =~ ^[0-9]+$ ]]; then
        echo_err \
            "positional argument 2, 'idx', must be a non-negative integer:" \
            "'${idx}'."
        return 1
    fi

    printf -v idx_pad '%06d' "${idx}"
    printf '%s.part.%s\n' "${fil_out}" "${idx_pad}"
}


# Check that the mask fits the files of the given samples, before any count.
# shellcheck disable=SC2154
function check_mask_samps() {
    local idx nam
    local -a arr_fil=()
    local show_help

    show_help=$(cat << EOM
Usage
-----
  check_mask_samps
    [--help] idx...

  Check that the mask fits every alignment file of the given samples.

  Only the headers of the files are read, so that a mask which does not fit is refused before the first file is counted. Without a mask, nothing is read.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1+  idx : int
    Zero-based sample index.

Expected globals
----------------
  arr_mip, arr_min : array
    Main-IP and main-input alignment files, respectively.

  arr_sip, arr_sin : array
    Spike-IP and spike-input alignment files, respectively; unset or empty without a spike-in.

  ref_fa : file
    Reference FASTA; needed only for CRAM input.

  fil_mask : file
    Regions to exclude; empty or unset for none.

  mode_mask : str
    How the mask is applied; used only with 'fil_mask'.

  chr_siz : file
    Optional chromosome sizes file for a mask of more than one species; used only with 'fil_mask'.

Returns
-------
  0 without a mask or if it fits; 1 otherwise.

Notes
-----
  Runtime requirements:
    - bash >= 4.4
    - python >= 3.11 (when a mask is given)

Examples
--------
  1. Check the files of the first two samples.
    '''bash
    fil_mask=regions.bed mode_mask=clip
    arr_mip=( IP_1.sc.bam IP_2.sc.bam )
    arr_min=( in_1.sc.bam in_2.sc.bam )
    check_mask_samps 0 1
    '''

  2. Do nothing without a mask.
    '''bash
    fil_mask=""
    check_mask_samps 0
    '''
EOM
    )

    if [[ "${1:-}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif (( $# == 0 )); then
        echo_err "positional argument 1, 'idx', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if [[ -z "${fil_mask:-}" ]]; then return 0; fi

    for idx in "$@"; do
        for nam in arr_mip arr_min arr_sip arr_sin; do
            local -n ref_fil="${nam}"

            if [[ -n "${ref_fil[idx]:-}" ]]; then
                arr_fil+=( "${ref_fil[idx]}" )
            fi

            unset -n ref_fil
        done
    done

    PY_INVOKE=module \
    run_py src/protocol_chipseq_signal_norm/utilities/utils_frg.py \
        --check_mask \
        "${ref_fa:-}" "${fil_mask}" "${mode_mask}" "${chr_siz:-}" \
        "${arr_fil[@]}" || {
        echo_err "'--fil_mask' cannot be used for this run: '${fil_mask}'."
        return 1
    }
}


# Compute siQ-ChIP alpha scaling factor and related values for a sample.
#
# Workflow function that processes a sample using global variables; extracts
# siQ-ChIP metadata from a TSV table, computes alignment counts, and computes
# average fragment lengths.
# shellcheck disable=SC2154
function process_samp_siq() {
    local idx="${1:-}"  # Array sample index

    # Declare local variables.
    local fil_ip fil_in siq mass_ip mass_in vol_all vol_in
    local lib_vol_ip lib_vol_in
    local typ_ip typ_in dep_ip dep_in len_ip len_in v
    local dep_ip_met dep_in_met len_ip_met len_in_met
    local sta sta_ip sta_in len_sup=""
    # local fmt_str  # Reserved in case formatted output generation is revived.
    local vals fil_out_part
    local -a arr_fields arr_arg_siq
    local show_help

    show_help=$(cat << EOM
Usage
-----
  process_samp_siq
    [--help] idx

  Processes a single sample (array index 'idx') to compute the siQ-ChIP alpha scaling factor and related QC values.

  For the IP/input alignment-file pair at 'idx', this function
    - parses siQ-ChIP metadata,
    - detects PE/SE for each alignment file,
    - counts fragments,
    - computes average fragment lengths (PE only; SE uses a provided default),
    - writes a per-sample tab-separated results row.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  idx : int
    Zero-based array index into arr_mip/arr_min.

Expected globals
----------------
  arr_mip, arr_min : array
    Sample alignment-file arrays for IP and input, respectively.

  scr_met, scr_siq, scr_spk : structured string
    Metadata-parser, siQ-ChIP, and spike-in Python entry points, respectively.

  cfg_met, tbl_met, ref_fa, fil_out : file
    Metadata-configuration, metadata-table, reference-FASTA, and output-table paths, respectively.

  eqn, aln_typ : str
    siQ-ChIP equation and optional alignment-type override, respectively.

  threads, len_def, dp, idx_out : int
    Thread count, default fragment length, significant digits kept (empty for full), and optional output-part index, respectively.

  debug : bool
    If 'true', prints 'debug_var' lines.

  fil_mask : file
    Regions to exclude; empty or unset for none.

  mode_mask : str
    How the mask is applied; used only with 'fil_mask'.

  chr_siz : file
    Optional chromosome sizes file for a mask of more than one species; used only with 'fil_mask'.

Returns
-------
  Returns 0 after writing the sample row; otherwise 1.

Output
------
  Prints these row fields in order:
    fil_ip, fil_in, siq, eqn, mass_ip, mass_in, vol_all, vol_in, dep_ip, dep_in, len_ip, len_in

    If metadata supplies a library-volume correction, appends lib_vol_ip and lib_vol_in.

    Under a mask that has rows, appends lib_vol_ip and lib_vol_in always, with 'NA' for a missing value, and then mask_sha256 and mode.

Notes
-----
  Runtime requirements:
    - A compatible Conda environment providing the listed tools
    - bash >= 4.4
    - cut (when auto-detecting alignment layout)
    - dirname
    - head (when auto-detecting alignment layout)
    - python >= 3.11
    - Reference FASTA and required index (when processing CRAM)
    - samtools (when auto-detecting alignment layout)

  - For single-end libraries, TLEN is not meaningful; this function requires 'len_def' to supply a fixed fragment length.
  - End-type detection is per-file in case of mixed inputs and only for a file whose count or length must be derived.
  - Individual alignment files are expected to be a single input type: either entirely PE or entirely SE.
  - Under a mask, every count comes from the alignment files, and a count that is given is refused.

Examples
--------
  1. Process the first fixture-backed siQ-ChIP IP/input pair after initializing wrapper globals.
    '''bash
    fix=tests/fixtures/calculate_scaling_factor
    arr_mip=( "\${fix}/bam/pe/IP_WT_G1_Hho1_6336.sc.bam" )
    arr_min=( "\${fix}/bam/pe/in_WT_G1_Hho1_6336.sc.bam" )
    arr_len_mip=()
    arr_len_min=()
    arr_dep_mip=()
    arr_dep_min=()
    scr_met=parse_metadata_siqchip
    cfg_met="\${fix}/config/parse_metadata_siqchip_field_to_column.yml"
    tbl_met="\${fix}/metadata/measurements_siqchip.tsv"
    ref_fa="\${fix}/reference/tiny.fa"
    scr_siq=calculate_scaling_factor_siqchip
    scr_spk=calculate_scaling_factor_spike
    fil_out="\${TMPDIR:-/tmp}/scaling.siq.tsv"
    eqn=6 aln_typ=pe threads=1 len_def=150 dp=12 idx_out=0 debug=false
    process_samp_siq 0
    '''

  2. Confirm that a nonnumeric sample index is rejected before processing.
    '''bash
    if ! process_samp_siq sample_one; then
        printf '%s\n' 'nonnumeric index rejected as expected'
    fi
    '''
EOM
    )

    if [[ "${idx}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${idx}" ]]; then
        echo_err \
            "positional argument 1, 'idx', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if ! [[ "${idx}" =~ ^[0-9]+$ ]]; then
        echo_err \
            "positional argument 1, 'idx', must be a non-negative integer:" \
            "'${idx}'."
        return 1
    fi

    # Assign alignment files based on sample index.
    fil_ip="${arr_mip[idx]}"
    fil_in="${arr_min[idx]}"

    # Check that alignment files exist.
    validate_var_file "fil_ip" "${fil_ip}" "${idx}" || return 1
    validate_var_file "fil_in" "${fil_in}" "${idx}" || return 1

    if [[ "${debug}" == "true" ]]; then
        debug_var "idx=${idx}" "fil_ip=${fil_ip}" "fil_in=${fil_in}"
    fi

    # Parse siQ-ChIP metadata, assigning global variables.
    _parse_metadata \
        "${scr_met}" "${fil_ip}" "${tbl_met}" "${cfg_met}" || {
            echo_err \
                "failed while running '_parse_metadata' for IP alignment" \
                "file '${fil_ip}'."
            return 1
        }

    dep_ip_met="${dep_ip:-}"
    dep_in_met="${dep_in:-}"
    len_ip_met="${len_ip:-}"
    len_in_met="${len_in:-}"
    lib_vol_ip="${lib_vol_ip:-NA}"
    lib_vol_in="${lib_vol_in:-NA}"

    # Take each value from its override, then from the metadata, where 'NA'
    # stands for none.
    dep_ip="$(_get_dep_idx mip "${idx}")"
    len_ip="$(_get_len_idx mip "${idx}")"
    dep_ip="${dep_ip:-${dep_ip_met#NA}}"
    len_ip="${len_ip:-${len_ip_met#NA}}"

    dep_in="$(_get_dep_idx min "${idx}")"
    len_in="$(_get_len_idx min "${idx}")"
    dep_in="${dep_in:-${dep_in_met#NA}}"
    len_in="${len_in:-${len_in_met#NA}}"

    if [[ -n "${fil_mask:-}" && -n "${dep_ip}${dep_in}" ]]; then
        echo_err \
            "with '--fil_mask', every depth is counted from the alignment" \
            "files, so none may be given on the command line or in the" \
            "metadata table: '${dep_ip:-NA}' for '${fil_ip}' and" \
            "'${dep_in:-NA}' for '${fil_in}'."
        return 1
    fi

    if [[ -n "${len_ip}${len_in}" ]]; then len_sup=true; fi

    # '_get_dep_len' derives what neither gives, and detects the layout per
    # file in case the two differ.
    vals="$(_get_dep_len "${fil_ip}" "${dep_ip}" "${len_ip}")" || {
        echo_err \
            "failed while deriving the depth or fragment length of IP file" \
            "'${fil_ip}'."
        return 1
    }
    IFS=$'\t' read -r dep_ip len_ip typ_ip sta_ip <<< "${vals}"

    vals="$(_get_dep_len "${fil_in}" "${dep_in}" "${len_in}")" || {
        echo_err \
            "failed while deriving the depth or fragment length of input file" \
            "'${fil_in}'."
        return 1
    }
    IFS=$'\t' read -r dep_in len_in typ_in sta_in <<< "${vals}"

    sta="$(_get_status_mask "${sta_ip}" "${sta_in}")" || return 1

    if [[
        -n "${sta}"
            && ( -n "${len_sup}" || "${typ_ip}" == "se" || "${typ_in}" == "se" )
    ]]; then
        echo_note \
            "'--fil_mask' does not change a fragment length that is given on" \
            "the command line or in the metadata table. Such a length" \
            "describes all the DNA of '${fil_ip}' and '${fil_in}', masked" \
            "regions included, and so do the masses and volumes."
    fi

    if [[ "${debug}" == "true" ]]; then
        debug_var \
            "eqn=${eqn}"         "dp=${dp:-UNSET}" \
            "mass_ip=${mass_ip}" "mass_in=${mass_in}" \
            "vol_all=${vol_all}" "vol_in=${vol_in}" \
            "typ_ip=${typ_ip}"   "typ_in=${typ_in}" \
            "dep_ip=${dep_ip}"   "dep_in=${dep_in}" \
            "len_ip=${len_ip}"   "len_in=${len_in}" \
            "lib_vol_ip=${lib_vol_ip}" "lib_vol_in=${lib_vol_in}"
    fi

    # Compute siQ-ChIP alpha scaling factor.
    arr_arg_siq=(
        --eqn     "${eqn}"
        --mass_ip "${mass_ip}" --mass_in "${mass_in}"
        --vol_all "${vol_all}" --vol_in  "${vol_in}"
        --len_ip  "${len_ip}"  --len_in  "${len_in}"
    )

    # Depths enter only equations '5' and '6'; the row still reports them.
    if [[ "${eqn}" == "5" || "${eqn}" == "6" ]]; then
        arr_arg_siq+=( --dep_ip "${dep_ip}" --dep_in "${dep_in}" )
    fi

    if [[ "${lib_vol_ip}" != "NA" && "${lib_vol_in}" != "NA" ]]; then
        arr_arg_siq+=(
            --lib_vol_ip "${lib_vol_ip}"
            --lib_vol_in "${lib_vol_in}"
        )
    fi

    if [[ -n "${dp:-}" ]]; then arr_arg_siq+=( --dp "${dp}" ); fi

    siq=$(
        _compute_scl_fct \
            "siq" "${scr_siq}" "${scr_spk}" \
            "${arr_arg_siq[@]}"
    ) || return 1

    # Build a row of results, printing them tab-separated with no trailing tab.
    if [[ -z "${fil_out:-}" ]]; then
        echo_err \
            "global variable 'fil_out' is empty or unset."
        return 1
    fi

    if ! [[ -d "$(dirname "${fil_out}")" ]]; then
        echo_err \
            "parent directory of 'fil_out' does not exist:" \
            "'$(dirname "${fil_out}")'."
        return 1
    fi

    fil_out_part="$(
        _get_fil_out_part "${fil_out}" "${idx_out:-${idx}}"
    )" || return 1

    if
        ! {
            arr_fields=(
                "${fil_ip}" "${fil_in}" "${siq}" "${eqn}"
                "${mass_ip}" "${mass_in}" "${vol_all}" "${vol_in}"
                "${dep_ip}" "${dep_in}" "${len_ip}" "${len_in}"
            )

            # The mask comes last, so under one the library volumes are always
            # there, and a column means the same in every masked table.
            if [[ -n "${sta}" ]]; then
                arr_fields+=(
                    "${lib_vol_ip}" "${lib_vol_in}"
                    "${sta%%$'\t'*}" "${sta#*$'\t'}"
                )
            elif [[ "${lib_vol_ip}" != "NA" && "${lib_vol_in}" != "NA" ]]; then
                arr_fields+=( "${lib_vol_ip}" "${lib_vol_in}" )
            fi

            printf '%s' "${arr_fields[0]}"
            for v in "${arr_fields[@]:1}"; do printf '\t%s' "${v}"; done
            printf '\n'
        } > "${fil_out_part}"
    then
        echo_err \
            "failed to write per-sample results file '${fil_out_part}'."
        return 1
    fi
    # The execute-layer driver combines per-sample part files deterministically
    # after all workers finish successfully.
}


# Compute spike-in scaling factor and related values for a sample.
#
# Workflow function that processes a sample using global variables; computes
# fragment counts and a requested scaling-factor coefficient.
# shellcheck disable=SC2154
function process_samp_spike() {
    local idx="${1:-}"  # Array sample index

    # Declare local variables.
    local mp mn sp sn typ_mp typ_sp typ_mn typ_sn
    local num_mp num_sp num_mn num_sn coef_lcl coef_val v vals fil_out_part
    local sta sta_mp sta_sp sta_mn sta_sn
    # local fmt_str  # Reserved in case formatted output generation is revived.
    local -a arr_fields arr_main arr_spike arr_dp
    local show_help

    show_help=$(cat << EOM
Usage
-----
  process_samp_spike
    [--help] idx

  Processes a single sample (array index 'idx') to compute a spike-in scaling factor and related QC values.

  For the main/spike IP and input alignment files at 'idx', this function detects whether each file holds paired- or single-end alignments, counts fragments, computes the requested scaling-factor coefficient, and writes a per-sample tab-separated results row.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  1  idx : int
    Zero-based array index into arrays: arr_mip (main IP), arr_sip (spike IP), arr_min (main input), arr_sin (spike input).

Expected globals
----------------
  arr_mip, arr_sip, arr_min, arr_sin : array
    Main-IP, spike-IP, main-input, and spike-input alignment-file arrays, respectively.

  scr_siq, scr_spk : structured string
    siQ-ChIP and spike-in Python entry points, respectively.

  ref_fa, fil_out : file
    Reference-FASTA and output-table paths, respectively.

  aln_typ, coef_spk : str
    Alignment-type override and requested spike-in coefficient, respectively.

    'coef_spk' must be a canonical name, which 'submit_calculate_scaling_factor.sh' supplies; it decides which counts are passed to the calculator.

  threads, dp, idx_out : int
    Thread count, significant digits kept (empty for full), and optional output-part index, respectively.

  debug : bool
    If 'true', prints 'debug_var' lines.

  fil_mask : file
    Regions to exclude; empty or unset for none.

  mode_mask : str
    How the mask is applied; used only with 'fil_mask'.

  chr_siz : file
    Optional chromosome sizes file for a mask of more than one species; used only with 'fil_mask'.

Returns
-------
  Returns 0 after writing the sample row; otherwise 1.

Output
------
  Prints these row fields in order:
    mp, sp, mn, sn, coef_val, coef_lcl, num_mp, num_sp, num_mn, num_sn

    Under a mask that has rows, appends mask_sha256 and mode.

Notes
-----
  Runtime requirements:
    - A compatible Conda environment providing the listed tools
    - bash >= 4.4
    - cut (when auto-detecting alignment layout)
    - dirname
    - head (when auto-detecting alignment layout)
    - python >= 3.11
    - Reference FASTA and required index (when processing CRAM)
    - samtools (when auto-detecting alignment layout)

  - End-type detection is per-file in case of mixed inputs and only for a file whose count must be derived.
  - Individual alignment files are expected to be a single input type: either entirely PE or entirely SE.
  - Under a mask, every count comes from the alignment files, and a count that is given is refused.

Examples
--------
  1. Process the first fixture-backed main/spike IP/input quartet using depth overrides.
    '''bash
    fix=tests/fixtures/calculate_scaling_factor/bam/pe
    arr_mip=( "\${fix}/IP_WT_G1_Hho1_6336.sc.bam" )
    arr_sip=( "\${fix}/IP_WT_G1_Hho1_6336.sp.bam" )
    arr_min=( "\${fix}/in_WT_G1_Hho1_6336.sc.bam" )
    arr_sin=( "\${fix}/in_WT_G1_Hho1_6336.sp.bam" )
    arr_dep_mip=( 120000 )
    arr_dep_sip=( 30000 )
    arr_dep_min=( 110000 )
    arr_dep_sin=( 25000 )
    ref_fa=tests/fixtures/calculate_scaling_factor/reference/tiny.fa
    scr_siq=calculate_scaling_factor_siqchip
    scr_spk=calculate_scaling_factor_spike
    fil_out="\${TMPDIR:-/tmp}/scaling.spike.tsv"
    aln_typ=pe coef_spk=chiprx_alpha_ratio threads=1 dp=12 idx_out=0 debug=false

    process_samp_spike 0
    '''

  2. Confirm that a nonnumeric sample index is rejected before processing.
    '''bash
    if ! \\
        process_samp_spike sample_one
    then
        printf '%s\n' 'nonnumeric index rejected as expected'
    fi
    '''
EOM
    )

    if [[ "${idx}" =~ ^(-h|--h[e]?lp)$ ]]; then
        echo "${show_help}" >&2
        echo >&2
        return 0
    elif [[ -z "${idx}" ]]; then
        echo_err \
            "positional argument 1, 'idx', is missing."
        echo >&2
        echo "${show_help}" >&2
        return 1
    fi

    if ! [[ "${idx}" =~ ^[0-9]+$ ]]; then
        echo_err \
            "positional argument 1, 'idx', must be a non-negative integer:" \
            "'${idx}'."
        return 1
    fi

    # Assign alignment files based on sample index.
    mp="${arr_mip[idx]}"
    mn="${arr_min[idx]}"
    sp="${arr_sip[idx]}"
    sn="${arr_sin[idx]}"

    # Check that alignment files exist.
    validate_var_file "mp" "${mp}" "${idx}" || return 1
    validate_var_file "sp" "${sp}" "${idx}" || return 1
    validate_var_file "mn" "${mn}" "${idx}" || return 1
    validate_var_file "sn" "${sn}" "${idx}" || return 1

    if [[ "${debug}" == "true" ]]; then
        debug_var "idx=${idx}" "mp=${mp}" "mn=${mn}" "sp=${sp}" "sn=${sn}"
    fi

    num_mp="$(_get_dep_idx mip "${idx}")"
    num_mn="$(_get_dep_idx min "${idx}")"
    num_sp="$(_get_dep_idx sip "${idx}")"
    num_sn="$(_get_dep_idx sin "${idx}")"

    if [[
        -n "${fil_mask:-}"
            && -n "${num_mp}${num_mn}${num_sp}${num_sn}"
    ]]; then
        echo_err \
            "with '--fil_mask', every depth is counted from the alignment" \
            "files, so none may be given: '${num_mp:-NA}', '${num_mn:-NA}'," \
            "'${num_sp:-NA}', and '${num_sn:-NA}' for main IP, main input," \
            "spike IP, and spike input."
        return 1
    fi

    # Count the fragments of each file. A file is read only when its count is
    # not supplied.
    vals="$(_get_dep_len "${mp}" "${num_mp}" NA)" || {
        echo_err \
            "failed while counting fragments in main IP file '${mp}'."
        return 1
    }
    IFS=$'\t' read -r num_mp _ typ_mp sta_mp <<< "${vals}"

    vals="$(_get_dep_len "${mn}" "${num_mn}" NA)" || {
        echo_err \
            "failed while counting fragments in main input file '${mn}'."
        return 1
    }
    IFS=$'\t' read -r num_mn _ typ_mn sta_mn <<< "${vals}"

    vals="$(_get_dep_len "${sp}" "${num_sp}" NA)" || {
        echo_err \
            "failed while counting fragments in spike IP file '${sp}'."
        return 1
    }
    IFS=$'\t' read -r num_sp _ typ_sp sta_sp <<< "${vals}"

    vals="$(_get_dep_len "${sn}" "${num_sn}" NA)" || {
        echo_err \
            "failed while counting fragments in spike input file '${sn}'."
        return 1
    }
    IFS=$'\t' read -r num_sn _ typ_sn sta_sn <<< "${vals}"

    sta="$(
        _get_status_mask "${sta_mp}" "${sta_mn}" "${sta_sp}" "${sta_sn}"
    )" || return 1

    if [[ "${debug}" == "true" ]]; then
        debug_var \
            "typ_mp=${typ_mp}" "typ_sp=${typ_sp}" \
            "typ_mn=${typ_mn}" "typ_sn=${typ_sn}"
    fi

    coef_lcl="${coef_spk:-chiprx_alpha_ratio}"

    if [[ "${coef_lcl}" =~ ^([Aa][Ll][Ll])$ ]]; then
        echo_err \
            "'coef_spk=all' is not supported here because this function" \
            "expects a single coefficient value per sample row."
        return 1
    fi

    if [[ "${debug}" == "true" ]]; then
        debug_var \
            "num_mp=${num_mp}" "num_sp=${num_sp}" \
            "num_mn=${num_mn}" "num_sn=${num_sn}" \
            "coef_spk=${coef_lcl}" "dp=${dp:-UNSET}"
    fi

    # Pass only the counts the coefficient uses; the row still reports all
    # four.
    case "${coef_lcl}" in
        fractional|main_per_spike)
            arr_main=( --main_ip "${num_mp}" --main_in "${num_mn}" )
            ;;

        rxinput_alpha)
            arr_main=( --main_in "${num_mn}" )
            ;;

        *)
            arr_main=()
            ;;
    esac

    case "${coef_lcl}" in
        chiprx_alpha_ip)
            arr_spike=( --spike_ip "${num_sp}" )
            ;;

        chiprx_alpha_in)
            arr_spike=( --spike_in "${num_sn}" )
            ;;

        *)
            arr_spike=( --spike_ip "${num_sp}" --spike_in "${num_sn}" )
            ;;
    esac

    # Pass '--dp' only when it is set; unset writes the coefficient in full.
    arr_dp=()
    if [[ -n "${dp:-}" ]]; then arr_dp=( --dp "${dp}" ); fi

    # Compute the requested spike-in coefficient.
    coef_val="$(
        _compute_scl_fct \
            "spike" \
            "${scr_siq}" \
            "${scr_spk}" \
            --coef "${coef_lcl}" \
            --format "plain" \
            "${arr_spike[@]}" \
            "${arr_main[@]}" \
            "${arr_dp[@]}"
    )" || {
        echo_err \
            "failed while computing spike-in coefficient '${coef_lcl}' for" \
            "sample idx '${idx}'."
        return 1
    }

    # Build a row of results, printing them tab-separated with no trailing tab.
    if [[ -z "${fil_out:-}" ]]; then
        echo_err \
            "global variable 'fil_out' is empty or unset."
        return 1
    fi

    if ! [[ -d "$(dirname "${fil_out}")" ]]; then
        echo_err \
            "parent directory of 'fil_out' does not exist:" \
            "'$(dirname "${fil_out}")'."
        return 1
    fi

    fil_out_part="$(
        _get_fil_out_part "${fil_out}" "${idx_out:-${idx}}"
    )" || return 1

    # Note: the execute-layer driver combines per-sample part files
    # deterministically after all workers finish successfully.
    if
        ! {
            arr_fields=(
                "${mp}" "${sp}" "${mn}" "${sn}" "${coef_val}" "${coef_lcl}"
                "${num_mp}" "${num_sp}" "${num_mn}" "${num_sn}"
            )

            if [[ -n "${sta}" ]]; then
                arr_fields+=( "${sta%%$'\t'*}" "${sta#*$'\t'}" )
            fi

            printf '%s' "${arr_fields[0]}"
            for v in "${arr_fields[@]:1}"; do printf '\t%s' "${v}"; done
            printf '\n'
        } > "${fil_out_part}"
    then
        echo_err \
            "failed to write per-sample results file '${fil_out_part}'."
        return 1
    fi
}


# Print an error message when function script is executed directly.
if [[ "${BASH_SOURCE[0]}" == "${0}" ]]; then
    err_source_only "${BASH_SOURCE[0]}"
fi
