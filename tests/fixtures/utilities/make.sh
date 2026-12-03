#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: make.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


# Require Bash >= 4.4 before doing any work.
if [[ -z "${BASH_VERSION:-}" ]]; then
    echo "error(make.sh):" \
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


# Resolve paths relative to 'tests/fixtures'.
dir_scr="$(cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd)"
dir_fix="${dir_scr}"

# Source shared fixture-generation helpers.
# shellcheck source=tests/support/fixture_helpers.sh
source "${dir_scr}/../../support/fixture_helpers.sh"

# Declare every generated path up front.
dir_txt="${dir_fix}/text"
dir_log="${dir_fix}/log"
dir_fq_fnd="${dir_fix}/fastq/find"
dir_tbl="${dir_fix}/table"
dir_dln="${dir_fix}/data_lines"

fil_smp="${dir_txt}/sample.txt"
fil_lrg="${dir_log}/large.log"
fil_emp="${dir_log}/empty.log"
fq_fnd_r1="${dir_fq_fnd}/a_R1.fastq.gz"
fq_fnd_r2="${dir_fq_fnd}/a_R2.fastq.gz"
tbl_smp="${dir_tbl}/sample.tsv"
tbl_smp_gz="${dir_tbl}/sample.tsv.gz"
tbl_qnl="${dir_tbl}/quoted_newline.tsv"
tbl_dln_cln="${dir_dln}/clean.tsv"
tbl_dln_blk="${dir_dln}/blank.tsv"
tbl_dln_wsp="${dir_dln}/whitespace.tsv"
tbl_dln_ind="${dir_dln}/indented_header.tsv"


# Require gzip for the compressed FASTQ pair and table.
require_cmd gzip "to generate utilities fixtures."

# Remove stale outputs so regeneration is idempotent.
rm_files \
    "${dir_fix}" \
    "${fil_smp}" \
    "${fil_lrg}" \
    "${fil_emp}" \
    "${fq_fnd_r1}" \
    "${fq_fnd_r2}" \
    "${tbl_smp}" \
    "${tbl_smp_gz}" \
    "${tbl_qnl}" \
    "${tbl_dln_cln}" \
    "${tbl_dln_blk}" \
    "${tbl_dln_wsp}" \
    "${tbl_dln_ind}"

mkdirs "${dir_txt}" "${dir_log}" "${dir_fq_fnd}" "${dir_tbl}" "${dir_dln}"


# Write a one-line file for the 'symlink_files.sh' dry run.
printf 'smoke\n' > "${fil_smp}"

# Write a 2048-byte file and an empty file for the 'compress_remove_files.sh'
# dry runs, which would compress the first and delete the second if they acted.
printf '%02048d' 0 > "${fil_lrg}"
: > "${fil_emp}"

# Write a paired-end name pair for 'find_files.sh', one record each, since the
# script matches names only.
printf '@a\nACGT\n+\nIIII\n' | gzip -n -c > "${fq_fnd_r1}"
printf '@a\nACGT\n+\nIIII\n' | gzip -n -c > "${fq_fnd_r2}"

# Write a two-row table and its gzip copy for 'load_tsv', which must read both
# alike, and a table whose quoted sample name holds a CRLF line break, which it
# must keep.
{
    write_tsv_row 'sample' 'siq'
    write_tsv_row 'IP_a' '3'
    write_tsv_row 'IP_b' '6'
} > "${tbl_smp}"

gzip_n "${tbl_smp}" "${tbl_smp_gz}"

{
    write_tsv_row 'sample' 'siq'
    printf '"%s\r\n%s"\t%s\n' 'IP_a' 'b' '3'
} > "${tbl_qnl}"

# Write headered coefficient tables for the shared line check, read by
# 'load_tsv', 'load_table', and 'add_coeffs_namespaced' in
# 'tests/unit/utilities/test_data_lines.py'. Each refused case holds its bad
# line at line 3, and 'clean' opens with a column-1 '#' line. The
# whitespace-only line is a space and a tab, written as two fields.
{
    write_tsv_row '# note'
    write_tsv_row 'sample' 'pair_s' 'pair_alpha_rxinput' 'ip_alpha_ip' \
        'in_alpha_in'
    write_tsv_row 'A' '1' '2' '4' '8'
    write_tsv_row 'B' '2' '4' '8' '16'
} > "${tbl_dln_cln}"

{
    write_tsv_row 'sample' 'pair_s' 'pair_alpha_rxinput' 'ip_alpha_ip' \
        'in_alpha_in'
    write_tsv_row 'A' '1' '2' '4' '8'
    write_tsv_row ''
    write_tsv_row 'B' '2' '4' '8' '16'
} > "${tbl_dln_blk}"

{
    write_tsv_row 'sample' 'pair_s' 'pair_alpha_rxinput' 'ip_alpha_ip' \
        'in_alpha_in'
    write_tsv_row 'A' '1' '2' '4' '8'
    write_tsv_row ' ' ''
    write_tsv_row 'B' '2' '4' '8' '16'
} > "${tbl_dln_wsp}"

{
    write_tsv_row 'sample' 'pair_s' 'pair_alpha_rxinput' 'ip_alpha_ip' \
        'in_alpha_in'
    write_tsv_row 'A' '1' '2' '4' '8'
    write_tsv_row '  # note'
    write_tsv_row 'B' '2' '4' '8' '16'
} > "${tbl_dln_ind}"


succeed "generated utilities fixtures under ${dir_fix}"
