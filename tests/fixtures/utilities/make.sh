#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: make.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5, Opus 5.6) was used in design, development,
# and documentation, with all output reviewed, edited, and approved by the
# author.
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
dir_str="${dir_fix}/stream"

fil_smp="${dir_txt}/sample.txt"
fil_lrg="${dir_log}/large.log"
fil_emp="${dir_log}/empty.log"
fq_fnd_r1="${dir_fq_fnd}/a_R1.fastq.gz"
fq_fnd_r2="${dir_fq_fnd}/a_R2.fastq.gz"
tbl_smp="${dir_tbl}/sample.tsv"
tbl_smp_gz="${dir_tbl}/sample.tsv.gz"
tbl_crlf="${dir_tbl}/crlf.tsv"
tbl_crlf_gz="${dir_tbl}/crlf.tsv.gz"
tbl_trail="${dir_tbl}/trailing.tsv"
tbl_qt_hash="${dir_tbl}/quote_hash_line.tsv"
tbl_qt_open="${dir_tbl}/quote_unclosed.tsv"
tbl_short="${dir_tbl}/short_row.tsv"
tbl_long="${dir_tbl}/long_row.tsv"
tbl_hdr="${dir_tbl}/header_only.tsv"
tbl_hdr_cmt="${dir_tbl}/header_comment.tsv"
tbl_short_cmt="${dir_tbl}/short_row_after_comment.tsv"
tbl_coef="${dir_tbl}/coefficients.tsv"
tbl_dln_cln="${dir_dln}/clean.tsv"
tbl_dln_blk="${dir_dln}/blank.tsv"
tbl_dln_wsp="${dir_dln}/whitespace.tsv"
tbl_dln_ind="${dir_dln}/indented_header.tsv"
tbl_str_crlf="${dir_str}/crlf_note.tsv"
bdg_byte="${dir_str}/bad_byte.bedGraph"
bdg_name="${dir_str}/non_ascii.bedGraph"
bdg_path="${dir_str}/"$'path_\303\251.bedGraph'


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
    "${tbl_crlf}" \
    "${tbl_crlf_gz}" \
    "${tbl_trail}" \
    "${tbl_qt_hash}" \
    "${tbl_qt_open}" \
    "${tbl_short}" \
    "${tbl_long}" \
    "${tbl_hdr}" \
    "${tbl_hdr_cmt}" \
    "${tbl_short_cmt}" \
    "${tbl_coef}" \
    "${tbl_dln_cln}" \
    "${tbl_dln_blk}" \
    "${tbl_dln_wsp}" \
    "${tbl_dln_ind}" \
    "${tbl_str_crlf}" \
    "${bdg_byte}" \
    "${bdg_name}" \
    "${bdg_path}"

mkdirs \
    "${dir_txt}" \
    "${dir_log}" \
    "${dir_fq_fnd}" \
    "${dir_tbl}" \
    "${dir_dln}" \
    "${dir_str}"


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
# alike, and a copy with CRLF line endings, plain and gzipped, which it must
# read as plain text.
{
    write_tsv_row 'sample' 'siq'
    write_tsv_row 'IP_a' '3'
    write_tsv_row 'IP_b' '6'
} > "${tbl_smp}"

gzip_n "${tbl_smp}" "${tbl_smp_gz}"

printf '%s\t%s\r\n' 'sample' 'siq' 'IP_a' '3' 'IP_b' '6' > "${tbl_crlf}"
gzip_n "${tbl_crlf}" "${tbl_crlf_gz}"

# Write a table whose values end in what a reader could strip: an empty last
# field, as 'add_coeffs_namespaced' writes for an unavailable value, and
# trailing spaces. 'load_tsv' must keep each value as it is.
{
    write_tsv_row 'sample' 'note'
    write_tsv_row 'IP_a' ''
    write_tsv_row 'IP_b ' 'c '
} > "${tbl_trail}"

# Write tables that the strict tab reader 'load_tsv' must refuse or read as
# they are. A quote mark is part of a value: a quoted field whose next line
# starts with '#' leaves line 2 one field short, and an unclosed quote stays in
# its value. A short or long row, a header with no rows, and a short row after
# a skipped '#' line, which keeps its physical line number, are refused.
{
    write_tsv_row 'sample' 'siq'
    write_tsv_row '"IP_a'
    write_tsv_row '# b"' '3'
    write_tsv_row 'IP_b' '6'
} > "${tbl_qt_hash}"

{
    write_tsv_row 'sample' 'siq'
    write_tsv_row '"IP_a' '3'
    write_tsv_row 'IP_b' '6'
} > "${tbl_qt_open}"

{
    write_tsv_row 'sample' 'siq'
    write_tsv_row 'IP_a'
    write_tsv_row 'IP_b' '6'
} > "${tbl_short}"

{
    write_tsv_row 'sample' 'siq'
    write_tsv_row 'IP_a' '3'
    write_tsv_row 'IP_b' '6' 'extra'
} > "${tbl_long}"

write_tsv_row 'sample' 'siq' > "${tbl_hdr}"

{
    write_tsv_row 'sample' 'siq'
    write_tsv_row '# note'
} > "${tbl_hdr_cmt}"

{
    write_tsv_row 'sample' 'siq'
    write_tsv_row '# note'
    write_tsv_row 'IP_a'
} > "${tbl_short_cmt}"

# Write a coefficient table of two samples for 'add_coeffs_namespaced'. All
# eight numbers differ, so a value from the wrong row or column shows.
{
    write_tsv_row 'sample' 'pair_s' 'pair_alpha_rxinput' 'ip_alpha_ip' \
        'in_alpha_in'
    write_tsv_row 'A' '1' '2' '4' '8'
    write_tsv_row 'B' '3' '5' '7' '9'
} > "${tbl_coef}"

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

# Write bedGraph tracks whose text an output encoding may be unable to hold,
# for 'test_cli_text_streams.sh'. The first has byte 0xE9, which is not UTF-8,
# in a chromosome name; the second has the same letter in UTF-8. The third is
# ASCII inside, with that letter in its file name.
printf '%b\t%s\t%s\t%s\n' \
    'chr\0351' 0 10 1 \
    'chr\0351' 10 20 2 \
    > "${bdg_byte}"

printf '%b\t%s\t%s\t%s\n' \
    'chr\0303\0251' 0 10 1 \
    'chr\0303\0251' 10 20 2 \
    > "${bdg_name}"

printf '%s\t%s\t%s\t%s\n' \
    'chrI' 0 10 1 \
    'chrI' 10 20 2 \
    > "${bdg_path}"

# Write a table with CRLF line endings for the same test, whose last column is
# text: read from standard input, the last cell of each row keeps its carriage
# return.
printf '%s\t%s\t%s\r\n' \
    'sample' 'siq' 'note' \
    'IP_a' '3' 'x' \
    'IP_b' '6' 'y' \
    > "${tbl_str_crlf}"


succeed "generated utilities fixtures under ${dir_fix}"
