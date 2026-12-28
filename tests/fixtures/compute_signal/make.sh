#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: make.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.5, GPT-5.6);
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


# Resolve paths relative to 'tests/fixtures'.
dir_scr="$(cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd)"
dir_fix="${dir_scr}"

# Source shared fixture-generation helpers.
# shellcheck source=tests/support/fixture_helpers.sh
source "${dir_scr}/../../support/fixture_helpers.sh"


# Define fixture directories, bedGraph paths, and alignment paths.
dir_bdg="${dir_fix}/bedgraph"
dir_bdg_cnt="${dir_bdg}/count"
dir_ref="${dir_fix}/reference"
dir_sam="${dir_fix}/sam"
dir_sam_se="${dir_sam}/se"
dir_sam_pe="${dir_sam}/pe"
dir_bam="${dir_fix}/bam"
dir_bam_se="${dir_bam}/se"
dir_bam_pe="${dir_bam}/pe"
dir_cram="${dir_fix}/cram"
dir_cram_se="${dir_cram}/se"
dir_cram_pe="${dir_cram}/pe"

fil_bg_A="${dir_bdg}/ratio_A.bedGraph"
fil_bg_B="${dir_bdg}/ratio_B.bedGraph"
fil_bg_hdr_A="${dir_bdg}/ratio_headers_A.bedGraph"
fil_bg_hdr_B="${dir_bdg}/ratio_headers_B.bedGraph"
fil_bg_A_gz="${fil_bg_A}.gz"
fil_bg_B_gz="${fil_bg_B}.gz"
fil_bg_A_1="${dir_bdg}/ratio_A_1.bedGraph"
fil_bg_A_2="${dir_bdg}/ratio_A_2.bedGraph"

dir_bdg_mrg="${dir_bdg}/merge_bins"
fil_mrg_exact="${dir_bdg_mrg}/exact.bedGraph"
fil_mrg_round="${dir_bdg_mrg}/round.bedGraph"
fil_mrg_bad="${dir_bdg_mrg}/malformed.bedGraph"
fil_mrg_blk="${dir_bdg_mrg}/blank_line.bedGraph"
fil_unity_up="${dir_bdg}/unity.bedGraph.GZ"

dir_exp="${dir_fix}/expected"
dir_exp_mrg="${dir_exp}/merge_bins"
fil_exp_mrg_exact="${dir_exp_mrg}/exact.bedGraph"
fil_exp_mrg_round="${dir_exp_mrg}/round.bedGraph"

fil_cnt_se="${dir_bdg_cnt}/tiny_se.bedGraph"
fil_cnt_se_frg="${dir_bdg_cnt}/tiny_se.n_frg.txt"
fil_cnt_se_ovlp="${dir_bdg_cnt}/tiny_se.n_ovlp.txt"
fil_cnt_pe="${dir_bdg_cnt}/tiny_pe.bedGraph"
fil_cnt_pe_frg="${dir_bdg_cnt}/tiny_pe.n_frg.txt"
fil_cnt_pe_ovlp="${dir_bdg_cnt}/tiny_pe.n_ovlp.txt"
dir_bdg_bare="${dir_bdg}/count_bare"
fil_bare_se="${dir_bdg_bare}/bare_se.bedGraph"
fil_bare_pe="${dir_bdg_bare}/bare_pe.bedGraph"

fil_ref="${dir_ref}/tiny.fa"
fil_sam_se="${dir_sam_se}/tiny_se.sam"
fil_sam_pe="${dir_sam_pe}/tiny_pe.sam"

fil_bam_se="${dir_bam_se}/tiny_se.bam"
fil_bam_pe="${dir_bam_pe}/tiny_pe.bam"
dir_bam_noi="${dir_bam}/no_index"
fil_bam_noi="${dir_bam_noi}/tiny_se.bam"
dir_bam_byte="${dir_bam}/bad_byte"
fil_bam_byte="${dir_bam_byte}/header.bam"

fil_cram_se="${dir_cram_se}/tiny_se.cram"
fil_cram_pe="${dir_cram_pe}/tiny_pe.cram"

env_req="env_protocol"


# Require the project environment for samtools-backed fixtures.
require_env "${env_req}" "for compute-signal fixtures."

# Remove stale outputs, so a file a later revision stops writing cannot linger;
# Samtools indexes go with their subjects.
rm_files \
    "${dir_fix}" \
    "${fil_bg_A}" \
    "${fil_bg_B}" \
    "${fil_bg_hdr_A}" \
    "${fil_bg_hdr_B}" \
    "${fil_bg_A_gz}" \
    "${fil_bg_B_gz}" \
    "${fil_bg_A_1}" \
    "${fil_bg_A_2}" \
    "${fil_mrg_exact}" \
    "${fil_mrg_round}" \
    "${fil_mrg_bad}" \
    "${fil_mrg_blk}" \
    "${fil_unity_up}" \
    "${fil_exp_mrg_exact}" \
    "${fil_exp_mrg_round}" \
    "${fil_cnt_se}" \
    "${fil_cnt_se_frg}" \
    "${fil_cnt_se_ovlp}" \
    "${fil_cnt_pe}" \
    "${fil_cnt_pe_frg}" \
    "${fil_cnt_pe_ovlp}" \
    "${fil_bare_se}" \
    "${fil_bare_pe}" \
    "${fil_ref}" \
    "${fil_sam_se}" \
    "${fil_sam_pe}" \
    "${fil_bam_se}" \
    "${fil_bam_pe}" \
    "${fil_bam_noi}" \
    "${fil_bam_byte}" \
    "${fil_cram_se}" \
    "${fil_cram_pe}"

rm -f -- \
    "${fil_ref}.fai" \
    "${fil_bam_se}.bai" \
    "${fil_bam_pe}.bai" \
    "${fil_cram_se}.crai" \
    "${fil_cram_pe}.crai"

# Create fixture output directories.
mkdirs \
    "${dir_bdg}" \
    "${dir_bdg_cnt}" \
    "${dir_bdg_bare}" \
    "${dir_bdg_mrg}" \
    "${dir_exp}" \
    "${dir_exp_mrg}" \
    "${dir_ref}" \
    "${dir_sam}" \
    "${dir_sam_se}" \
    "${dir_sam_pe}" \
    "${dir_bam}" \
    "${dir_bam_se}" \
    "${dir_bam_pe}" \
    "${dir_bam_noi}" \
    "${dir_bam_byte}" \
    "${dir_cram}" \
    "${dir_cram_se}" \
    "${dir_cram_pe}"


# Write tiny bedGraph fixtures for ratio-mode edge cases.
{
    printf "I\t0\t10\t4\n"
    printf "I\t10\t20\t0\n"
    printf "I\t20\t30\t5\n"
    printf "I\t30\t40\t0\n"
    printf "I\t40\t50\t2\n"
    printf "I\t50\t60\t1\n"
    printf "I\t60\t70\t1\n"
    printf "I\t70\t80\t1\n"
} > "${fil_bg_A}"

{
    printf "I\t0\t10\t2\n"
    printf "I\t10\t20\t2\n"
    printf "I\t20\t30\t0\n"
    printf "I\t30\t40\t0\n"
    printf "I\t40\t50\t0.5\n"
    printf "I\t50\t60\t0.04\n"
    printf "I\t60\t70\t3\n"
    printf "I\t70\t80\t1\n"
} > "${fil_bg_B}"

# Write bedGraph fixtures with skippable header/comment lines.
{
    printf "track type=bedGraph name=\"ratio_A\"\n"
    printf "browser position I:0-80\n"
    printf "# comment in A\n"
    printf "customHeader sample=A\n"
    printf "I\t0\t10\t4\n"
    printf "I\t10\t20\t0\n"
    printf "customHeader mid_file=A\n"
    printf "I\t20\t30\t5\n"
    printf "I\t30\t40\t0\n"
    printf "I\t40\t50\t2\n"
    printf "I\t50\t60\t1\n"
    printf "I\t60\t70\t1\n"
    printf "I\t70\t80\t1\n"
} > "${fil_bg_hdr_A}"

{
    printf "track type=bedGraph name=\"ratio_B\"\n"
    printf "browser position I:0-80\n"
    printf "# comment in B\n"
    printf "customHeader sample=B\n"
    printf "I\t0\t10\t2\n"
    printf "I\t10\t20\t2\n"
    printf "customHeader mid_file=B\n"
    printf "I\t20\t30\t0\n"
    printf "I\t30\t40\t0\n"
    printf "I\t40\t50\t0.5\n"
    printf "I\t50\t60\t0.04\n"
    printf "I\t60\t70\t3\n"
    printf "I\t70\t80\t1\n"
} > "${fil_bg_hdr_B}"

# Write the 'merge_bins_bdg.py' inputs, space-delimited as the script accepts.
# 'exact' has a run of '1', a track line, a run of '1.000', and then 'NaN' and
# 'nan'. 'round' has values that merge only after rounding to three significant
# digits. 'malformed' has a row without a value. 'blank_line' has a blank line
# at line 4, after a track line and a run of '1'.
{
    printf 'chrI 0 10 1\n'
    printf 'chrI 10 20 1\n'
    printf 'track type=bedGraph\n'
    printf 'chrI 20 30 1.000\n'
    printf 'chrI 30 40 1.000\n'
    printf 'chrI 40 50 NaN\n'
    printf 'chrI 50 60 nan\n'
} > "${fil_mrg_exact}"

{
    printf 'chrI 0 10 1.001\n'
    printf 'chrI 10 20 1.002\n'
    printf 'chrI 20 30 1.014\n'
} > "${fil_mrg_round}"

printf 'chrI 0 10\n' > "${fil_mrg_bad}"

{
    printf 'track type=bedGraph\n'
    printf 'chrI 0 10 1\n'
    printf 'chrI 10 20 1\n'
    printf '\n'
    printf 'chrI 20 30 2\n'
} > "${fil_mrg_blk}"

# Write the golden outputs of 'merge_bins_bdg.py' for 'exact' and for 'round'
# at three significant digits, tab-delimited as the script writes them.
{
    printf 'chrI\t0\t20\t1\n'
    printf 'track type=bedGraph\n'
    printf 'chrI\t20\t40\t1\n'
    printf 'chrI\t40\t50\tnan\n'
    printf 'chrI\t50\t60\tnan\n'
} > "${fil_exp_mrg_exact}"

{
    printf 'chrI\t0\t20\t1\n'
    printf 'chrI\t20\t30\t1.01\n'
} > "${fil_exp_mrg_round}"

require_cmd gzip "to compress the ratio bedGraph fixtures."

# Compress the plain ratio pair for gzip input coverage. '-n' omits the name
# and timestamp, so regeneration is byte-identical.
gzip -n -c "${fil_bg_A}" > "${fil_bg_A_gz}"
gzip -n -c "${fil_bg_B}" > "${fil_bg_B_gz}"

# Write a gzip-compressed bedGraph of unity values with an upper-case suffix. A
# user might name a file that way, and callers must match formats in any case.
printf 'chrI\t0\t10\t0.5\nchrI\t10\t20\t0.5\n' | gzip -n -c > "${fil_unity_up}"

# Copy the plain A track into two samples, so that the GNU Parallel test runs
# two jobs.
cp "${fil_bg_A}" "${fil_bg_A_1}"
cp "${fil_bg_A}" "${fil_bg_A_2}"

# Write what '--method count --siz_bin 10' gives for the SAM records below:
# count tracks, plus the 'n_frg' and 'n_ovlp' that '--csv_pseudo edger' reads.
{
    printf "I\t0\t10\t1\n"
    printf "I\t20\t30\t1\n"
} > "${fil_cnt_se}"

printf "2\n" > "${fil_cnt_se_frg}"
printf "2\n" > "${fil_cnt_se_ovlp}"

{
    printf "I\t10\t20\t1\n"
    printf "I\t20\t30\t1\n"
    printf "I\t30\t40\t1\n"
    printf "I\t40\t50\t1\n"
    printf "I\t50\t60\t1\n"
} > "${fil_cnt_pe}"

printf "2\n" > "${fil_cnt_pe_frg}"
printf "5\n" > "${fil_cnt_pe_ovlp}"

# Copy both count tracks to a directory without their 'n_frg' and 'n_ovlp', for
# the runs where '--csv_pseudo edger' must name the report it lacks.
cp "${fil_cnt_se}" "${fil_bare_se}"
cp "${fil_cnt_pe}" "${fil_bare_pe}"

# Write tiny reference FASTA used for BAM/CRAM fixture generation.
cat > "${fil_ref}" << EOM
>I
ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
EOM

# Write single-end SAM records for forward and reverse fragments.
{
    write_sam_line '@HD' 'VN:1.6' 'SO:coordinate'
    write_sam_line '@SQ' 'SN:I' 'LN:80'

    write_sam_line \
        'se_fwd' '0' 'I' '1' '60' '10M' \
        '*' '0' '0' 'ACGTACGTAC' 'FFFFFFFFFF'

    write_sam_line \
        'se_rev' '16' 'I' '21' '60' '10M' \
        '*' '0' '0' 'ACGTACGTAC' 'FFFFFFFFFF'
} > "${fil_sam_se}"

# Write paired-end SAM records for two fragment positions.
{
    write_sam_line '@HD' 'VN:1.6' 'SO:coordinate'
    write_sam_line '@SQ' 'SN:I' 'LN:80'

    write_sam_line \
        'pe_1' '99' 'I' '11' '60' '10M' \
        '=' '31' '30' 'ACGTACGTAC' 'FFFFFFFFFF'

    write_sam_line \
        'pe_1' '147' 'I' '31' '60' '10M' \
        '=' '11' '-30' 'ACGTACGTAC' 'FFFFFFFFFF'

    write_sam_line \
        'pe_2' '99' 'I' '41' '60' '10M' \
        '=' '51' '20' 'ACGTACGTAC' 'FFFFFFFFFF'

    write_sam_line \
        'pe_2' '147' 'I' '51' '60' '10M' \
        '=' '41' '-20' 'ACGTACGTAC' 'FFFFFFFFFF'
} > "${fil_sam_pe}"

# Require 'samtools' for indexed FASTA, BAM, and CRAM generation.
require_cmd samtools "in '${env_req}' to generate BAM/CRAM fixtures."

# Index the tiny reference for CRAM generation and reading.
samtools faidx "${fil_ref}"

# Generate sorted and indexed BAM fixtures from SAM provenance.
samtools view -bS "${fil_sam_se}" | samtools sort -o "${fil_bam_se}"
samtools index "${fil_bam_se}"

# A copy of the single-end BAM with no index beside it for the code paths that
# must fall back or refuse without one.
cp "${fil_bam_se}" "${fil_bam_noi}"

# A BAM with one read whose header has byte 0xE9, which is not UTF-8, in the
# chromosome name. It opens, and fails when the name is read.
{
    printf '@HD\tVN:1.6\tSO:coordinate\n'
    printf '@SQ\tSN:chr\351\tLN:100\n'
    printf 'r1\t0\tchr\351\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n'
} | samtools view -b -o "${fil_bam_byte}"

samtools view -bS "${fil_sam_pe}" | samtools sort -o "${fil_bam_pe}"
samtools index "${fil_bam_pe}"

# Generate indexed CRAM fixtures from the BAM fixtures.
samtools view -C -T "${fil_ref}" -o "${fil_cram_se}" "${fil_bam_se}"
samtools index "${fil_cram_se}"

samtools view -C -T "${fil_ref}" -o "${fil_cram_pe}" "${fil_bam_pe}"
samtools index "${fil_cram_pe}"

# Validate the generated alignment fixtures.
samtools quickcheck \
    "${fil_bam_se}" \
    "${fil_bam_pe}" \
    "${fil_bam_byte}" \
    "${fil_cram_se}" \
    "${fil_cram_pe}"


succeed "generated compute-signal fixtures under '${dir_fix}'."
