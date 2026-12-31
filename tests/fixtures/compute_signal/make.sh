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

# The record-class libraries and the reference that both align to.
fil_ref_cls="${dir_ref}/classes.fa"
fil_sam_cls_pe="${dir_sam_pe}/classes.sam"
fil_sam_cls_se="${dir_sam_se}/classes.sam"
fil_bam_cls_pe="${dir_bam_pe}/classes.bam"
fil_bam_cls_se="${dir_bam_se}/classes.bam"
fil_cram_cls_pe="${dir_cram_pe}/classes.cram"
fil_cram_cls_se="${dir_cram_se}/classes.cram"

# The clipping-mask library, its mask files, and the masks that must be refused.
fil_sam_msk="${dir_sam_pe}/mask.sam"
fil_bam_msk="${dir_bam_pe}/mask.bam"
dir_msk="${dir_fix}/mask"
dir_msk_ok="${dir_msk}/accepted"
dir_msk_bad="${dir_msk}/refused"
dir_msk_sts="${dir_msk}/status"
dir_msk_spc="${dir_msk}/species"

arr_msk_ok=(
    abutting
    comments
    crlf
    empty
    other
    overlapping
    regions
    regions_split
    unsorted
)
arr_msk_bad=(
    beyond_end
    blank
    chr_prefix
    few_fields
    filtered_contig
    gzip_data
    indented_header
    many
    negative
    non_integer
    not_utf8
    other_digit
    reversed
    superscript_digit
    unknown_contig
    whitespace
    zero_length
)

arr_fil_msk=(
    "${dir_msk_ok}/regions.bed.gz"
    "${dir_msk_bad}/damaged.bed.gz"
    "${dir_msk_bad}/plain_text.bed.gz"
    "${dir_msk_bad}/truncated.bed.gz"
    "${dir_msk_sts}/malformed.bed"
    "${dir_msk_sts}/malformed.bedGraph"
    "${dir_msk_spc}/beyond_end.bed"
    "${dir_msk_spc}/both.bed"
    "${dir_msk_spc}/both.fa.fai"
    "${dir_msk_spc}/both.sizes"
    "${dir_msk_spc}/prefixed.bed"
    "${dir_msk_spc}/prefixed.sizes"
    "${dir_msk_spc}/prefixed_other.sizes"
    "${dir_msk_spc}/spike.bed"
    "${dir_msk_spc}/unknown.bed"
    "${dir_msk_spc}/wrong_length.sizes"
)
for nam in "${arr_msk_ok[@]}"; do
    arr_fil_msk+=( "${dir_msk_ok}/${nam}.bed" )
done

for nam in "${arr_msk_bad[@]}"; do
    arr_fil_msk+=( "${dir_msk_bad}/${nam}.bed" )
done

env_req="env_protocol"


# Write the two SAM records of one proper pair from the fragment it spans, given
# as a 0-based, half-open interval. Each mate aligns 10 bp.
function write_pair() {
    local nam="${1}"
    local chrom="${2}"
    local start="${3}"
    local end="${4}"
    local len=$(( end - start ))
    local pos_fwd=$(( start + 1 ))
    local pos_rev=$(( end - 9 ))

    write_sam_line \
        "${nam}" '99' "${chrom}" "${pos_fwd}" '60' '10M' \
        '=' "${pos_rev}" "${len}" 'ACGTACGTAC' 'FFFFFFFFFF'

    write_sam_line \
        "${nam}" '147' "${chrom}" "${pos_rev}" '60' '10M' \
        '=' "${pos_fwd}" "-${len}" 'ACGTACGTAC' 'FFFFFFFFFF'
}


# Write one 10 bp SAM record from 0-based starts. The mate is given as SAM gives
# it: '=' for the same contig, or '*' and a start of -1 for none.
function write_rec() {
    local nam="${1}"
    local flag="${2}"
    local chrom="${3}"
    local start="${4}"
    local chrom_mate="${5:-*}"
    local start_mate="${6:--1}"
    local len="${7:-0}"
    local mapq='60'
    local cigar='10M'

    if (( flag & 4 )); then
        mapq='0'
        cigar='*'
    fi

    write_sam_line \
        "${nam}" "${flag}" "${chrom}" "$(( start + 1 ))" \
        "${mapq}" "${cigar}" \
        "${chrom_mate}" "$(( start_mate + 1 ))" "${len}" \
        'ACGTACGTAC' 'FFFFFFFFFF'
}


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
    "${fil_cram_pe}" \
    "${fil_sam_msk}" \
    "${fil_bam_msk}" \
    "${fil_ref_cls}" \
    "${fil_sam_cls_pe}" \
    "${fil_sam_cls_se}" \
    "${fil_bam_cls_pe}" \
    "${fil_bam_cls_se}" \
    "${fil_cram_cls_pe}" \
    "${fil_cram_cls_se}" \
    "${arr_fil_msk[@]}"

rm -f -- \
    "${fil_ref}.fai" \
    "${fil_bam_se}.bai" \
    "${fil_bam_pe}.bai" \
    "${fil_bam_msk}.bai" \
    "${fil_cram_se}.crai" \
    "${fil_cram_pe}.crai" \
    "${fil_ref_cls}.fai" \
    "${fil_bam_cls_pe}.bai" \
    "${fil_bam_cls_se}.bai" \
    "${fil_cram_cls_pe}.crai" \
    "${fil_cram_cls_se}.crai"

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
    "${dir_cram_pe}" \
    "${dir_msk_ok}" \
    "${dir_msk_bad}" \
    "${dir_msk_sts}" \
    "${dir_msk_spc}"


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

# Write the clipping-mask library. Each pair is named for what 'regions.bed',
# below, does to its fragment at 10 bp bins. 'I' ends in a 5 bp bin.
{
    write_sam_line '@HD' 'VN:1.6' 'SO:coordinate'
    write_sam_line '@SQ' 'SN:I' 'LN:1005'
    write_sam_line '@SQ' 'SN:II' 'LN:200'

    write_pair cut_in_bin I 50 150
    write_pair cut_same_start I 60 120
    write_pair cut_across_edge I 180 260
    write_pair cut_three_in_bin I 290 330
    write_pair cut_three_apart I 390 480
    write_pair removed I 402 418
    write_pair clipped_left I 410 435
    write_pair clear I 600 700
    write_pair cut_last_bin I 960 1005
    write_pair clear_other II 20 90
    write_pair clear_tie II 20 60

    # A reverse single-end read, whose '--usr_frg' extension reaches left of the
    # window that holds its start.
    write_sam_line \
        'reverse_single' '16' 'I' '801' '60' '10M' \
        '*' '0' '0' 'ACGTACGTAC' 'FFFFFFFFFF'
} > "${fil_sam_msk}"

# Write the paired-end record classes, each template named for its class. The
# last three are templates that this pipeline does not write, as 'samtools
# fixmate' clears the proper-pair flag of such a pair or sets its TLEN.
{
    write_sam_line '@HD' 'VN:1.6' 'SO:coordinate'
    write_sam_line '@SQ' 'SN:I' 'LN:1000'
    write_sam_line '@SQ' 'SN:II' 'LN:200'

    write_rec normal_first 99 I 100 = 190 100
    write_rec normal_first 147 I 190 = 100 -100
    write_rec normal_second 163 I 300 = 440 150
    write_rec normal_second 83 I 440 = 300 -150
    write_rec normal_other 99 II 20 = 80 70
    write_rec normal_other 147 II 80 = 20 -70
    write_rec duplicate_first 1123 I 101 = 190 99
    write_rec duplicate_first 1171 I 190 = 101 -99
    write_rec duplicate_second 1187 I 302 = 440 148
    write_rec duplicate_second 1107 I 440 = 302 -148

    # The forward read starts where the reverse read ends, or 1 bp before.
    write_rec length_zero 99 I 600 = 590 0
    write_rec length_zero 147 I 590 = 600 0
    write_rec length_one 99 I 610 = 601 1
    write_rec length_one 147 I 601 = 610 -1

    write_rec secondary 355 I 110 = 190 90
    write_rec secondary 403 I 190 = 110 -90
    write_rec supplementary 2147 I 120 = 190 80
    write_rec supplementary 2195 I 190 = 120 -80
    write_rec qc_fail 611 I 130 = 190 70
    write_rec qc_fail 659 I 190 = 130 -70
    write_rec orphan_forward 99 I 700 = 750 60
    write_rec orphan_reverse 147 I 750 = 700 -60
    write_rec improper 97 I 500 = 560 70
    write_rec improper 145 I 560 = 500 -70
    write_rec mate_unaligned 73 I 800 = 800 0
    write_rec mate_unaligned 133 I 800 = 800 0

    write_rec negative_length 99 I 850 = 830 -20
    write_rec negative_length 147 I 830 = 850 20
    write_rec two_contigs 99 I 900 II 150 60
    write_rec two_contigs 147 II 150 I 900 -60
    write_rec same_strand 67 I 910 = 960 60
    write_rec same_strand 131 I 960 = 910 -60
} > "${fil_sam_cls_pe}"

# Write the single-end record classes, each read named for its class.
{
    write_sam_line '@HD' 'VN:1.6' 'SO:coordinate'
    write_sam_line '@SQ' 'SN:I' 'LN:1000'
    write_sam_line '@SQ' 'SN:II' 'LN:200'

    write_rec forward 0 I 100
    write_rec reverse 16 I 200
    write_rec forward_other 0 II 20
    write_rec duplicate_forward 1024 I 300
    write_rec duplicate_reverse 1040 I 400
    write_rec secondary 256 I 500
    write_rec supplementary 2048 I 600
    write_rec qc_fail 512 I 700
    write_rec unaligned 4 I 800
} > "${fil_sam_cls_se}"

# Write the masks that must be read. 'regions' holds a region inside one bin,
# one across a bin edge, two inside one bin, two apart, one that a whole bin and
# more fills, one in the last bin, and one that no fragment touches.
{
    write_line I 103 107
    write_line I 208 212
    write_line I 303 305
    write_line I 306 308
    write_line I 400 420
    write_line I 440 460
    write_line I 795 812
    write_line I 1001 1003
    write_line II 150 160
} > "${dir_msk_ok}/regions.bed"

gzip -n -c "${dir_msk_ok}/regions.bed" > "${dir_msk_ok}/regions.bed.gz"

# The same regions in another order, with one of them in two rows.
{
    write_line II 150 160
    write_line I 1001 1003
    write_line I 795 812
    write_line I 440 460
    write_line I 410 420
    write_line I 400 410
    write_line I 306 308
    write_line I 303 305
    write_line I 208 212
    write_line I 103 107
} > "${dir_msk_ok}/regions_split.bed"

write_line I 600 700 > "${dir_msk_ok}/other.bed"
: > "${dir_msk_ok}/empty.bed"

{
    write_line I 300 400
    write_line I 100 300
} > "${dir_msk_ok}/abutting.bed"

{
    write_line I 100 300
    write_line I 200 400
} > "${dir_msk_ok}/overlapping.bed"

{
    write_line II 50 60
    write_line I 500 600
    write_line I 100 200
} > "${dir_msk_ok}/unsorted.bed"

{
    printf '%s\n' '# a comment line' 'track name=mask' 'browser position I'
    write_line I 100 200 name 0 +
} > "${dir_msk_ok}/comments.bed"

printf 'I\t100\t200\r\nI\t300\t400\r\n' > "${dir_msk_ok}/crlf.bed"

# Write the masks that must be refused. 'many' holds one good row between bad
# ones, and each bad row must be named.
write_line I 1000 1006 > "${dir_msk_bad}/beyond_end.bed"
printf 'I\t100\t200\n\nI\t300\t400\n' > "${dir_msk_bad}/blank.bed"
write_line chrI 100 200 > "${dir_msk_bad}/chr_prefix.bed"
write_line I 100 > "${dir_msk_bad}/few_fields.bed"
write_line Mito 100 200 > "${dir_msk_bad}/filtered_contig.bed"
printf '  # indented\nI\t100\t200\n' > "${dir_msk_bad}/indented_header.bed"
write_line I -5 100 > "${dir_msk_bad}/negative.bed"
write_line I 100.5 200 > "${dir_msk_bad}/non_integer.bed"
printf 'I\t100\t200\n\377\n' > "${dir_msk_bad}/not_utf8.bed"
write_line I '١00' 200 > "${dir_msk_bad}/other_digit.bed"
write_line I 200 100 > "${dir_msk_bad}/reversed.bed"
write_line I '1²' 200 > "${dir_msk_bad}/superscript_digit.bed"
write_line III 100 200 > "${dir_msk_bad}/unknown_contig.bed"
printf 'I\t100\t200\n \t \n' > "${dir_msk_bad}/whitespace.bed"
write_line I 100 100 > "${dir_msk_bad}/zero_length.bed"

{
    write_line chrII 1 2
    write_line I 100 200
    write_line I 30 20
    printf '\n'
    write_line I 1000 2000
} > "${dir_msk_bad}/many.bed"

# Write masks for a run of two species, whose spike-in contigs 'mask.sam' does
# not have, and tables of the lengths of all contigs.
{
    write_line SP_I 10 50
    write_line SP_II 100 200
} > "${dir_msk_spc}/spike.bed"

cat "${dir_msk_spc}/spike.bed" "${dir_msk_ok}/regions.bed" \
    > "${dir_msk_spc}/both.bed"

{
    write_line I 100 200
    write_line SP_II 250 301
} > "${dir_msk_spc}/beyond_end.bed"

{
    write_line SP_I 10 50
    write_line SP_III 10 50
} > "${dir_msk_spc}/unknown.bed"

{
    write_line I 1005
    write_line II 200
    write_line SP_I 500
    write_line SP_II 300
} > "${dir_msk_spc}/both.sizes"

{
    write_line I 1005 3 60 61
    write_line II 200 1029 60 61
    write_line SP_I 500 1239 60 61
    write_line SP_II 300 1755 60 61
} > "${dir_msk_spc}/both.fa.fai"

{
    write_line I 1004
    write_line II 201
    write_line SP_I 500
} > "${dir_msk_spc}/wrong_length.sizes"

# The same contig spelled with a prefix, and another one that has its name.
write_line chrI 100 200 > "${dir_msk_spc}/prefixed.bed"
write_line chrI 1005 > "${dir_msk_spc}/prefixed.sizes"
write_line chrI 900 > "${dir_msk_spc}/prefixed_other.sizes"

# Write masks whose content does not fit their ending, one cut short, and one
# with a gzip header, which is 10 bytes, before text.
cp "${dir_msk_ok}/regions.bed.gz" "${dir_msk_bad}/gzip_data.bed"
cp "${dir_msk_ok}/regions.bed" "${dir_msk_bad}/plain_text.bed.gz"
head -c 40 "${dir_msk_ok}/regions.bed.gz" > "${dir_msk_bad}/truncated.bed.gz"

{
    head -c 10 "${dir_msk_ok}/regions.bed.gz"
    cat "${dir_msk_ok}/regions.bed"
} > "${dir_msk_bad}/damaged.bed.gz"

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

samtools sort -o "${fil_bam_msk}" "${fil_sam_msk}"
samtools index "${fil_bam_msk}"

# Generate indexed CRAM fixtures from the BAM fixtures.
samtools view -C -T "${fil_ref}" -o "${fil_cram_se}" "${fil_bam_se}"
samtools index "${fil_cram_se}"

samtools view -C -T "${fil_ref}" -o "${fil_cram_pe}" "${fil_bam_pe}"
samtools index "${fil_cram_pe}"

# Write a BED file and a track whose first line starts as a mask status does and
# is not one.
{
    printf '%s\n' '# mask of repeats'
    write_line I 100 200
} > "${dir_msk_sts}/malformed.bed"

{
    printf '%s\n' '# mask sha256=12ab mode=clip'
    write_line I 0 10 1
} > "${dir_msk_sts}/malformed.bedGraph"

# Write the record-class libraries as indexed BAM and CRAM, on a reference that
# repeats the reads' own bases. The single-end CRAM file comes last because
# 'tests/run_tests.sh' looks for it to tell whether this recipe has run.
{
    printf '>I\n'
    printf 'ACGTACGTAC%.0s' {1..100}
    printf '\n>II\n'
    printf 'ACGTACGTAC%.0s' {1..20}
    printf '\n'
} > "${fil_ref_cls}"

samtools faidx "${fil_ref_cls}"

samtools sort -o "${fil_bam_cls_pe}" "${fil_sam_cls_pe}"
samtools index "${fil_bam_cls_pe}"

samtools sort -o "${fil_bam_cls_se}" "${fil_sam_cls_se}"
samtools index "${fil_bam_cls_se}"

samtools view -C -T "${fil_ref_cls}" -o "${fil_cram_cls_pe}" "${fil_bam_cls_pe}"
samtools index "${fil_cram_cls_pe}"

samtools view -C -T "${fil_ref_cls}" -o "${fil_cram_cls_se}" "${fil_bam_cls_se}"
samtools index "${fil_cram_cls_se}"

# Validate the generated alignment fixtures.
samtools quickcheck \
    "${fil_bam_se}" \
    "${fil_bam_pe}" \
    "${fil_bam_msk}" \
    "${fil_bam_byte}" \
    "${fil_cram_se}" \
    "${fil_cram_pe}" \
    "${fil_bam_cls_pe}" \
    "${fil_bam_cls_se}" \
    "${fil_cram_cls_pe}" \
    "${fil_cram_cls_se}"


succeed "generated compute-signal fixtures under '${dir_fix}'."
