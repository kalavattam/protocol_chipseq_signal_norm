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


# Resolve paths relative to 'tests/fixtures'.
dir_scr="$(cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd)"
dir_fix="${dir_scr}"

# Source shared fixture-generation helpers.
# shellcheck source=tests/support/fixture_helpers.sh
source "${dir_scr}/../../support/fixture_helpers.sh"


# Remove temporary FASTQ and BWA-backtrack intermediates on exit or failure.
function cleanup_tmp_fastqs() {
    rm_files \
        "${dir_fix}" \
        "${fq_se_tmp}" \
        "${fq_r1_tmp}" \
        "${fq_r2_tmp}" \
        "${fq_rpt_se_tmp}" \
        "${fq_rpt_r1_tmp}" \
        "${fq_rpt_r2_tmp}" \
        "${fq_qn_r1_tmp}" \
        "${fq_qn_r2_tmp}" \
        "${fq_frg_r1_tmp}" \
        "${fq_frg_r2_tmp}" \
        "${fq_tie_r1_tmp}" \
        "${fq_tie_r2_tmp}" \
        "${fq_tie_cmt_r1_tmp}" \
        "${fq_tie_cmt_r2_tmp}" \
        "${fq_tie_idx_r1_tmp}" \
        "${fq_tie_idx_r2_tmp}" \
        "${fq_tie_se_tmp}" \
        "${fq_tie_cmt_se_tmp}" \
        "${fq_brg_r1_tmp}" \
        "${fq_brg_r2_tmp}" \
        "${fq_par_r1_tmp}" \
        "${fq_par_r2_tmp}" \
        "${fq_par_se_tmp}" \
        "${fq_dup_r1_tmp}" \
        "${fq_dup_r2_tmp}" \
        "${fq_fil_r1_tmp}" \
        "${fq_fil_r2_tmp}" \
        "${fq_thr_r1_tmp}" \
        "${fq_thr_r2_tmp}" \
        "${tmp_bln_se}" \
        "${tmp_bln_r1}" \
        "${tmp_bln_r2}" \
        "${arr_opt_tmp[@]}"
}


# Print the reverse complement of a sequence.
function print_rc() {
    rev <<< "${1}" | tr ACGT TGCA
}


# Print one FASTQ record with uniform base qualities ('I' unless a third
# argument gives another character).
function print_fq() {
    local qual="${3:-I}"
    printf '@%s\n%s\n+\n%s\n' "${1}" "${2}" "${2//?/${qual}}"
}


# Write the SAM header of the '.diag.tsv.gz' fixture: two references.
function write_dia_header() {
    write_sam_line '@HD' 'VN:1.6' 'SO:coordinate'
    write_sam_line '@SQ' 'SN:chrS' 'LN:1000'
    write_sam_line '@SQ' 'SN:chrS2' 'LN:1000'
}


# Write one optical-duplicate set. A 'pe' set is written to
# '<dir_fq_pe>/opt_<stem>_pe_R1.atria.fastq.gz' and '_R2.atria.fastq.gz'. An
# 'se' set is written to '<dir_fq_se>/opt_<stem>_se.atria.fastq.gz'. Every name
# gets the same 300-bp fragment of the repeat reference. The fragment starts at
# the given 0-based offset.
#
# The first name gets base quality 'I' and the rest '5', so 'markdup' keeps the
# first as the original.
function write_opt_set() {
    local stm="${1}"
    local lay="${2}"
    local beg="${3}"
    shift 3
    local frg=300
    local len=50
    local qual="I"
    local fq_1 fq_2 nam seq_2

    if [[ "${lay}" == "pe" ]]; then
        fq_1="${dir_fq_pe}/opt_${stm}_pe_R1.atria.fastq"
        fq_2="${dir_fq_pe}/opt_${stm}_pe_R2.atria.fastq"
    else
        fq_1="${dir_fq_se}/opt_${stm}_se.atria.fastq"
        fq_2=""
    fi

    seq_2="$(print_rc "${seq_rpt:beg + frg - len:len}")"

    arr_opt_tmp+=( "${fq_1}.tmp" )
    : > "${fq_1}.tmp"

    if [[ -n "${fq_2}" ]]; then
        arr_opt_tmp+=( "${fq_2}.tmp" )
        : > "${fq_2}.tmp"
    fi

    for nam in "$@"; do
        print_fq "${nam}" "${seq_rpt:beg:len}" "${qual}" >> "${fq_1}.tmp"

        if [[ -n "${fq_2}" ]]; then
            print_fq "${nam}" "${seq_2}" "${qual}" >> "${fq_2}.tmp"
        fi

        qual="5"
    done

    gzip_n "${fq_1}.tmp" "${fq_1}.gz"
    rm_file "${dir_fix}" "${fq_1}.tmp"

    if [[ -n "${fq_2}" ]]; then
        gzip_n "${fq_2}.tmp" "${fq_2}.gz"
        rm_file "${dir_fix}" "${fq_2}.tmp"
    fi
}


# Define fixture directories, reference paths, FASTQ paths, and index prefixes.
dir_ref="${dir_fix}/reference"
dir_fq="${dir_fix}/fastq"
dir_fq_se="${dir_fq}/se"
dir_fq_pe="${dir_fq}/pe"
dir_bt2="${dir_fix}/bowtie2"
dir_bwa="${dir_fix}/bwa"
dir_bm2="${dir_fix}/bwa-mem2"
dir_sam="${dir_fix}/sam"

ref="${dir_ref}/tiny.fa"
ref_bwa="${dir_bwa}/tiny.fa"
ref_bm2="${dir_bm2}/tiny.fa"
fq_se_tmp="${dir_fq_se}/tiny_se.atria.fastq.tmp"
fq_r1_tmp="${dir_fq_pe}/tiny_pe_R1.atria.fastq.tmp"
fq_r2_tmp="${dir_fq_pe}/tiny_pe_R2.atria.fastq.tmp"

fq_se_gz="${dir_fq_se}/tiny_se.atria.fastq.gz"
fq_se_1_gz="${dir_fq_se}/tiny_se_1.atria.fastq.gz"
fq_se_2_gz="${dir_fq_se}/tiny_se_2.atria.fastq.gz"
fq_r1_gz="${dir_fq_pe}/tiny_pe_R1.atria.fastq.gz"
fq_r2_gz="${dir_fq_pe}/tiny_pe_R2.atria.fastq.gz"

idx_bt2="${dir_bt2}/tiny"
idx_bwa="${ref_bwa}"
idx_bm2="${ref_bm2}"

tmp_bln_se="${dir_bwa}/tiny_se.sai"
tmp_bln_r1="${dir_bwa}/tiny_pe_R1.sai"
tmp_bln_r2="${dir_bwa}/tiny_pe_R2.sai"

ref_rpt="${dir_ref}/repeat.fa"
ref_rpt_bwa="${dir_bwa}/repeat.fa"
ref_rpt_bm2="${dir_bm2}/repeat.fa"
fq_rpt_se_tmp="${dir_fq_se}/repeat_se.atria.fastq.tmp"
fq_rpt_r1_tmp="${dir_fq_pe}/repeat_pe_R1.atria.fastq.tmp"
fq_rpt_r2_tmp="${dir_fq_pe}/repeat_pe_R2.atria.fastq.tmp"

fq_rpt_se_gz="${dir_fq_se}/repeat_se.atria.fastq.gz"
fq_rpt_r1_gz="${dir_fq_pe}/repeat_pe_R1.atria.fastq.gz"
fq_rpt_r2_gz="${dir_fq_pe}/repeat_pe_R2.atria.fastq.gz"
fq_qn_r1_tmp="${dir_fq_pe}/qname_pe_R1.atria.fastq.tmp"
fq_qn_r2_tmp="${dir_fq_pe}/qname_pe_R2.atria.fastq.tmp"
fq_qn_r1_gz="${dir_fq_pe}/qname_pe_R1.atria.fastq.gz"
fq_qn_r2_gz="${dir_fq_pe}/qname_pe_R2.atria.fastq.gz"
fq_frg_r1_tmp="${dir_fq_pe}/frg_pe_R1.atria.fastq.tmp"
fq_frg_r2_tmp="${dir_fq_pe}/frg_pe_R2.atria.fastq.tmp"
fq_frg_r1_gz="${dir_fq_pe}/frg_pe_R1.atria.fastq.gz"
fq_frg_r2_gz="${dir_fq_pe}/frg_pe_R2.atria.fastq.gz"

idx_rpt_bt2="${dir_bt2}/repeat"
idx_rpt_bwa="${ref_rpt_bwa}"
idx_rpt_bm2="${ref_rpt_bm2}"

sam_sec_pe="${dir_sam}/repeat_secondary_pe.sam"
sam_sec_se="${dir_sam}/repeat_secondary_se.sam"

ref_tie="${dir_ref}/tie.fa"
fq_tie_r1_tmp="${dir_fq_pe}/tie_pe_R1.atria.fastq.tmp"
fq_tie_r2_tmp="${dir_fq_pe}/tie_pe_R2.atria.fastq.tmp"
fq_tie_cmt_r1_tmp="${dir_fq_pe}/tie_cmt_pe_R1.atria.fastq.tmp"
fq_tie_cmt_r2_tmp="${dir_fq_pe}/tie_cmt_pe_R2.atria.fastq.tmp"
fq_tie_idx_r1_tmp="${dir_fq_pe}/tie_idx_pe_R1.atria.fastq.tmp"
fq_tie_idx_r2_tmp="${dir_fq_pe}/tie_idx_pe_R2.atria.fastq.tmp"
fq_tie_se_tmp="${dir_fq_se}/tie_se.atria.fastq.tmp"
fq_tie_cmt_se_tmp="${dir_fq_se}/tie_cmt_se.atria.fastq.tmp"

fq_tie_r1_gz="${dir_fq_pe}/tie_pe_R1.atria.fastq.gz"
fq_tie_r2_gz="${dir_fq_pe}/tie_pe_R2.atria.fastq.gz"
fq_tie_cmt_r1_gz="${dir_fq_pe}/tie_cmt_pe_R1.atria.fastq.gz"
fq_tie_cmt_r2_gz="${dir_fq_pe}/tie_cmt_pe_R2.atria.fastq.gz"
fq_tie_idx_r1_gz="${dir_fq_pe}/tie_idx_pe_R1.atria.fastq.gz"
fq_tie_idx_r2_gz="${dir_fq_pe}/tie_idx_pe_R2.atria.fastq.gz"
fq_tie_se_gz="${dir_fq_se}/tie_se.atria.fastq.gz"
fq_tie_cmt_se_gz="${dir_fq_se}/tie_cmt_se.atria.fastq.gz"

idx_tie_bt2="${dir_bt2}/tie"
ref_tie_bwa="${dir_bwa}/tie.fa"
ref_tie_bm2="${dir_bm2}/tie.fa"

ref_brg="${dir_ref}/bridge.fa"
ref_brg_bwa="${dir_bwa}/bridge.fa"
ref_brg_bm2="${dir_bm2}/bridge.fa"
fq_brg_r1_tmp="${dir_fq_pe}/bridge_pe_R1.atria.fastq.tmp"
fq_brg_r2_tmp="${dir_fq_pe}/bridge_pe_R2.atria.fastq.tmp"

fq_brg_r1_gz="${dir_fq_pe}/bridge_pe_R1.atria.fastq.gz"
fq_brg_r2_gz="${dir_fq_pe}/bridge_pe_R2.atria.fastq.gz"

idx_brg_bt2="${dir_bt2}/bridge"

ref_par="${dir_ref}/pairs.fa"
ref_par_bwa="${dir_bwa}/pairs.fa"
ref_par_bm2="${dir_bm2}/pairs.fa"
fq_par_r1_tmp="${dir_fq_pe}/pairs_pe_R1.atria.fastq.tmp"
fq_par_r2_tmp="${dir_fq_pe}/pairs_pe_R2.atria.fastq.tmp"
fq_par_se_tmp="${dir_fq_se}/pairs_se.atria.fastq.tmp"
fq_dup_r1_tmp="${dir_fq_pe}/dup_pe_R1.atria.fastq.tmp"
fq_dup_r2_tmp="${dir_fq_pe}/dup_pe_R2.atria.fastq.tmp"
fq_fil_r1_tmp="${dir_fq_pe}/pairs_fill_pe_R1.atria.fastq.tmp"
fq_fil_r2_tmp="${dir_fq_pe}/pairs_fill_pe_R2.atria.fastq.tmp"

fq_par_r1_gz="${dir_fq_pe}/pairs_pe_R1.atria.fastq.gz"
fq_par_r2_gz="${dir_fq_pe}/pairs_pe_R2.atria.fastq.gz"
fq_par_se_gz="${dir_fq_se}/pairs_se.atria.fastq.gz"
fq_dup_r1_gz="${dir_fq_pe}/dup_pe_R1.atria.fastq.gz"
fq_dup_r2_gz="${dir_fq_pe}/dup_pe_R2.atria.fastq.gz"
fq_fil_r1_gz="${dir_fq_pe}/pairs_fill_pe_R1.atria.fastq.gz"
fq_fil_r2_gz="${dir_fq_pe}/pairs_fill_pe_R2.atria.fastq.gz"

idx_par_bt2="${dir_bt2}/pairs"

ref_thr="${dir_ref}/thr.fa"
ref_thr_bwa="${dir_bwa}/thr.fa"
fq_thr_r1_tmp="${dir_fq_pe}/thr_pe_R1.atria.fastq.tmp"
fq_thr_r2_tmp="${dir_fq_pe}/thr_pe_R2.atria.fastq.tmp"

fq_thr_r1_gz="${dir_fq_pe}/thr_pe_R1.atria.fastq.gz"
fq_thr_r2_gz="${dir_fq_pe}/thr_pe_R2.atria.fastq.gz"

idx_thr_bt2="${dir_bt2}/thr"

sam_spl_pe="${dir_sam}/split_template_pe.sam"
sam_opt="${dir_sam}/optical_names.sam"
dir_dia="${dir_sam}/diag"
dir_bam="${dir_fix}/bam"

fq_unl_se="${dir_fq_se}/unaligned_se.fastq"
fq_unl_r1="${dir_fq_pe}/unaligned_pe_R1.fastq"
fq_unl_r2="${dir_fq_pe}/unaligned_pe_R2.fastq"
idx_bad_bt2="${dir_bt2}/not_an_index"
sam_dia_no_mc="${dir_dia}/improp_no_mc.sam"
sam_dia_no_r1="${dir_dia}/improp_no_first_mate.sam"
bam_s1_rmv="${dir_bam}/split_template_pe.step1.remove.bam"
bam_s1_sep="${dir_bam}/split_template_pe.step1.separate.bam"
bam_s1_u="${dir_bam}/split_template_pe.step1.setU.bam"

# 'write_opt_set' adds each temporary FASTQ of an optical-duplicate set here so
# that cleanup removes it after a failure.
arr_opt_tmp=()

env_req="env_protocol"


# Register cleanup of temporary FASTQ and BWA-backtrack intermediates on exit.
register_cleanup cleanup_tmp_fastqs

# Require the project environment for aligner-backed fixtures.
require_env "${env_req}" "for align-fastqs fixtures."

# Require alignment tools used to generate and validate fixtures.
require_cmds \
    "in '${env_req}' to generate align-fastqs fixtures." \
    bowtie2 \
    bowtie2-build \
    bowtie2-inspect \
    bwa \
    bwa-mem2 \
    fold \
    gzip \
    rev \
    samtools \
    tr


# Create fixture output directories.
mkdirs \
    "${dir_ref}" \
    "${dir_fq}" \
    "${dir_fq_se}" \
    "${dir_fq_pe}" \
    "${dir_bt2}" \
    "${dir_bwa}" \
    "${dir_bm2}" \
    "${dir_sam}" \
    "${dir_bam}"

# Remove stale temporary intermediates.
cleanup_tmp_fastqs


# Write tiny reference FASTA shared by all aligners.
cat > "${ref}" << EOM
>I
GATCGTACCTAGGCTAACGTTGACCGTTAACGATCGTAGCTAGGATCCGTTACGATCGATGCTAGCTTACCGGATCAAGCTTAGGCTAATCGGCTAAGGTTCCGATTA
EOM

# Copy the reference into aligner-specific index directories.
cp "${ref}" "${ref_bwa}"
cp "${ref}" "${ref_bm2}"


# Write tiny single-end FASTQ provenance and compressed input fixture.
cat > "${fq_se_tmp}" << EOM
@tiny_se_read_1
ACGTTGACCGTTAACGATCGTAGCTAGGAT
+
IIIIIIIIIIIIIIIIIIIIIIIIIIIIII
EOM

# Compress the single-end FASTQ fixture with deterministic gzip metadata.
gzip_n "${fq_se_tmp}" "${fq_se_gz}"

# Remove the temporary single-end FASTQ after compression.
rm_file "${dir_fix}" "${fq_se_tmp}"

# Copy the single-end fixture into two samples so that the GNU Parallel test
# runs two jobs against the tiny index.
cp "${fq_se_gz}" "${fq_se_1_gz}"
cp "${fq_se_gz}" "${fq_se_2_gz}"


# Write tiny paired-end FASTQ provenance and compressed input fixtures.
cat > "${fq_r1_tmp}" << EOM
@tiny_pe_pair_1
ACGTTGACCGTTAACGATCGTAGCTAGGAT
+
IIIIIIIIIIIIIIIIIIIIIIIIIIIIII
EOM

cat > "${fq_r2_tmp}" << EOM
@tiny_pe_pair_1
CCTTAGCCGATTAGCCTAAGCTTGATCCGG
+
IIIIIIIIIIIIIIIIIIIIIIIIIIIIII
EOM

# Compress paired-end FASTQ fixtures with deterministic gzip metadata.
gzip_n "${fq_r1_tmp}" "${fq_r1_gz}"
gzip_n "${fq_r2_tmp}" "${fq_r2_gz}"

# Remove temporary paired-end FASTQ intermediates after compression.
rm_file "${dir_fix}" "${fq_r1_tmp}"
rm_file "${dir_fix}" "${fq_r2_tmp}"


# Remove stale Bowtie 2 index files before regeneration.
rm_files \
    "${dir_fix}" \
    "${idx_bt2}.1.bt2" \
    "${idx_bt2}.2.bt2" \
    "${idx_bt2}.3.bt2" \
    "${idx_bt2}.4.bt2" \
    "${idx_bt2}.rev.1.bt2" \
    "${idx_bt2}.rev.2.bt2" \
    "${idx_bt2}.1.bt2l" \
    "${idx_bt2}.2.bt2l" \
    "${idx_bt2}.3.bt2l" \
    "${idx_bt2}.4.bt2l" \
    "${idx_bt2}.rev.1.bt2l" \
    "${idx_bt2}.rev.2.bt2l"

# Build and validate the Bowtie 2 index.
log_bt2="${dir_bt2}/bowtie2-build.log"
if
    ! bowtie2-build "${ref}" "${idx_bt2}" > "${log_bt2}" 2>&1
then
    cat "${log_bt2}" >&2
    exit 1
fi

rm_file "${dir_fix}" "${log_bt2}"

bowtie2-inspect -n "${idx_bt2}" > /dev/null

# Validate Bowtie 2 single-end and paired-end alignment paths.
bowtie2 \
    -x "${idx_bt2}" \
    -U "${fq_se_gz}" \
    -S /dev/null \
        > /dev/null \
        2> /dev/null

bowtie2 \
    -x "${idx_bt2}" \
    --very-sensitive \
    --no-mixed \
    --no-discordant \
    -X 1000 \
    -1 "${fq_r1_gz}" \
    -2 "${fq_r2_gz}" \
    -S /dev/null \
        > /dev/null \
        2> /dev/null


# Remove stale BWA index files before regeneration.
rm_files \
    "${dir_fix}" \
    "${idx_bwa}.amb" \
    "${idx_bwa}.ann" \
    "${idx_bwa}.bwt" \
    "${idx_bwa}.pac" \
    "${idx_bwa}.sa"

# Build and validate the BWA index.
log_bwa="${dir_bwa}/bwa-index.log"
if
    ! bwa index "${idx_bwa}" > "${log_bwa}" 2>&1
then
    cat "${log_bwa}" >&2
    exit 1
fi

rm_file "${dir_fix}" "${log_bwa}"

# Validate BWA-MEM single-end and paired-end alignment paths.
bwa mem "${idx_bwa}" "${fq_se_gz}" \
    > /dev/null 2> /dev/null

bwa mem "${idx_bwa}" "${fq_r1_gz}" "${fq_r2_gz}" \
    > /dev/null 2> /dev/null

# Validate BWA-backtrack single-end alignment path.
bwa aln -t 1 "${idx_bwa}" "${fq_se_gz}" \
    > "${tmp_bln_se}" 2> /dev/null

bwa samse "${idx_bwa}" "${tmp_bln_se}" "${fq_se_gz}" \
    > /dev/null 2> /dev/null

rm_file "${dir_fix}" "${tmp_bln_se}"

# Validate BWA-backtrack paired-end alignment path.
bwa aln -t 1 "${idx_bwa}" "${fq_r1_gz}" \
    > "${tmp_bln_r1}" 2> /dev/null

bwa aln -t 1 "${idx_bwa}" "${fq_r2_gz}" \
    > "${tmp_bln_r2}" 2> /dev/null

bwa sampe \
    "${idx_bwa}" "${tmp_bln_r1}" "${tmp_bln_r2}" \
    "${fq_r1_gz}" "${fq_r2_gz}" \
        > /dev/null 2> /dev/null

rm_file "${dir_fix}" "${tmp_bln_r1}"
rm_file "${dir_fix}" "${tmp_bln_r2}"


# Remove stale bwa-mem2 index files before regeneration.
rm_files \
    "${dir_fix}" \
    "${idx_bm2}.0123" \
    "${idx_bm2}.amb" \
    "${idx_bm2}.ann" \
    "${idx_bm2}.bwt.2bit.64" \
    "${idx_bm2}.pac"

# Build and validate the bwa-mem2 index.
log_bm2="${dir_bm2}/bwa-mem2-index.log"
if
    ! bwa-mem2 index "${idx_bm2}" > "${log_bm2}" 2>&1
then
    cat "${log_bm2}" >&2
    exit 1
fi

rm_file "${dir_fix}" "${log_bm2}"

# Validate bwa-mem2 single-end and paired-end alignment paths.
bwa-mem2 mem "${idx_bm2}" "${fq_se_gz}" \
    > /dev/null 2> /dev/null

bwa-mem2 mem "${idx_bm2}" "${fq_r1_gz}" "${fq_r2_gz}" \
    > /dev/null 2> /dev/null


# Write the repeat reference's sequence blocks at 50 bases per line: one
# 150-base repeat and four 400-base unique blocks.
blk_rep="$(tr -d '\n' << 'EOM'
TAGGCCAAACAAGTTGCAACTCCCCTAAATACGATTCCGCATACCAAATT
CATGAGAGGTCTCACATAATCTGCAAATATCCGAATCATATAGATATCGT
CATTTGAGTACTAATGTTATCTATATCTTGACGATATAGGTCACTACTGA
EOM
)"

blk_u_0="$(tr -d '\n' << 'EOM'
GTCTAGCTCTTCCGTAGTGATGTACGCCCCTGCTCCTTAATATCAGTAAC
CACCGTCCTAACCAATATCCATCGTGGCTCCGTCCAGACACCTCGCAACA
GATTTATATGCGAGACATAATAGCATAGCTAGACTTGGGCAGAGACACAC
TAGGACTGGCGTGCAGTCAATTTCTCAGTGCTGAACCGAGAGTAGCAAAC
ACCGAAACTCCAGCAGCATTCCCATAAAAGGGGGTTACCTCGGCAAGTTG
TAGCTAGAGATAACACCATCTGCTTTAGTGTCGCTGTTTCCTTCCAAACG
CGCTGCTTTTCCATCGTTCGACAAGACAGCCACTTACCCTTATCTCTTAT
TTCCTTATACCCCCGGTATAGAGAATCAAGCGACATATCGTATTAAAACC
EOM
)"

blk_u_1="$(tr -d '\n' << 'EOM'
CGAGAATAATTCGCGACCAAAATCGAGGGGATGCTTCCAAGCGGCCCCGA
CGTGCCCCATATTCGTGCCTAATCATAACACCGGGACCTGGTCTTTGCGC
GTTTGGAATGATCTGCGCGGCTTATATCTAGACTGACATTTGTAAGTGCT
ATAGTTACCGCAACCGTAATAACTCCCACCTGAAAAGGTCGTCTGCGATT
GTACGCACAGCTTTTTGAGAAGCTGCACCGTGTACGACAAACATCCGTGG
AGCGACCCCCCACATTTATAGCGATGGTGCATGTTCCCTCTGGTTTGATG
TAAATAATTGTGGGGCAGTTACTCGGATCGATGCACATGGAGCCACAACC
AGGTTTAGCGGGCCCGTGGCCTCACAATCATTACAAGTCGCGTTGGATAT
EOM
)"

blk_u_2="$(tr -d '\n' << 'EOM'
ACACCCAGGAATCAGGCAGACCTGCCGGTTAGCCCCGCGTGATTTCTATG
TGCTCTAAGACTCAGGGGTTTCGTTAACGCCCGCGTCGATCTTCAGCATT
ACTATTGAATCTAGCATCTGGTCGCTAGTTGGATGTCCCGGCGTATCTTG
CACCCTGATCCCGATGTTCCAAAATTTCGGCATGGAGATCTTCAAGCGCC
ACGCTACACACAGAGTTGGCCTAAGATGATCTACAAGCACAAACCGCGCT
TTCAATTGCAGATAGAGTGAAGAGACCGGCGTATAATTCGGGCATTGGAG
ACGCAGACCGTGACTATGGTTCGGCTCGGGCACGACAAGGAGCTGTCCCA
CTCCGGAGTCAACCGTTTTAGGTTCGAAATGGAACAATGGCACACCTGTA
EOM
)"

blk_u_3="$(tr -d '\n' << 'EOM'
TGGTTGTGTCCTAAGTACCCGGAAAAGTATGACTTCAAAAACGGGGTAGA
GGAATGTTGAAAGTTGCTTTGTCGCTTTATCCTGCGGGCGGCATAGTAAT
GAGTAGTTGCGGTCGAAGGTATACCTCTGCAATGAAGGGAGTGCGTCACC
GCCACGGACTCTCGTATAGCGGGCCATGTCTGTTACACTAAGTGAATCTA
CAAGAACTAACATATGCGACGTTTTGGAGTTCAAGCTGTAATTTTACCTC
TGATAAGTCCATGGTGTAAGGTACTGGGGTCCACGCACGGAAGGTAAAGC
TGCCGGAGGATCGCAGTTCAAAATTTGTTTCGTGAGTCTAGACCATCGAA
ACTGAGCGAGCATGCGGAGGCGGCAACGTAAGCCCGCGGGTATGCGAGTG
EOM
)"

# Write the repeat reference, where three copies of the repeat separate the
# unique blocks. A read in the repeat therefore has three equally good
# placements.
seq_rpt="${blk_u_0}${blk_rep}${blk_u_1}${blk_rep}"
seq_rpt+="${blk_u_2}${blk_rep}${blk_u_3}"

{
    echo ">chrR"
    fold -w 60 <<< "${seq_rpt}"
} > "${ref_rpt}"

cp "${ref_rpt}" "${ref_rpt_bwa}"
cp "${ref_rpt}" "${ref_rpt_bm2}"


# Cut the 100-base repeat reads from the blocks (offsets are zero-based):
# - 'chim': R1 is 60 bases of repeat then 40 bases of unique block 3. It is a
#   split read whose primary record lies in the repeat. R2 is unique.
# - 'rchm': R1 is 60 bases of unique block 3 then 40 bases of repeat. It is a
#   split read whose primary record is unique. R2 is unique.
# - 'half': R1 lies wholly in the repeat. R2 is unique.
# - 'ctrl': both mates are unique.
# Single-end input holds the R1 of each read but 'half'.
{
    print_fq chim "${blk_rep:20:60}${blk_u_3:100:40}"
    print_fq rchm "${blk_u_3:100:60}${blk_rep:20:40}"
    print_fq half "${blk_rep:25:100}"
    print_fq ctrl "${blk_u_1:150:100}"
} > "${fq_rpt_r1_tmp}"

{
    print_fq chim "$(print_rc "${blk_u_1:100:100}")"
    print_fq rchm "$(print_rc "${blk_u_3:250:100}")"
    print_fq half "$(print_rc "${blk_u_1:50:100}")"
    print_fq ctrl "$(print_rc "${blk_u_1:280:100}")"
} > "${fq_rpt_r2_tmp}"

{
    print_fq chim "${blk_rep:20:60}${blk_u_3:100:40}"
    print_fq rchm "${blk_u_3:100:60}${blk_rep:20:40}"
    print_fq ctrl "${blk_u_1:150:100}"
} > "${fq_rpt_se_tmp}"

# Compress the repeat FASTQ fixtures with deterministic gzip metadata and
# remove the temporary FASTQs.
gzip_n "${fq_rpt_se_tmp}" "${fq_rpt_se_gz}"
gzip_n "${fq_rpt_r1_tmp}" "${fq_rpt_r1_gz}"
gzip_n "${fq_rpt_r2_tmp}" "${fq_rpt_r2_gz}"

rm_file "${dir_fix}" "${fq_rpt_se_tmp}"
rm_file "${dir_fix}" "${fq_rpt_r1_tmp}"
rm_file "${dir_fix}" "${fq_rpt_r2_tmp}"


# Write the queryname-copy reads on the repeat reference. Each mate is 50
# bases. The three pairs come from 300-base fragments of the unique blocks:
# - 'uniq': the fragment at zero-based offset 50.
# - 'dup_a' and 'dup_b': the same fragment at offset 1200 under two names, so
#   Step 4 marks one of them.
#
# R1 is the fragment's first 50 bases on the forward strand. R2 is the reverse
# complement of the fragment's last 50 bases. The R1 file is also the
# single-end input.
{
    print_fq uniq "${seq_rpt:50:50}"
    print_fq dup_a "${seq_rpt:1200:50}"
    print_fq dup_b "${seq_rpt:1200:50}"
} > "${fq_qn_r1_tmp}"

{
    print_fq uniq "$(print_rc "${seq_rpt:300:50}")"
    print_fq dup_a "$(print_rc "${seq_rpt:1450:50}")"
    print_fq dup_b "$(print_rc "${seq_rpt:1450:50}")"
} > "${fq_qn_r2_tmp}"

gzip_n "${fq_qn_r1_tmp}" "${fq_qn_r1_gz}"
gzip_n "${fq_qn_r2_tmp}" "${fq_qn_r2_gz}"

rm_file "${dir_fix}" "${fq_qn_r1_tmp}"
rm_file "${dir_fix}" "${fq_qn_r2_tmp}"


# Write the fragment-length reads on the repeat reference. Each 50-base mate
# comes from the unique blocks (zero-based 0-399, 550-949, 1100-1499, and
# 1650-2049). The pairs come in three fragment lengths:
# - 'mid': ordinary 300-base fragments.
# - 'shrt': 80-base fragments, so their mates overlap.
# - 'long': 800-base fragments that exceed Bowtie 2's default '-X' of 500.
#
# R1 starts at the given offset on the forward strand. R2 is the reverse
# complement of the fragment's last 50 bases.
: > "${fq_frg_r1_tmp}"
: > "${fq_frg_r2_tmp}"
for frg in \
    mid_a:50:300 \
    mid_b:1700:300 \
    shrt_a:600:80 \
    shrt_b:1200:80 \
    long_a:100:800 \
    long_b:1150:800
do
    IFS=':' read -r nam beg len <<< "${frg}"
    print_fq "${nam}" "${seq_rpt:beg:50}" >> "${fq_frg_r1_tmp}"
    print_fq "${nam}" "$(print_rc "${seq_rpt:beg + len - 50:50}")" \
        >> "${fq_frg_r2_tmp}"
done

gzip_n "${fq_frg_r1_tmp}" "${fq_frg_r1_gz}"
gzip_n "${fq_frg_r2_tmp}" "${fq_frg_r2_gz}"

rm_file "${dir_fix}" "${fq_frg_r1_tmp}"
rm_file "${dir_fix}" "${fq_frg_r2_tmp}"


# Remove stale repeat index files before regeneration.
rm_files \
    "${dir_fix}" \
    "${idx_rpt_bt2}.1.bt2" \
    "${idx_rpt_bt2}.2.bt2" \
    "${idx_rpt_bt2}.3.bt2" \
    "${idx_rpt_bt2}.4.bt2" \
    "${idx_rpt_bt2}.rev.1.bt2" \
    "${idx_rpt_bt2}.rev.2.bt2" \
    "${idx_rpt_bwa}.amb" \
    "${idx_rpt_bwa}.ann" \
    "${idx_rpt_bwa}.bwt" \
    "${idx_rpt_bwa}.pac" \
    "${idx_rpt_bwa}.sa" \
    "${idx_rpt_bm2}.0123" \
    "${idx_rpt_bm2}.amb" \
    "${idx_rpt_bm2}.ann" \
    "${idx_rpt_bm2}.bwt.2bit.64" \
    "${idx_rpt_bm2}.pac"

# Build the repeat indexes for Bowtie 2, BWA, and bwa-mem2.
log_rpt="${dir_ref}/repeat-index.log"
if
    ! {
        bowtie2-build "${ref_rpt}" "${idx_rpt_bt2}" \
            && bwa index "${idx_rpt_bwa}" \
            && bwa-mem2 index "${idx_rpt_bm2}"
    } > "${log_rpt}" 2>&1
then
    cat "${log_rpt}" >&2
    exit 1
fi

rm_file "${dir_fix}" "${log_rpt}"

# Validate the repeat paired-end alignment path for each aligner.
bowtie2 \
    -x "${idx_rpt_bt2}" \
    -1 "${fq_rpt_r1_gz}" \
    -2 "${fq_rpt_r2_gz}" \
    -S /dev/null \
        > /dev/null \
        2> /dev/null

bwa mem "${idx_rpt_bwa}" "${fq_rpt_r1_gz}" "${fq_rpt_r2_gz}" \
    > /dev/null 2> /dev/null

bwa-mem2 mem "${idx_rpt_bm2}" "${fq_rpt_r1_gz}" "${fq_rpt_r2_gz}" \
    > /dev/null 2> /dev/null


# Write queryname-grouped SAM records with secondary records for the MAPQ
# template filter. Both files hold these templates, judged at MAPQ 30:
# - 'sec_keep': passing primary records and a failing secondary record.
# - 'sec_drop': a failing primary record and a passing secondary record.
#
# Each file also holds one unaligned record:
# - Paired-end file: 'unal_mate' has an aligned R1 and an R2 flagged unaligned
#   (0x4). R1 lacks the mate-unaligned flag (0x8). This is the shape
#   'bwa sampe' writes (#75).
# - Single-end file: 'unal' is an unaligned read.
#
# Both unaligned records keep MAPQ 60, so only the unaligned bit (4) of the
# filter's '-F 2308' drops them.
{
    write_sam_line '@HD' 'VN:1.6' 'SO:queryname'
    write_sam_line '@SQ' 'SN:chrR' "LN:${#seq_rpt}"

    write_sam_line \
        'sec_drop' '99' 'chrR' '1' '0' '10M' \
        '=' '101' '110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'sec_drop' '147' 'chrR' '101' '60' '10M' \
        '=' '1' '-110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'sec_drop' '355' 'chrR' '501' '255' '10M' \
        '=' '101' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'sec_keep' '99' 'chrR' '201' '60' '10M' \
        '=' '301' '110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'sec_keep' '147' 'chrR' '301' '60' '10M' \
        '=' '201' '-110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'sec_keep' '355' 'chrR' '601' '0' '10M' \
        '=' '301' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'unal_mate' '99' 'chrR' '701' '60' '10M' \
        '=' '801' '110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'unal_mate' '151' 'chrR' '801' '60' '10M' \
        '=' '701' '-110' 'ACGTACGTAA' 'FFFFFFFFFF'
} > "${sam_sec_pe}"

{
    write_sam_line '@HD' 'VN:1.6' 'SO:queryname'
    write_sam_line '@SQ' 'SN:chrR' "LN:${#seq_rpt}"

    write_sam_line \
        'sec_drop' '0' 'chrR' '1' '0' '10M' \
        '*' '0' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'sec_drop' '256' 'chrR' '501' '255' '10M' \
        '*' '0' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'sec_keep' '0' 'chrR' '201' '60' '10M' \
        '*' '0' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'sec_keep' '256' 'chrR' '601' '0' '10M' \
        '*' '0' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'unal' '4' 'chrR' '701' '60' '10M' \
        '*' '0' '0' 'ACGTACGTAA' 'FFFFFFFFFF'
} > "${sam_sec_se}"

# Validate the secondary-record SAM fixtures.
samtools quickcheck "${sam_sec_pe}" "${sam_sec_se}"


# Write the tie reference and reads for the determinism checks with
# 'make_tie.py'. Its docstring describes the data.
require_cmd python3 "in '${env_req}' to generate the tie fixtures."

python3 "${dir_scr}/make_tie.py" \
    --fil_ref "${ref_tie}" \
    --fil_r1 "${fq_tie_r1_tmp}" \
    --fil_r2 "${fq_tie_r2_tmp}" \
    --fil_cmt_r1 "${fq_tie_cmt_r1_tmp}" \
    --fil_cmt_r2 "${fq_tie_cmt_r2_tmp}" \
    --fil_idx_r1 "${fq_tie_idx_r1_tmp}" \
    --fil_idx_r2 "${fq_tie_idx_r2_tmp}" \
    --fil_se "${fq_tie_se_tmp}" \
    --fil_cmt_se "${fq_tie_cmt_se_tmp}"

# Compress the tie FASTQ fixtures with deterministic gzip metadata and remove
# the temporary FASTQs.
gzip_n "${fq_tie_r1_tmp}" "${fq_tie_r1_gz}"
gzip_n "${fq_tie_r2_tmp}" "${fq_tie_r2_gz}"
gzip_n "${fq_tie_cmt_r1_tmp}" "${fq_tie_cmt_r1_gz}"
gzip_n "${fq_tie_cmt_r2_tmp}" "${fq_tie_cmt_r2_gz}"
gzip_n "${fq_tie_idx_r1_tmp}" "${fq_tie_idx_r1_gz}"
gzip_n "${fq_tie_idx_r2_tmp}" "${fq_tie_idx_r2_gz}"
gzip_n "${fq_tie_se_tmp}" "${fq_tie_se_gz}"
gzip_n "${fq_tie_cmt_se_tmp}" "${fq_tie_cmt_se_gz}"

rm_files \
    "${dir_fix}" \
    "${fq_tie_r1_tmp}" \
    "${fq_tie_r2_tmp}" \
    "${fq_tie_cmt_r1_tmp}" \
    "${fq_tie_cmt_r2_tmp}" \
    "${fq_tie_idx_r1_tmp}" \
    "${fq_tie_idx_r2_tmp}" \
    "${fq_tie_se_tmp}" \
    "${fq_tie_cmt_se_tmp}"


# Remove stale tie index files before regeneration.
rm_files \
    "${dir_fix}" \
    "${ref_tie_bwa}.amb" \
    "${ref_tie_bwa}.ann" \
    "${ref_tie_bwa}.bwt" \
    "${ref_tie_bwa}.pac" \
    "${ref_tie_bwa}.sa" \
    "${ref_tie_bm2}.0123" \
    "${ref_tie_bm2}.amb" \
    "${ref_tie_bm2}.ann" \
    "${ref_tie_bm2}.bwt.2bit.64" \
    "${ref_tie_bm2}.pac" \
    "${idx_tie_bt2}.1.bt2" \
    "${idx_tie_bt2}.2.bt2" \
    "${idx_tie_bt2}.3.bt2" \
    "${idx_tie_bt2}.4.bt2" \
    "${idx_tie_bt2}.rev.1.bt2" \
    "${idx_tie_bt2}.rev.2.bt2"

# Build the tie BWA and bwa-mem2 indexes and then the Bowtie 2 index.
cp "${ref_tie}" "${ref_tie_bwa}"
cp "${ref_tie}" "${ref_tie_bm2}"

log_tie_bwa="${dir_bwa}/tie-bwa-index.log"
if
    ! {
        bwa index "${ref_tie_bwa}" \
            && bwa-mem2 index "${ref_tie_bm2}"
    } > "${log_tie_bwa}" 2>&1
then
    cat "${log_tie_bwa}" >&2
    exit 1
fi

rm_file "${dir_fix}" "${log_tie_bwa}"

log_tie="${dir_bt2}/tie-bowtie2-build.log"
if
    ! bowtie2-build "${ref_tie}" "${idx_tie_bt2}" > "${log_tie}" 2>&1
then
    cat "${log_tie}" >&2
    exit 1
fi

rm_file "${dir_fix}" "${log_tie}"

# Validate the tie paired-end and single-end alignment paths.
bowtie2 \
    -x "${idx_tie_bt2}" \
    -1 "${fq_tie_r1_gz}" \
    -2 "${fq_tie_r2_gz}" \
    -S /dev/null \
        > /dev/null \
        2> /dev/null

bowtie2 \
    -x "${idx_tie_bt2}" \
    -U "${fq_tie_se_gz}" \
    -S /dev/null \
        > /dev/null \
        2> /dev/null


# Write the bridge reference as two contigs: 'chrA' (unique blocks 0 and 1) and
# 'chrB' (unique blocks 2 and 3). A read can then run off the end of 'chrA'
# into the start of 'chrB'.
seq_brg_a="${blk_u_0}${blk_u_1}"
seq_brg_b="${blk_u_2}${blk_u_3}"

{
    echo ">chrA"
    fold -w 60 <<< "${seq_brg_a}"
    echo ">chrB"
    fold -w 60 <<< "${seq_brg_b}"
} > "${ref_brg}"

# Write the 100-base bridge reads (offsets are zero-based):
# - 'brdg': R1 is unique in 'chrA'. R2 is the reverse complement of the last 70
#   bases of 'chrA' and the first 30 of 'chrB'. BWA-backtrack flags R2
#   unaligned and leaves R1's mate-unaligned flag clear.
# - 'ctrl': both mates unique in 'chrB'.
{
    print_fq brdg "${seq_brg_a:500:100}"
    print_fq ctrl "${seq_brg_b:100:100}"
} > "${fq_brg_r1_tmp}"

{
    print_fq brdg "$(print_rc "${seq_brg_a:730:70}${seq_brg_b:0:30}")"
    print_fq ctrl "$(print_rc "${seq_brg_b:330:100}")"
} > "${fq_brg_r2_tmp}"

# Compress the bridge FASTQ fixtures with deterministic gzip metadata and
# remove the temporary FASTQs.
gzip_n "${fq_brg_r1_tmp}" "${fq_brg_r1_gz}"
gzip_n "${fq_brg_r2_tmp}" "${fq_brg_r2_gz}"

rm_file "${dir_fix}" "${fq_brg_r1_tmp}"
rm_file "${dir_fix}" "${fq_brg_r2_tmp}"


# Remove stale bridge index files before regeneration.
rm_files \
    "${dir_fix}" \
    "${ref_brg_bwa}.amb" \
    "${ref_brg_bwa}.ann" \
    "${ref_brg_bwa}.bwt" \
    "${ref_brg_bwa}.pac" \
    "${ref_brg_bwa}.sa" \
    "${ref_brg_bm2}.0123" \
    "${ref_brg_bm2}.amb" \
    "${ref_brg_bm2}.ann" \
    "${ref_brg_bm2}.bwt.2bit.64" \
    "${ref_brg_bm2}.pac" \
    "${idx_brg_bt2}.1.bt2" \
    "${idx_brg_bt2}.2.bt2" \
    "${idx_brg_bt2}.3.bt2" \
    "${idx_brg_bt2}.4.bt2" \
    "${idx_brg_bt2}.rev.1.bt2" \
    "${idx_brg_bt2}.rev.2.bt2"

# Build the bridge BWA and bwa-mem2 indexes and then the Bowtie 2 index.
cp "${ref_brg}" "${ref_brg_bwa}"
cp "${ref_brg}" "${ref_brg_bm2}"

log_brg="${dir_ref}/bridge-index.log"
if
    ! {
        bwa index "${ref_brg_bwa}" \
            && bwa-mem2 index "${ref_brg_bm2}" \
            && bowtie2-build "${ref_brg}" "${idx_brg_bt2}"
    } > "${log_brg}" 2>&1
then
    cat "${log_brg}" >&2
    exit 1
fi

rm_file "${dir_fix}" "${log_brg}"

# Validate the bridge paired-end alignment path.
bwa mem "${ref_brg_bwa}" "${fq_brg_r1_gz}" "${fq_brg_r2_gz}" \
    > /dev/null 2> /dev/null


# Use 'make_pairs.py' to write the pairs reference, its reads (one pair per
# pair class), and the duplicate set. The script's docstring describes the
# data.
python3 "${dir_scr}/make_pairs.py" \
    --fil_ref "${ref_par}" \
    --fil_r1 "${fq_par_r1_tmp}" \
    --fil_r2 "${fq_par_r2_tmp}" \
    --fil_se "${fq_par_se_tmp}" \
    --fil_dup_r1 "${fq_dup_r1_tmp}" \
    --fil_dup_r2 "${fq_dup_r2_tmp}" \
    --fil_fill_r1 "${fq_fil_r1_tmp}" \
    --fil_fill_r2 "${fq_fil_r2_tmp}"

# Compress the pairs FASTQ fixtures with deterministic gzip metadata and remove
# the temporary FASTQs.
gzip_n "${fq_par_r1_tmp}" "${fq_par_r1_gz}"
gzip_n "${fq_par_r2_tmp}" "${fq_par_r2_gz}"
gzip_n "${fq_par_se_tmp}" "${fq_par_se_gz}"
gzip_n "${fq_dup_r1_tmp}" "${fq_dup_r1_gz}"
gzip_n "${fq_dup_r2_tmp}" "${fq_dup_r2_gz}"
gzip_n "${fq_fil_r1_tmp}" "${fq_fil_r1_gz}"
gzip_n "${fq_fil_r2_tmp}" "${fq_fil_r2_gz}"

rm_files \
    "${dir_fix}" \
    "${fq_par_r1_tmp}" \
    "${fq_par_r2_tmp}" \
    "${fq_par_se_tmp}" \
    "${fq_dup_r1_tmp}" \
    "${fq_dup_r2_tmp}" \
    "${fq_fil_r1_tmp}" \
    "${fq_fil_r2_tmp}"


# Write queryname-grouped paired-end SAM records for testing Step 2 on its own:
# - 'pair': a complete aligned pair.
# - 't75': R1 aligned and R2 flagged unaligned (0x4), with R1's mate-unaligned
#   flag (0x8) clear. This is the shape 'bwa sampe' writes (#75).
# - 'supp': as 't75', plus a supplementary record for R1.
# - 'lone': an aligned R1 with no R2 record at all.
# - 'ffpp': a same-orientation (FF) pair flagged proper. 'samtools fixmate'
#   unflags it, so '--req_flg' rejects it after 'fixmate'.
# - 'xchr': a pair flagged proper whose mates map to different references.
#   'bwa sampe' writes such a pair when its mates fall on either side of a
#   chromosome boundary (https://github.com/lh3/bwa/issues/460). 'fixmate'
#   unflags it too.
# - 'lowq': a proper pair with one mate at MAPQ 0.
# - 'ffmq': as 'ffpp' but with both mates at MAPQ 0, so it fails both filters.
# - 'disc': a pair the aligner did not flag proper.
{
    write_sam_line '@HD' 'VN:1.6' 'SO:queryname'
    write_sam_line '@SQ' 'SN:chrS' 'LN:1000'
    write_sam_line '@SQ' 'SN:chrS2' 'LN:1000'

    write_sam_line \
        'lone' '97' 'chrS' '51' '60' '10M' \
        '=' '251' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'ffpp' '67' 'chrS' '601' '60' '10M' \
        '=' '701' '110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'ffpp' '131' 'chrS' '701' '60' '10M' \
        '=' '601' '-110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'pair' '99' 'chrS' '101' '60' '10M' \
        '=' '201' '110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'pair' '147' 'chrS' '201' '60' '10M' \
        '=' '101' '-110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'supp' '97' 'chrS' '401' '60' '10M' \
        '=' '401' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'supp' '181' 'chrS' '401' '0' '*' \
        '=' '401' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'supp' '2145' 'chrS' '801' '60' '10M' \
        '=' '401' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        't75' '97' 'chrS' '301' '60' '10M' \
        '=' '301' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        't75' '181' 'chrS' '301' '60' '*' \
        '=' '301' '0' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'xchr' '99' 'chrS' '951' '60' '10M' \
        'chrS2' '41' '100' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'xchr' '147' 'chrS2' '41' '60' '10M' \
        'chrS' '951' '-100' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'lowq' '99' 'chrS2' '101' '60' '10M' \
        '=' '201' '110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'lowq' '147' 'chrS2' '201' '0' '10M' \
        '=' '101' '-110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'ffmq' '67' 'chrS2' '301' '0' '10M' \
        '=' '401' '110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'ffmq' '131' 'chrS2' '401' '0' '10M' \
        '=' '301' '-110' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'disc' '97' 'chrS2' '501' '60' '10M' \
        '=' '901' '410' 'ACGTACGTAA' 'FFFFFFFFFF'

    write_sam_line \
        'disc' '145' 'chrS2' '901' '60' '10M' \
        '=' '501' '-410' 'ACGTACGTAA' 'FFFFFFFFFF'
} > "${sam_spl_pe}"

samtools quickcheck "${sam_spl_pe}"


# Write SAM records for the four files of a paired-end '--unal_mode separate'
# run. Then write Markdup 2's statistics. Together they test '.diag.tsv.gz' on
# its own. 'docs/design/align_fastqs_separate.md' describes the table. Each
# template stands for one case:
# - Main file:
#   + 'm1' is a pair with a secondary record.
#   + 'm2' is a pair that Markdup 2 marked as duplicates.
# - Side file:
#   + 'u_both' has both mates unaligned.
#   + 'u_one' has an unaligned R2 and an aligned R1 that Markdup 2 marked as a
#     duplicate.
#   + 'u_t75' has the #75 shape: an unaligned R2 and an aligned R1 whose
#     mate-unaligned flag (0x8) is clear.
# - Improper file (its primary records carry 'MC' as 'samtools fixmate -m'
#   writes it):
#   + 'i_xr' has both mates forward on different references.
#   + 'i_ff' has both mates forward.
#   + 'i_rr' has both mates reverse.
#   + 'i_rf' has its mates facing outward.
#   + 'i_dov' is dovetailed: its reverse mate starts before its forward mate,
#     and a deletion makes both end at the same base.
#   + 'i_dov_fe' is dovetailed the other way: both mates start at the same
#     base, and the forward mate ends after the reverse mate.
#   + 'i_q10' spans 510 bases and has one mate at MAPQ 10.
#   + 'i_q30' spans 210 bases. Both its mates are at MAPQ 30 (the threshold the
#     test uses), and it has a supplementary record at MAPQ 0.
# - Low-MAPQ file:
#   + 'q_low' has one mate at MAPQ 5 and a secondary record.
# - Statistics:
#   + 'all.markdup.txt.gz' counts 3 primary duplicate records (both records of
#     'm2' and the R1 of 'u_one').
#   + 'all_neg.markdup.txt.gz' holds totals these SAM files cannot produce. Its
#     duplicate total (0) is below the side file's one duplicate record, though
#     its primary total still leaves the main file an even count (2).
#   + 'all_odd.markdup.txt.gz' holds totals these SAM files cannot produce. Its
#     primary total leaves the main file an odd count (1).
mkdirs "${dir_dia}"

seq_dia="ACGTACGTAA"
qua_dia="FFFFFFFFFF"
mc_dia="MC:Z:10M"
{
    write_dia_header
    write_sam_line \
        'm1' '99' 'chrS' '101' '60' '10M' \
        '=' '201' '110' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'm1' '355' 'chrS' '151' '0' '10M' \
        '=' '201' '60' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'm1' '147' 'chrS' '201' '60' '10M' \
        '=' '101' '-110' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'm2' '1123' 'chrS' '301' '60' '10M' \
        '=' '401' '110' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'm2' '1171' 'chrS' '401' '60' '10M' \
        '=' '301' '-110' "${seq_dia}" "${qua_dia}"
} > "${dir_dia}/main.sam"

{
    write_dia_header
    write_sam_line \
        'u_one' '1097' 'chrS' '501' '60' '10M' \
        '=' '501' '0' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'u_one' '133' 'chrS' '501' '0' '*' \
        '=' '501' '0' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'u_t75' '97' 'chrS' '601' '60' '10M' \
        '=' '601' '0' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'u_t75' '181' 'chrS' '601' '0' '*' \
        '=' '601' '0' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'u_both' '77' '*' '0' '0' '*' '*' \
        '0' '0' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'u_both' '141' '*' '0' '0' '*' '*' \
        '0' '0' "${seq_dia}" "${qua_dia}"
} > "${dir_dia}/unal.sam"

{
    write_dia_header
    write_sam_line \
        'i_ff' '65' 'chrS' '101' '60' '10M' \
        '=' '201' '110' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_ff' '129' 'chrS' '201' '60' '10M' \
        '=' '101' '-110' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_rr' '113' 'chrS' '301' '60' '10M' \
        '=' '401' '110' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_rr' '177' 'chrS' '401' '60' '10M' \
        '=' '301' '-110' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_rf' '81' 'chrS' '501' '60' '10M' \
        '=' '601' '110' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_rf' '161' 'chrS' '601' '60' '10M' \
        '=' '501' '-110' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_q30' '97' 'chrS' '701' '30' '10M' \
        '=' '901' '210' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_q30' '2145' 'chrS' '801' '0' '10M' \
        '=' '901' '110' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'i_q30' '145' 'chrS' '901' '30' '10M' \
        '=' '701' '-210' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_xr' '65' 'chrS' '951' '60' '10M' \
        'chrS2' '41' '0' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_xr' '129' 'chrS2' '41' '60' '10M' \
        'chrS' '951' '0' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_q10' '97' 'chrS2' '101' '10' '10M' \
        '=' '601' '510' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_dov' '81' 'chrS2' '301' '60' '5M4D5M' \
        '=' '305' '14' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_dov' '161' 'chrS2' '305' '60' '10M' \
        '=' '301' '-14' "${seq_dia}" "${qua_dia}" 'MC:Z:5M4D5M'
    write_sam_line \
        'i_dov_fe' '97' 'chrS2' '401' '60' '5M4D5M' \
        '=' '401' '14' "${seq_dia}" "${qua_dia}" "${mc_dia}"
    write_sam_line \
        'i_dov_fe' '145' 'chrS2' '401' '60' '10M' \
        '=' '401' '-14' "${seq_dia}" "${qua_dia}" 'MC:Z:5M4D5M'
    write_sam_line \
        'i_q10' '145' 'chrS2' '601' '60' '10M' \
        '=' '101' '-510' "${seq_dia}" "${qua_dia}" "${mc_dia}"
} > "${dir_dia}/improp.sam"

{
    write_dia_header
    write_sam_line \
        'q_low' '99' 'chrS' '851' '5' '10M' \
        '=' '901' '60' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'q_low' '355' 'chrS' '871' '0' '10M' \
        '=' '901' '40' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'q_low' '147' 'chrS' '901' '60' '10M' \
        '=' '851' '-60' "${seq_dia}" "${qua_dia}"
} > "${dir_dia}/mapq.sam"

for nam in main unal improp mapq; do
    samtools quickcheck "${dir_dia}/${nam}.sam"
done


# Write SAM records with two read names for testing '_check_optical_names' on
# its own. 'A00123:8:HFLOWCELL:1:1101:1000:1000' carries flow-cell coordinates.
# 'A00123:8:HFLOWCELL:1:1101:x1000:1000' has the colons of one but a letter
# where x goes, so Samtools cannot read its coordinates.
{
    write_dia_header
    write_sam_line \
        'A00123:8:HFLOWCELL:1:1101:1000:1000' '0' 'chrS' '101' '60' '10M' \
        '*' '0' '0' "${seq_dia}" "${qua_dia}"
    write_sam_line \
        'A00123:8:HFLOWCELL:1:1101:x1000:1000' '0' 'chrS' '201' '60' '10M' \
        '*' '0' '0' "${seq_dia}" "${qua_dia}"
} > "${sam_opt}"

samtools quickcheck "${sam_opt}"


# Write the optical-duplicate sets for Step 4's '-d'. Illumina names end in
# 'tile:x:y'. The sets hold:
# - 'pe':
#   + an original on tile 1101.
#   + three reads 30, 2000, and 6000 pixels from it in x.
#   + a read on tile 1102.
# - 'se': the original and reads 30 and 6000 pixels away.
# - 'sra': SRA-style names (no coordinates).
# - 'hiseq': names with four colons.
# - 'umi': names with a UMI after y.
# - 'mix_first': two coordinate names and then an SRA-style name.
# - 'mix_last': an SRA-style name and then two coordinate names.
# - 'len_tile' and 'len_run': two names whose tile prefixes differ in length.
#   + 'len_tile': one tile has 5 digits.
#   + 'len_run': one run number is longer.
pfx_opt="LH00001:168:22ABCDEF:1:1101"
pfx_opt_tile="LH00001:168:22ABCDEF:1:1102"
pfx_opt_long="LH00001:168:22ABCDEF:1:11010"
pfx_opt_run="LH00001:1001:22ABCDEF:1:1101"

write_opt_set \
    pe pe 50 \
    "${pfx_opt}:10000:10000" \
    "${pfx_opt}:10030:10000" \
    "${pfx_opt}:12000:10000" \
    "${pfx_opt}:16000:10000" \
    "${pfx_opt_tile}:10000:10000"

write_opt_set \
    se se 600 \
    "${pfx_opt}:20000:20000" \
    "${pfx_opt}:20030:20000" \
    "${pfx_opt}:26000:20000"

write_opt_set \
    sra pe 50 \
    SRR1.1 SRR1.2 SRR1.3 SRR1.4 SRR1.5

write_opt_set \
    hiseq se 600 \
    "HWI-ST100:8:1101:20000:20000" \
    "HWI-ST100:8:1101:20030:20000"

write_opt_set \
    umi se 600 \
    "${pfx_opt}:20000:20000:ACGTACGT" \
    "${pfx_opt}:20030:20000:ACGTACGT"

write_opt_set \
    mix_first pe 50 \
    "${pfx_opt}:10000:10000" \
    "${pfx_opt}:10030:10000" \
    SRR1.3

write_opt_set \
    mix_last pe 50 \
    SRR1.1 \
    "${pfx_opt}:10030:10000" \
    "${pfx_opt}:10060:10000"

write_opt_set \
    len_tile pe 50 \
    "${pfx_opt}:10000:10000" \
    "${pfx_opt_long}:10030:10000"

write_opt_set \
    len_run pe 50 \
    "${pfx_opt}:10000:10000" \
    "${pfx_opt_run}:10030:10000"

# Write one single-end read of 50 'N's that aligns nowhere.
fq_opt_none="${dir_fq_se}/opt_none_se.atria.fastq"
arr_opt_tmp+=( "${fq_opt_none}.tmp" )
print_fq "${pfx_opt}:1:1" "$(printf 'N%.0s' {1..50})" > "${fq_opt_none}.tmp"
gzip_n "${fq_opt_none}.tmp" "${fq_opt_none}.gz"
rm_file "${dir_fix}" "${fq_opt_none}.tmp"

for ent in all:3:3 all_neg:0:3 all_odd:3:2; do
    IFS=':' read -r nam n_dup n_pri <<< "${ent}"
    printf '%s\n' \
        "DUPLICATE TOTAL: ${n_dup}" \
        "DUPLICATE PRIMARY TOTAL: ${n_pri}" \
        > "${dir_dia}/${nam}.markdup.txt"
    gzip_n "${dir_dia}/${nam}.markdup.txt" "${dir_dia}/${nam}.markdup.txt.gz"
    rm_file "${dir_fix}" "${dir_dia}/${nam}.markdup.txt"
done


# Write the inputs of 'test_align_fastqs_unaligned.sh': the tiny inputs plus
# reads absent from the tiny reference. The single-end input gains an unaligned
# read. The paired-end input gains an unaligned pair and a pair whose second
# mate is unaligned.
rm_files \
    "${dir_fix}" \
    "${fq_unl_se}" \
    "${fq_unl_r1}" \
    "${fq_unl_r2}"

seq_jnk_1="GGGGCCCCAAAATTTTGGGGCCCCAAAATT"
seq_jnk_2="CACACACAGTGTGTGTCACACACAGTGTGT"
seq_r1_tny="$(gzip -cd "${fq_r1_gz}" | sed -n 2p)"

{
    gzip -cd "${fq_se_gz}"
    print_fq jnk "${seq_jnk_1}"
} > "${fq_unl_se}"

{
    gzip -cd "${fq_r1_gz}"
    print_fq jnk "${seq_jnk_1}"
    print_fq hlf "${seq_r1_tny}"
} > "${fq_unl_r1}"

{
    gzip -cd "${fq_r2_gz}"
    print_fq jnk "${seq_jnk_2}"
    print_fq hlf "${seq_jnk_2}"
} > "${fq_unl_r2}"

# Write Bowtie 2 index files that exist but hold no index. They pass the index
# check, and alignment then fails.
for ext in 1 2 3 4 rev.1 rev.2; do
    printf '%s\n' "not an index" > "${idx_bad_bt2}.${ext}.bt2"
done

# Write two broken copies of the improper-pair records: one without the 'MC'
# tags of '10M' mates, and one without the first mate's primary record of
# 'i_rf'. The improper-pair program must stop on each.
sed 's/\tMC:Z:10M$//' "${dir_dia}/improp.sam" > "${sam_dia_no_mc}"
awk -F '\t' '!($1 == "i_rf" && $2 == 81)' "${dir_dia}/improp.sam" \
    > "${sam_dia_no_r1}"

# Write Step 1's split of the split-template records, as Step 1 makes it: under
# 'remove', complete aligned proper pairs; under 'separate', aligned records
# with the rest in Set U.
rm_files \
    "${dir_fix}" \
    "${bam_s1_rmv}" \
    "${bam_s1_sep}" \
    "${bam_s1_u}"

samtools view --no-PG -b -F 12 -f 2 -o "${bam_s1_rmv}" "${sam_spl_pe}"
samtools view --no-PG -b -F 12 \
    -U "${bam_s1_u}" \
    -o "${bam_s1_sep}" \
    "${sam_spl_pe}"


# Index each reference with 'samtools faidx' so that tests reading a reference
# for CRAM find its '.fai' and Samtools writes none beside the fixture.
rm_files \
    "${dir_fix}" \
    "${ref}.fai" \
    "${ref_rpt}.fai" \
    "${ref_tie}.fai" \
    "${ref_brg}.fai" \
    "${ref_par}.fai"

samtools faidx "${ref}"
samtools faidx "${ref_rpt}"
samtools faidx "${ref_tie}"
samtools faidx "${ref_brg}"
samtools faidx "${ref_par}"


# Remove stale pairs index files before regeneration.
rm_files \
    "${dir_fix}" \
    "${ref_par_bwa}.amb" \
    "${ref_par_bwa}.ann" \
    "${ref_par_bwa}.bwt" \
    "${ref_par_bwa}.pac" \
    "${ref_par_bwa}.sa" \
    "${ref_par_bm2}.0123" \
    "${ref_par_bm2}.amb" \
    "${ref_par_bm2}.ann" \
    "${ref_par_bm2}.bwt.2bit.64" \
    "${ref_par_bm2}.pac" \
    "${idx_par_bt2}.1.bt2" \
    "${idx_par_bt2}.2.bt2" \
    "${idx_par_bt2}.3.bt2" \
    "${idx_par_bt2}.4.bt2" \
    "${idx_par_bt2}.rev.1.bt2" \
    "${idx_par_bt2}.rev.2.bt2"

# Build the pairs BWA and bwa-mem2 indexes and then the Bowtie 2 index.
cp "${ref_par}" "${ref_par_bwa}"
cp "${ref_par}" "${ref_par_bm2}"

log_par="${dir_ref}/pairs-index.log"
if
    ! {
        bwa index "${ref_par_bwa}" \
            && bwa-mem2 index "${ref_par_bm2}" \
            && bowtie2-build "${ref_par}" "${idx_par_bt2}"
    } > "${log_par}" 2>&1
then
    cat "${log_par}" >&2
    exit 1
fi

rm_file "${dir_fix}" "${log_par}"

# Validate the pairs paired-end alignment path.
bwa mem "${ref_par_bwa}" "${fq_par_r1_gz}" "${fq_par_r2_gz}" \
    > /dev/null 2> /dev/null


# Write the thread reference and reads with 'make_thr.py'. Its docstring
# describes the data. Compress the reads with deterministic gzip metadata and
# index the reference.
python3 "${dir_scr}/make_thr.py" \
    --fil_ref "${ref_thr}" \
    --fil_r1 "${fq_thr_r1_tmp}" \
    --fil_r2 "${fq_thr_r2_tmp}"

gzip_n "${fq_thr_r1_tmp}" "${fq_thr_r1_gz}"
gzip_n "${fq_thr_r2_tmp}" "${fq_thr_r2_gz}"

rm_files \
    "${dir_fix}" \
    "${fq_thr_r1_tmp}" \
    "${fq_thr_r2_tmp}" \
    "${ref_thr}.fai" \
    "${ref_thr_bwa}.amb" \
    "${ref_thr_bwa}.ann" \
    "${ref_thr_bwa}.bwt" \
    "${ref_thr_bwa}.pac" \
    "${ref_thr_bwa}.sa" \
    "${idx_thr_bt2}.1.bt2" \
    "${idx_thr_bt2}.2.bt2" \
    "${idx_thr_bt2}.3.bt2" \
    "${idx_thr_bt2}.4.bt2" \
    "${idx_thr_bt2}.rev.1.bt2" \
    "${idx_thr_bt2}.rev.2.bt2"

samtools faidx "${ref_thr}"

# Build the thread BWA index and then the Bowtie 2 index. The Bowtie 2 index
# comes last because its final file is the runner's sentinel.
cp "${ref_thr}" "${ref_thr_bwa}"

log_thr="${dir_ref}/thr-index.log"
if
    ! {
        bwa index "${ref_thr_bwa}" \
            && bowtie2-build "${ref_thr}" "${idx_thr_bt2}"
    } > "${log_thr}" 2>&1
then
    cat "${log_thr}" >&2
    exit 1
fi

rm_file "${dir_fix}" "${log_thr}"


succeed "generated align-fastqs fixtures under '${dir_fix}'."
