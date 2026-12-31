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


# Generate one sorted SE BAM fixture with a known alignment count.
function write_fixture_bam_se() {
    local sam="${1:-}"
    local bam="${2:-}"
    local pfx="${3:-read}"
    local num="${4:-}"
    local idx pos

    {
        write_sam_line '@HD' 'VN:1.6' 'SO:coordinate'
        write_sam_line '@SQ' 'SN:I' 'LN:100'

        for (( idx = 1; idx <= num; idx++ )); do
            pos=$(( 1 + ( idx - 1 ) * 10 ))

            write_sam_line \
                "${pfx}_${idx}" '0' 'I' "${pos}" '60' '10M' \
                '*' '0' '0' 'ACGTACGTAA' 'FFFFFFFFFF'
        done
    } > "${sam}"

    samtools view -bS "${sam}" | samtools sort -o "${bam}"
    samtools index "${bam}"
}


# Generate one sorted PE BAM fixture with a known fragment count.
function write_fixture_bam_pe() {
    local sam="${1:-}"
    local bam="${2:-}"
    local pfx="${3:-read}"
    local num="${4:-}"
    local chr="${5:-I}"
    local idx pos mate_pos tlen

    {
        write_sam_line '@HD' 'VN:1.6' 'SO:coordinate'
        write_sam_line '@SQ' "SN:${chr}" 'LN:100'

        for (( idx = 1; idx <= num; idx++ )); do
            pos=$(( 1 + ( idx - 1 ) * 20 ))
            mate_pos=$(( pos + 10 ))
            tlen=20

            write_sam_line \
                "${pfx}_${idx}" '99' "${chr}" "${pos}" '60' '10M' \
                '=' "${mate_pos}" "${tlen}" 'ACGTACGTAA' 'FFFFFFFFFF'

            write_sam_line \
                "${pfx}_${idx}" '147' "${chr}" "${mate_pos}" '60' '10M' \
                '=' "${pos}" "-${tlen}" 'ACGTACGTAA' 'FFFFFFFFFF'
        done
    } > "${sam}"

    samtools view -bS "${sam}" | samtools sort -o "${bam}"
    samtools index "${bam}"
}


# Generate one reference-backed CRAM fixture from a BAM fixture.
function write_cram_fixture() {
    local bam="${1:-}"
    local cram="${2:-}"
    local ref_fa="${3:-}"

    samtools view -C -T "${ref_fa}" -o "${cram}" "${bam}"
    samtools index "${cram}"
}


# Define fixture directories and scaling-factor part-file paths.
dir_ref="${dir_fix}/reference"
dir_sam="${dir_fix}/sam"
dir_sam_se="${dir_sam}/se"
dir_bam="${dir_fix}/bam"
dir_bam_se="${dir_bam}/se"
dir_sam_pe="${dir_sam}/pe"
dir_bam_pe="${dir_bam}/pe"
dir_cram="${dir_fix}/cram"
dir_cram_se="${dir_cram}/se"
dir_cram_pe="${dir_cram}/pe"
dir_prt="${dir_fix}/parts"
dir_met="${dir_fix}/metadata"
dir_cfg="${dir_fix}/config"
dir_tbl_rel="${dir_fix}/table/relativize"
dir_tbl_hdr="${dir_fix}/table/write_header"
dir_tbl_msk="${dir_fix}/table/mask"
dir_msk="${dir_fix}/mask"

tbl_rel_spk="${dir_tbl_rel}/spike.tsv"
tbl_rel_siq="${dir_tbl_rel}/siq.tsv"
tbl_rel_no_scl="${dir_tbl_rel}/missing_scaling.tsv"
tbl_rel_no_smp="${dir_tbl_rel}/missing_sample.tsv"
tbl_rel_spk_gz="${dir_tbl_rel}/spike.tsv.gz"
tbl_rel_rag="${dir_tbl_rel}/ragged.tsv"
tbl_rel_in="${dir_tbl_rel}/input_only.tsv"
tbl_rel_qt="${dir_tbl_rel}/quote_sample.tsv"
tbl_rel_scl="${dir_tbl_rel}/has_scaled.tsv"
tbl_hdr_siq="${dir_tbl_hdr}/siq_row.tsv"
tbl_hdr_spk="${dir_tbl_hdr}/spike_row.tsv"
tbl_hdr_spk_hdr="${dir_tbl_hdr}/spike_headered.tsv"

dir_bam_plc="${dir_fix}/bam/placeholder"
plc_hho1="${dir_bam_plc}/IP_WT_G1_Hho1_6336.sc.bam"
plc_hho1_bad="${dir_bam_plc}/IP_WT_G1_Hho1_9999.sc.bam"
plc_extra="${dir_bam_plc}/IP_WT_G1_HU_Hho1_6336.sc.bam"
plc_p857="${dir_bam_plc}/IP_HeLa_DMSO_H3K18ac_rep1.hs.bam"

bam_rec="${dir_bam}/prior_record.bam"
cram_rec="${dir_cram}/prior_record.cram"
hdr_rec="${dir_bam}/prior_record.header.sam"

dir_tool="${dir_fix}/tool"
fil_args_py="${dir_tool}/print_args.py"

ref_fa="${dir_ref}/tiny.fa"

sam_se_mip_0="${dir_sam_se}/IP_WT_log_Brn1_rep1.sc.sam"
sam_se_mip_1="${dir_sam_se}/IP_WT_log_Brn1_rep2.sc.sam"
sam_se_min_0="${dir_sam_se}/in_WT_log_Brn1_rep1.sc.sam"
sam_se_min_1="${dir_sam_se}/in_WT_log_Brn1_rep2.sc.sam"
sam_se_sip_0="${dir_sam_se}/IP_WT_log_Brn1_rep1.sp.sam"
sam_se_sip_1="${dir_sam_se}/IP_WT_log_Brn1_rep2.sp.sam"
sam_se_sin_0="${dir_sam_se}/in_WT_log_Brn1_rep1.sp.sam"
sam_se_sin_1="${dir_sam_se}/in_WT_log_Brn1_rep2.sp.sam"

bam_se_mip_0="${dir_bam_se}/IP_WT_log_Brn1_rep1.sc.bam"
bam_se_mip_1="${dir_bam_se}/IP_WT_log_Brn1_rep2.sc.bam"
bam_se_min_0="${dir_bam_se}/in_WT_log_Brn1_rep1.sc.bam"
bam_se_min_1="${dir_bam_se}/in_WT_log_Brn1_rep2.sc.bam"
bam_se_sip_0="${dir_bam_se}/IP_WT_log_Brn1_rep1.sp.bam"
bam_se_sip_1="${dir_bam_se}/IP_WT_log_Brn1_rep2.sp.bam"
bam_se_sin_0="${dir_bam_se}/in_WT_log_Brn1_rep1.sp.bam"
bam_se_sin_1="${dir_bam_se}/in_WT_log_Brn1_rep2.sp.bam"

sam_pe_mip_0="${dir_sam_pe}/IP_WT_G1_Hho1_6336.sc.sam"
sam_pe_mip_1="${dir_sam_pe}/IP_WT_G1_Hho1_6337.sc.sam"
sam_pe_min_0="${dir_sam_pe}/in_WT_G1_Hho1_6336.sc.sam"
sam_pe_min_1="${dir_sam_pe}/in_WT_G1_Hho1_6337.sc.sam"
sam_pe_sip_0="${dir_sam_pe}/IP_WT_G1_Hho1_6336.sp.sam"
sam_pe_sip_1="${dir_sam_pe}/IP_WT_G1_Hho1_6337.sp.sam"
sam_pe_sin_0="${dir_sam_pe}/in_WT_G1_Hho1_6336.sp.sam"
sam_pe_sin_1="${dir_sam_pe}/in_WT_G1_Hho1_6337.sp.sam"

bam_pe_mip_0="${dir_bam_pe}/IP_WT_G1_Hho1_6336.sc.bam"
bam_pe_mip_1="${dir_bam_pe}/IP_WT_G1_Hho1_6337.sc.bam"
bam_pe_min_0="${dir_bam_pe}/in_WT_G1_Hho1_6336.sc.bam"
bam_pe_min_1="${dir_bam_pe}/in_WT_G1_Hho1_6337.sc.bam"
bam_pe_mip_hu_0="${dir_bam_pe}/IP_WT_G1_HU_Hho1_6336.sc.bam"
bam_pe_mip_hu_1="${dir_bam_pe}/IP_WT_G1_HU_Hho1_6337.sc.bam"
bam_pe_min_hu_0="${dir_bam_pe}/in_WT_G1_HU_Hho1_6336.sc.bam"
bam_pe_min_hu_1="${dir_bam_pe}/in_WT_G1_HU_Hho1_6337.sc.bam"
bam_pe_sip_0="${dir_bam_pe}/IP_WT_G1_Hho1_6336.sp.bam"
bam_pe_sip_1="${dir_bam_pe}/IP_WT_G1_Hho1_6337.sp.bam"
bam_pe_sin_0="${dir_bam_pe}/in_WT_G1_Hho1_6336.sp.bam"
bam_pe_sin_1="${dir_bam_pe}/in_WT_G1_Hho1_6337.sp.bam"

cram_se_mip_0="${dir_cram_se}/IP_WT_log_Brn1_rep1.sc.cram"
cram_se_mip_1="${dir_cram_se}/IP_WT_log_Brn1_rep2.sc.cram"
cram_se_min_0="${dir_cram_se}/in_WT_log_Brn1_rep1.sc.cram"
cram_se_min_1="${dir_cram_se}/in_WT_log_Brn1_rep2.sc.cram"
cram_se_sip_0="${dir_cram_se}/IP_WT_log_Brn1_rep1.sp.cram"
cram_se_sip_1="${dir_cram_se}/IP_WT_log_Brn1_rep2.sp.cram"
cram_se_sin_0="${dir_cram_se}/in_WT_log_Brn1_rep1.sp.cram"
cram_se_sin_1="${dir_cram_se}/in_WT_log_Brn1_rep2.sp.cram"

cram_pe_mip_0="${dir_cram_pe}/IP_WT_G1_Hho1_6336.sc.cram"
cram_pe_mip_1="${dir_cram_pe}/IP_WT_G1_Hho1_6337.sc.cram"
cram_pe_min_0="${dir_cram_pe}/in_WT_G1_Hho1_6336.sc.cram"
cram_pe_min_1="${dir_cram_pe}/in_WT_G1_Hho1_6337.sc.cram"
cram_pe_mip_hu_0="${dir_cram_pe}/IP_WT_G1_HU_Hho1_6336.sc.cram"
cram_pe_mip_hu_1="${dir_cram_pe}/IP_WT_G1_HU_Hho1_6337.sc.cram"
cram_pe_min_hu_0="${dir_cram_pe}/in_WT_G1_HU_Hho1_6336.sc.cram"
cram_pe_min_hu_1="${dir_cram_pe}/in_WT_G1_HU_Hho1_6337.sc.cram"
cram_pe_sip_0="${dir_cram_pe}/IP_WT_G1_Hho1_6336.sp.cram"
cram_pe_sip_1="${dir_cram_pe}/IP_WT_G1_Hho1_6337.sp.cram"
cram_pe_sin_0="${dir_cram_pe}/in_WT_G1_Hho1_6336.sp.cram"
cram_pe_sin_1="${dir_cram_pe}/in_WT_G1_Hho1_6337.sp.cram"

spk_0="${dir_prt}/example_scaling_factors.spike.tsv.part.000000"
spk_2="${dir_prt}/example_scaling_factors.spike.tsv.part.000002"
siq_0="${dir_prt}/example_scaling_factors.siq.tsv.part.000000"
siq_2="${dir_prt}/example_scaling_factors.siq.tsv.part.000002"
bad_fld="${dir_prt}/malformed_scaling_factors.spike.tsv.part.000003"
bad_hdr="${dir_prt}/header_scaling_factors.spike.tsv.part.000004"
dup_idx_a="${dir_prt}/duplicate_index_A.spike.tsv.part.000005"
dup_idx_b="${dir_prt}/duplicate_index_B.spike.tsv.part.000005"
sam_pe_sip_msk="${dir_sam_pe}/IP_mask.sp.sam"
sam_pe_sin_msk="${dir_sam_pe}/in_mask.sp.sam"
bam_pe_sip_msk="${dir_bam_pe}/IP_mask.sp.bam"
bam_pe_sin_msk="${dir_bam_pe}/in_mask.sp.bam"
msk_main="${dir_msk}/main.bed"
msk_both="${dir_msk}/both.bed"
msk_empty="${dir_msk}/empty.bed"
msk_se="${dir_msk}/first_read.bed"
siz_both="${dir_msk}/both.sizes"
spk_msk_0="${dir_prt}/masked.spike.tsv.part.000000"
spk_msk_1="${dir_prt}/masked.spike.tsv.part.000001"
spk_msk_2="${dir_prt}/masked_other.spike.tsv.part.000002"
spk_msk_bad="${dir_prt}/masked_short_digest.spike.tsv.part.000003"
siq_msk_0="${dir_prt}/masked.siq.tsv.part.000000"
siq_msk_1="${dir_prt}/masked.siq.tsv.part.000001"
siq_msk_bad="${dir_prt}/masked_no_volume.siq.tsv.part.000002"
tbl_msk="${dir_tbl_msk}/masked.tsv"
tbl_msk_two="${dir_tbl_msk}/two_masks.tsv"
tbl_msk_part="${dir_tbl_msk}/masked_and_unmasked.tsv"
tbl_msk_col="${dir_tbl_msk}/no_mode.tsv"
met_siq="${dir_met}/measurements_siqchip.tsv"
met_siq_gz="${dir_met}/measurements_siqchip.tsv.gz"
met_siq_lib="${dir_met}/measurements_siqchip_lib_volume.tsv"
met_siq_lib_one="${dir_met}/measurements_siqchip_lib_volume_one_sided.tsv"
met_siq_lib_zero="${dir_met}/measurements_siqchip_lib_volume_zero.tsv"
met_siq_mis="${dir_met}/measurements_siqchip_missing_required.tsv"
met_siq_dup="${dir_met}/measurements_siqchip_duplicate_match.tsv"
met_siq_pre="${dir_met}/measurements_siqchip_precomputed.tsv"
met_siq_non="${dir_met}/measurements_siqchip_no_length.tsv"
cfg_map="${dir_cfg}/parse_metadata_siqchip_field_to_column.yml"
cfg_bad="${dir_cfg}/parse_metadata_siqchip_malformed.yml"

env_req="env_protocol"


# Require the project environment and Samtools for alignment fixtures.
require_env "${env_req}" "for calculate-scaling-factor fixtures."
require_cmd samtools "in '${env_req}' to generate BAM/CRAM fixtures."
require_cmd gzip "in '${env_req}' to generate compressed metadata fixtures."

# Create fixture output directories.
mkdirs \
    "${dir_ref}" \
    "${dir_sam}" \
    "${dir_sam_se}" \
    "${dir_bam}" \
    "${dir_bam_se}" \
    "${dir_sam_pe}" \
    "${dir_bam_pe}" \
    "${dir_cram_se}" \
    "${dir_cram_pe}" \
    "${dir_prt}" \
    "${dir_met}" \
    "${dir_cfg}" \
    "${dir_tbl_rel}" \
    "${dir_tbl_hdr}" \
    "${dir_tbl_msk}" \
    "${dir_msk}" \
    "${dir_tool}" \
    "${dir_bam_plc}"


# Write and index the tiny reference used for CRAM fixtures.
cat > "${ref_fa}" << EOM
>I
ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
EOM

samtools faidx "${ref_fa}"

# Generate role-specific SE BAM fixtures with known alignment counts.
write_fixture_bam_se "${sam_se_mip_0}" "${bam_se_mip_0}" mip_A 3
write_fixture_bam_se "${sam_se_mip_1}" "${bam_se_mip_1}" mip_B 2
write_fixture_bam_se "${sam_se_min_0}" "${bam_se_min_0}" min_A 2
write_fixture_bam_se "${sam_se_min_1}" "${bam_se_min_1}" min_B 3
write_fixture_bam_se "${sam_se_sip_0}" "${bam_se_sip_0}" sip_A 1
write_fixture_bam_se "${sam_se_sip_1}" "${bam_se_sip_1}" sip_B 2
write_fixture_bam_se "${sam_se_sin_0}" "${bam_se_sin_0}" sin_A 2
write_fixture_bam_se "${sam_se_sin_1}" "${bam_se_sin_1}" sin_B 1

# Generate role-specific PE BAM fixtures with matching fragment counts.
write_fixture_bam_pe "${sam_pe_mip_0}" "${bam_pe_mip_0}" mip_A 3
write_fixture_bam_pe "${sam_pe_mip_1}" "${bam_pe_mip_1}" mip_B 2
write_fixture_bam_pe "${sam_pe_min_0}" "${bam_pe_min_0}" min_A 2
write_fixture_bam_pe "${sam_pe_min_1}" "${bam_pe_min_1}" min_B 3
write_fixture_bam_pe "${sam_pe_sip_0}" "${bam_pe_sip_0}" sip_A 1
write_fixture_bam_pe "${sam_pe_sip_1}" "${bam_pe_sip_1}" sip_B 2
write_fixture_bam_pe "${sam_pe_sin_0}" "${bam_pe_sin_0}" sin_A 2
write_fixture_bam_pe "${sam_pe_sin_1}" "${bam_pe_sin_1}" sin_B 1

# Generate PE spike-in BAM fixtures with a chromosome that the main ones lack.
write_fixture_bam_pe "${sam_pe_sip_msk}" "${bam_pe_sip_msk}" sip_M 3 SP_I
write_fixture_bam_pe "${sam_pe_sin_msk}" "${bam_pe_sin_msk}" sin_M 2 SP_I

# Write a mask of the main species, one of both species, one without a row, one
# that covers the first SE read, and the sizes of both species. The first row
# of the main species covers the first PE fragment, and the second cuts the
# second fragment and covers the third.
{
    write_tsv_row 'I' '0' '20'
    write_tsv_row 'I' '35' '60'
} > "${msk_main}"

{
    cat "${msk_main}"
    write_tsv_row 'SP_I' '0' '20'
} > "${msk_both}"

: > "${msk_empty}"
write_tsv_row 'I' '0' '10' > "${msk_se}"

{
    write_tsv_row 'I' '100'
    write_tsv_row 'SP_I' '100'
} > "${siz_both}"

# Duplicate PE main-alignment fixtures under treatment-aware siQ basenames.
cp "${bam_pe_mip_0}"     "${bam_pe_mip_hu_0}"
cp "${bam_pe_mip_0}.bai" "${bam_pe_mip_hu_0}.bai"
cp "${bam_pe_mip_1}"     "${bam_pe_mip_hu_1}"
cp "${bam_pe_mip_1}.bai" "${bam_pe_mip_hu_1}.bai"
cp "${bam_pe_min_0}"     "${bam_pe_min_hu_0}"
cp "${bam_pe_min_0}.bai" "${bam_pe_min_hu_0}.bai"
cp "${bam_pe_min_1}"     "${bam_pe_min_hu_1}"
cp "${bam_pe_min_1}.bai" "${bam_pe_min_hu_1}.bai"

# Generate SE and PE CRAM fixtures from the role-specific BAM fixtures.
write_cram_fixture "${bam_se_mip_0}" "${cram_se_mip_0}" "${ref_fa}"
write_cram_fixture "${bam_se_mip_1}" "${cram_se_mip_1}" "${ref_fa}"
write_cram_fixture "${bam_se_min_0}" "${cram_se_min_0}" "${ref_fa}"
write_cram_fixture "${bam_se_min_1}" "${cram_se_min_1}" "${ref_fa}"
write_cram_fixture "${bam_se_sip_0}" "${cram_se_sip_0}" "${ref_fa}"
write_cram_fixture "${bam_se_sip_1}" "${cram_se_sip_1}" "${ref_fa}"
write_cram_fixture "${bam_se_sin_0}" "${cram_se_sin_0}" "${ref_fa}"
write_cram_fixture "${bam_se_sin_1}" "${cram_se_sin_1}" "${ref_fa}"

write_cram_fixture "${bam_pe_mip_0}" "${cram_pe_mip_0}" "${ref_fa}"
write_cram_fixture "${bam_pe_mip_1}" "${cram_pe_mip_1}" "${ref_fa}"
write_cram_fixture "${bam_pe_min_0}" "${cram_pe_min_0}" "${ref_fa}"
write_cram_fixture "${bam_pe_min_1}" "${cram_pe_min_1}" "${ref_fa}"
write_cram_fixture "${bam_pe_mip_hu_0}" "${cram_pe_mip_hu_0}" "${ref_fa}"
write_cram_fixture "${bam_pe_mip_hu_1}" "${cram_pe_mip_hu_1}" "${ref_fa}"
write_cram_fixture "${bam_pe_min_hu_0}" "${cram_pe_min_hu_0}" "${ref_fa}"
write_cram_fixture "${bam_pe_min_hu_1}" "${cram_pe_min_hu_1}" "${ref_fa}"
write_cram_fixture "${bam_pe_sip_0}" "${cram_pe_sip_0}" "${ref_fa}"
write_cram_fixture "${bam_pe_sip_1}" "${cram_pe_sip_1}" "${ref_fa}"
write_cram_fixture "${bam_pe_sin_0}" "${cram_pe_sin_0}" "${ref_fa}"
write_cram_fixture "${bam_pe_sin_1}" "${cram_pe_sin_1}" "${ref_fa}"

samtools quickcheck \
    "${bam_se_mip_0}" \
    "${bam_se_mip_1}" \
    "${bam_se_min_0}" \
    "${bam_se_min_1}" \
    "${bam_se_sip_0}" \
    "${bam_se_sip_1}" \
    "${bam_se_sin_0}" \
    "${bam_se_sin_1}" \
    "${bam_pe_mip_0}" \
    "${bam_pe_mip_1}" \
    "${bam_pe_min_0}" \
    "${bam_pe_min_1}" \
    "${bam_pe_mip_hu_0}" \
    "${bam_pe_mip_hu_1}" \
    "${bam_pe_min_hu_0}" \
    "${bam_pe_min_hu_1}" \
    "${bam_pe_sip_0}" \
    "${bam_pe_sip_1}" \
    "${bam_pe_sin_0}" \
    "${bam_pe_sin_1}" \
    "${cram_se_mip_0}" \
    "${cram_se_mip_1}" \
    "${cram_se_min_0}" \
    "${cram_se_min_1}" \
    "${cram_se_sip_0}" \
    "${cram_se_sip_1}" \
    "${cram_se_sin_0}" \
    "${cram_se_sin_1}" \
    "${cram_pe_mip_0}" \
    "${cram_pe_mip_1}" \
    "${cram_pe_min_0}" \
    "${cram_pe_min_1}" \
    "${cram_pe_mip_hu_0}" \
    "${cram_pe_mip_hu_1}" \
    "${cram_pe_min_hu_0}" \
    "${cram_pe_min_hu_1}" \
    "${cram_pe_sip_0}" \
    "${cram_pe_sip_1}" \
    "${cram_pe_sin_0}" \
    "${cram_pe_sin_1}"

for idx in \
    "${bam_se_mip_0}.bai" \
    "${bam_se_mip_1}.bai" \
    "${bam_se_min_0}.bai" \
    "${bam_se_min_1}.bai" \
    "${bam_se_sip_0}.bai" \
    "${bam_se_sip_1}.bai" \
    "${bam_se_sin_0}.bai" \
    "${bam_se_sin_1}.bai" \
    "${bam_pe_mip_0}.bai" \
    "${bam_pe_mip_1}.bai" \
    "${bam_pe_min_0}.bai" \
    "${bam_pe_min_1}.bai" \
    "${bam_pe_mip_hu_0}.bai" \
    "${bam_pe_mip_hu_1}.bai" \
    "${bam_pe_min_hu_0}.bai" \
    "${bam_pe_min_hu_1}.bai" \
    "${bam_pe_sip_0}.bai" \
    "${bam_pe_sip_1}.bai" \
    "${bam_pe_sin_0}.bai" \
    "${bam_pe_sin_1}.bai"
do
    [[ -s "${idx}" ]] || die "BAM index missing or empty: '${idx}'."
done

for idx in \
    "${cram_se_mip_0}.crai" \
    "${cram_se_mip_1}.crai" \
    "${cram_se_min_0}.crai" \
    "${cram_se_min_1}.crai" \
    "${cram_se_sip_0}.crai" \
    "${cram_se_sip_1}.crai" \
    "${cram_se_sin_0}.crai" \
    "${cram_se_sin_1}.crai" \
    "${cram_pe_mip_0}.crai" \
    "${cram_pe_mip_1}.crai" \
    "${cram_pe_min_0}.crai" \
    "${cram_pe_min_1}.crai" \
    "${cram_pe_mip_hu_0}.crai" \
    "${cram_pe_mip_hu_1}.crai" \
    "${cram_pe_min_hu_0}.crai" \
    "${cram_pe_min_hu_1}.crai" \
    "${cram_pe_sip_0}.crai" \
    "${cram_pe_sip_1}.crai" \
    "${cram_pe_sin_0}.crai" \
    "${cram_pe_sin_1}.crai"
do
    [[ -s "${idx}" ]] || die "CRAM index missing or empty: '${idx}'."
done


# Copy the paired-end IP BAM, add the line '@CO pipeline: chain=align_fastqs'
# after its header, and write a CRAM copy of it. The record test checks that a
# later step adds its own lines after this one.
rm_files \
    "${dir_fix}" \
    "${bam_rec}" \
    "${cram_rec}" \
    "${hdr_rec}"

{
    samtools view -H --no-PG "${bam_pe_mip_0}"
    printf '@CO\tpipeline: chain=align_fastqs\n'
} > "${hdr_rec}"
samtools reheader "${hdr_rec}" "${bam_pe_mip_0}" > "${bam_rec}"
samtools view -C -T "${ref_fa}" -o "${cram_rec}" "${bam_rec}"
rm_file "${dir_fix}" "${hdr_rec}"


# Install a stand-in for the Python BAM-to-BED converter that writes the
# arguments it was given to its '--fil_out', so a test can see what a caller
# passed it.
rm_file "${dir_fix}" "${fil_args_py}"
cp "${dir_scr}/stub_print_args.py" "${fil_args_py}"


# Remove stale generated fixture outputs. Broad metadata/config cleanup clears
# ignored legacy parser fixtures from earlier generator versions.
rm_files \
    "${dir_fix}" \
    "${spk_0}" \
    "${spk_2}" \
    "${siq_0}" \
    "${siq_2}" \
    "${bad_fld}" \
    "${bad_hdr}" \
    "${dup_idx_a}" \
    "${dup_idx_b}" \
    "${tbl_rel_spk}" \
    "${tbl_rel_siq}" \
    "${tbl_rel_no_scl}" \
    "${tbl_rel_no_smp}" \
    "${tbl_rel_spk_gz}" \
    "${tbl_rel_rag}" \
    "${tbl_rel_in}" \
    "${tbl_rel_qt}" \
    "${tbl_rel_scl}" \
    "${tbl_hdr_siq}" \
    "${tbl_hdr_spk}" \
    "${tbl_hdr_spk_hdr}" \
    "${spk_msk_0}" \
    "${spk_msk_1}" \
    "${spk_msk_2}" \
    "${spk_msk_bad}" \
    "${siq_msk_0}" \
    "${siq_msk_1}" \
    "${siq_msk_bad}" \
    "${tbl_msk}" \
    "${tbl_msk_two}" \
    "${tbl_msk_part}" \
    "${tbl_msk_col}" \
    "${plc_hho1}" \
    "${plc_hho1_bad}" \
    "${plc_extra}" \
    "${plc_p857}"

rm -f -- \
    "${dir_met}"/measurements_siqchip*.tsv \
    "${dir_met}"/measurements_siqchip.tsv.gz \
    "${dir_cfg}"/parse_metadata_siqchip*.yml


# Write realistic spike-in scaling-factor part files.
write_tsv_row \
    '/path/to/IP_WT_G1_Hho1_6336.sc.bam' \
    '/path/to/IP_WT_G1_Hho1_6336.sp.bam' \
    '/path/to/in_WT_G1_Hho1_6336.sc.bam' \
    '/path/to/in_WT_G1_Hho1_6336.sp.bam' \
    '2.081558847888101748679901' \
    'chiprx_alpha_ratio' \
    '13492920' '217340' '12851824' '452406' \
    > "${spk_0}"

write_tsv_row \
    '/path/to/IP_WT_G1_Hho1_6337.sc.bam' \
    '/path/to/IP_WT_G1_Hho1_6337.sp.bam' \
    '/path/to/in_WT_G1_Hho1_6337.sc.bam' \
    '/path/to/in_WT_G1_Hho1_6337.sp.bam' \
    '2.898996981538645822951139' \
    'chiprx_alpha_ratio' \
    '13655994' '116947' '12030091' '339029' \
    > "${spk_2}"

# Write realistic siQ-ChIP scaling-factor part files.
write_tsv_row \
    '/path/to/IP_WT_G1_Hho1_6336.sc.bam' \
    '/path/to/in_WT_G1_Hho1_6336.sc.bam' \
    '0.0023106316806475436' \
    '6nd' \
    '2.7' '72.5' '300' '20' \
    '13492920' '12851824' '227.009' '197.186' 'NA' 'NA' \
    > "${siq_0}"

write_tsv_row \
    '/path/to/IP_WT_G1_Hho1_6337.sc.bam' \
    '/path/to/in_WT_G1_Hho1_6337.sc.bam' \
    '0.003816492180174805' \
    '6nd' \
    '5' '81.1' '300' '20' \
    '13655994' '12030091' '230.767' '199.994' 'NA' 'NA' \
    > "${siq_2}"

# Write one malformed part file for negative validation.
write_tsv_row \
    '/path/to/IP_WT_G1_bad.sc.bam' \
    '/path/to/IP_WT_G1_bad.sp.bam' \
    > "${bad_fld}"

# Write one header-looking part file for negative validation.
write_tsv_row \
    'main_ip' \
    'spike_ip' \
    'main_in' \
    'spike_in' \
    'spike' \
    'coef' \
    'num_mp' \
    'num_sp' \
    'num_mn' \
    'num_sn' \
    > "${bad_hdr}"

# Write duplicate-index part files for negative validation.
write_tsv_row \
    '/path/to/IP_WT_G1_dupA.sc.bam' \
    '/path/to/IP_WT_G1_dupA.sp.bam' \
    '/path/to/in_WT_G1_dupA.sc.bam' \
    '/path/to/in_WT_G1_dupA.sp.bam' \
    '1.25' \
    'chiprx_alpha_ratio' \
    '100' '80' '200' '64' \
    > "${dup_idx_a}"

write_tsv_row \
    '/path/to/IP_WT_G1_dupB.sc.bam' \
    '/path/to/IP_WT_G1_dupB.sp.bam' \
    '/path/to/in_WT_G1_dupB.sc.bam' \
    '/path/to/in_WT_G1_dupB.sp.bam' \
    '0.75' \
    'chiprx_alpha_ratio' \
    '100' '60' '200' '80' \
    > "${dup_idx_b}"

# Write part files made under a mask: rows that end in its digest and its mode.
# One names another mask, one has a digest of 63 digits, and one has no library
# volumes, which a masked siQ-ChIP row always has.
sha_a="$(printf 'a%.0s' {1..64})"
sha_b="$(printf 'b%.0s' {1..64})"

write_tsv_row \
    'IP_1.sc.bam' 'IP_1.sp.bam' 'in_1.sc.bam' 'in_1.sp.bam' \
    '2' 'chiprx_alpha_ratio' '30' '10' '40' '20' \
    "${sha_a}" 'clip' \
    > "${spk_msk_0}"

write_tsv_row \
    'IP_2.sc.bam' 'IP_2.sp.bam' 'in_2.sc.bam' 'in_2.sp.bam' \
    '4' 'chiprx_alpha_ratio' '30' '10' '40' '40' \
    "${sha_a}" 'clip' \
    > "${spk_msk_1}"

write_tsv_row \
    'IP_3.sc.bam' 'IP_3.sp.bam' 'in_3.sc.bam' 'in_3.sp.bam' \
    '8' 'chiprx_alpha_ratio' '30' '10' '40' '80' \
    "${sha_b}" 'clip' \
    > "${spk_msk_2}"

write_tsv_row \
    'IP_4.sc.bam' 'IP_4.sp.bam' 'in_4.sc.bam' 'in_4.sp.bam' \
    '2' 'chiprx_alpha_ratio' '30' '10' '40' '20' \
    "${sha_a%a}" 'clip' \
    > "${spk_msk_bad}"

write_tsv_row \
    'IP_1.sc.bam' 'in_1.sc.bam' '0.5' '6nd' \
    '2.7' '72.5' '300' '20' '30' '40' '200' '180' 'NA' 'NA' \
    "${sha_a}" 'clip' \
    > "${siq_msk_0}"

write_tsv_row \
    'IP_2.sc.bam' 'in_2.sc.bam' '0.7' '6nd' \
    '2.7' '72.5' '300' '20' '30' '40' '200' '180' '5' '6' \
    "${sha_a}" 'clip' \
    > "${siq_msk_1}"

write_tsv_row \
    'IP_3.sc.bam' 'in_3.sc.bam' '0.5' '6nd' \
    '2.7' '72.5' '300' '20' '30' '40' '200' '180' \
    "${sha_a}" 'clip' \
    > "${siq_msk_bad}"

# Write coefficient tables made under a mask, for the two commands that read
# such a table: one mask, two masks, a row without a mask, and no mode.
arr_msk_hdr=( 'sample' 'spike' 's' 'alpha_rxinput' 'alpha_ip' 'alpha_in' )

{
    write_tsv_row "${arr_msk_hdr[@]}" 'mask_sha256' 'mode'
    write_tsv_row 'IP_a' '2' '1' '2' '4' '8' "${sha_a}" 'clip'
    write_tsv_row 'IP_b' '4' '2' '4' '8' '16' "${sha_a}" 'clip'
} > "${tbl_msk}"

{
    write_tsv_row "${arr_msk_hdr[@]}" 'mask_sha256' 'mode'
    write_tsv_row 'IP_a' '2' '1' '2' '4' '8' "${sha_a}" 'clip'
    write_tsv_row 'IP_b' '4' '2' '4' '8' '16' "${sha_b}" 'clip'
} > "${tbl_msk_two}"

{
    write_tsv_row "${arr_msk_hdr[@]}" 'mask_sha256' 'mode'
    write_tsv_row 'IP_a' '2' '1' '2' '4' '8' "${sha_a}" 'clip'
    write_tsv_row 'IP_b' '4' '2' '4' '8' '16' 'NA' 'NA'
} > "${tbl_msk_part}"

{
    write_tsv_row "${arr_msk_hdr[@]}" 'mask_sha256'
    write_tsv_row 'IP_a' '2' '1' '2' '4' '8' "${sha_a}"
} > "${tbl_msk_col}"

# Write the tables for 'relativize_scaling_factors.py': a spike-in table with
# an input row, a siQ-ChIP table that also has a spike-in column, and two that
# lack a required column.
{
    write_tsv_row 'sample' 'spike' 'other'
    write_tsv_row 'IP_a' '2' 'a'
    write_tsv_row 'IP_b' '4' 'b'
    write_tsv_row 'in_a' '10' 'c'
} > "${tbl_rel_spk}"

{
    write_tsv_row 'sample' 'siq' 'spike'
    write_tsv_row 'IP_a' '3' '100'
    write_tsv_row 'IP_b' '6' '200'
} > "${tbl_rel_siq}"

{
    write_tsv_row 'sample' 'coef'
    write_tsv_row 'IP_a' '1'
} > "${tbl_rel_no_scl}"

{
    write_tsv_row 'spike'
    write_tsv_row '1'
} > "${tbl_rel_no_smp}"

# Write a gzip copy of the spike-in table, which the reader must accept.
gzip_n "${tbl_rel_spk}" "${tbl_rel_spk_gz}"

# Write a table whose row at line 3 has 2 fields under a 3-field header, which
# the reader must refuse, and a table of input samples alone, which has no IP
# sample to scale by.
{
    write_tsv_row 'sample' 'spike' 'other'
    write_tsv_row 'IP_a' '2' 'a'
    write_tsv_row 'IP_b' '4'
} > "${tbl_rel_rag}"

{
    write_tsv_row 'sample' 'spike'
    write_tsv_row 'in_a' '10'
    write_tsv_row 'in_b' '20'
} > "${tbl_rel_in}"

# Write a table whose sample name starts with a quote mark, which the writer
# must leave bare, and a table that already has a 'scaled' column, which the
# writer must refuse as a repeated column name.
{
    write_tsv_row 'sample' 'spike'
    write_tsv_row 'IP_a' '2'
    write_tsv_row '"IP_b' '4'
} > "${tbl_rel_qt}"

{
    write_tsv_row 'sample' 'spike' 'scaled'
    write_tsv_row 'IP_a' '2' 'z'
    write_tsv_row 'IP_b' '4' 'z'
} > "${tbl_rel_scl}"

# Write the tables for 'write_header.sh': one siQ-ChIP data row, one spike-in
# data row, and the spike-in row under its header.
write_tsv_row \
    '/path/IP.sc.bam' '/path/in.sc.bam' '0.5' '6nd' \
    '2.7' '72.5' '300' '20' '10' '20' '100' '100' \
    > "${tbl_hdr_siq}"

write_tsv_row \
    '/path/IP.sc.bam' '/path/IP.sp.bam' \
    '/path/in.sc.bam' '/path/in.sp.bam' \
    'chiprx_alpha_ratio' '2' '10' '5' '20' '10' \
    > "${tbl_hdr_spk}"

{
    write_tsv_row \
        'main_ip' 'spike_ip' 'main_in' 'spike_in' 'spike' 'coef' \
        'num_mp' 'num_sp' 'num_mn' 'num_sn'
    cat "${tbl_hdr_spk}"
} > "${tbl_hdr_spk_hdr}"

# Write empty placeholder BAM files for the siQ-ChIP metadata parser, which
# matches metadata rows to files by name and never opens them.
: > "${plc_hho1}"
: > "${plc_hho1_bad}"
: > "${plc_extra}"
: > "${plc_p857}"

# Write minimal siQ-ChIP metadata fixtures for production-YAML parsing tests.
{
    write_tsv_row \
        'genotype_full' 'genotype' 'state' 'factor' 'strain_full' 'strain' \
        'volume_in' 'volume_all' 'mass_in' 'mass_ip' \
        'conc_in' 'conc_ip' 'length_in' 'length_ip'

    write_tsv_row \
        'HHO1-2L-3FLAG' 'WT' 'G1' 'Hho1' 'yTT6336' '6336' \
        '20' '300' '72.5' '2.7' \
        '6.04' '0.224' '450' '626'

    write_tsv_row \
        'HHO1-2L-3FLAG' 'WT' 'G1' 'Hho1' 'yTT6337' '6337' \
        '20' '300' '81.1' '5' \
        '6.76' '0.42' '437' '663'

    write_tsv_row \
        'HHO1-2L-3FLAG' 'WT' 'G2M' 'Hho1' 'yTT6336' '6336' \
        '20' '300' '104.9' '6.6' \
        '8.74' '0.55' '450' '667'

    write_tsv_row \
        'HMO1-2L-3FLAG' 'WT' 'G1' 'Hmo1' 'yTT7750' '7750' \
        '20' '300' '79.9' '8.4' \
        '6.66' '0.704' '450' '499'

    write_tsv_row \
        'BRN1-2L-3FLAG' 'WT' 'log' 'Brn1' 'rep1' 'rep1' \
        '20' '300' '60' '4' \
        '5' '0.333' '150' '150'

    write_tsv_row \
        'BRN1-2L-3FLAG' 'WT' 'log' 'Brn1' 'rep2' 'rep2' \
        '20' '300' '75' '5' \
        '6.25' '0.417' '150' '150'
} > "${met_siq}"

gzip_n "${met_siq}" "${met_siq_gz}"

{
    write_tsv_row \
        'factor' 'genotype' 'state' 'strain' \
        'volume_in' 'volume_all' 'mass_in' 'mass_ip' \
        'length_in' 'length_ip' 'lib_vol_in' 'lib_vol_ip'

    write_tsv_row \
        'Hho1' 'WT' 'G1' '6336' \
        '20' '300' '72.5' '2.7' \
        '450' '626' '4' '2'

    write_tsv_row \
        'Hho1' 'WT' 'G1' '6337' \
        '20' '300' '81.1' '5' \
        '437' '663' '4' '2'
} > "${met_siq_lib}"

{
    write_tsv_row \
        'factor' 'genotype' 'state' 'strain' \
        'volume_in' 'volume_all' 'mass_in' 'mass_ip' \
        'length_in' 'length_ip' 'lib_vol_in'

    write_tsv_row \
        'Hho1' 'WT' 'G1' '6336' \
        '20' '300' '72.5' '2.7' \
        '450' '626' '4'
} > "${met_siq_lib_one}"

{
    write_tsv_row \
        'factor' 'genotype' 'state' 'strain' \
        'volume_in' 'volume_all' 'mass_in' 'mass_ip' \
        'length_in' 'length_ip' 'lib_vol_in' 'lib_vol_ip'

    write_tsv_row \
        'Hho1' 'WT' 'G1' '6336' \
        '20' '300' '72.5' '2.7' \
        '450' '626' '0' '2'
} > "${met_siq_lib_zero}"

{
    write_tsv_row \
        'genotype' 'state' 'factor' 'strain' \
        'volume_in' 'volume_all' 'mass_in' 'length_in' 'length_ip'

    write_tsv_row \
        'WT' 'G1' 'Hho1' '6336' \
        '20' '300' '72.5' '450' '626'
} > "${met_siq_mis}"

{
    write_tsv_row \
        'genotype' 'state' 'factor' 'strain' \
        'volume_in' 'volume_all' 'mass_in' 'mass_ip' \
        'length_in' 'length_ip'

    write_tsv_row \
        'WT' 'G1' 'Hho1' '6336' \
        '20' '300' '72.5' '2.7' \
        '450' '626'

    write_tsv_row \
        'WT' 'G1' 'Hho1' '6336' \
        '20' '300' '73.5' '3.7' \
        '450' '626'
} > "${met_siq_dup}"

{
    write_tsv_row \
        'genotype' 'state' 'factor' 'strain' \
        'volume_in' 'volume_all' 'mass_in' 'mass_ip' \
        'length_in' 'length_ip' 'dep_in' 'dep_ip'

    write_tsv_row \
        'WT' 'G1' 'Hho1' '6336' \
        '20' '300' '72.5' '2.7' \
        '123' '456' '2222' '3333'
} > "${met_siq_pre}"

{
    write_tsv_row \
        'genotype' 'state' 'factor' 'strain' \
        'volume_in' 'volume_all' 'mass_in' 'mass_ip'

    write_tsv_row \
        'WT' 'G1' 'Hho1' '6336' \
        '20' '300' '72.5' '2.7'
} > "${met_siq_non}"

cat > "${cfg_map}" << EOM
version: 2
profile: "fixture-field-to-column"

filename:
    delimiter: "_"
    strip_extensions:
        - ".bam"
        - ".cram"
        - ".sam"
    strip_suffixes:
        - ".sc"
        - ".sp"
    fields:
        - assay
        - genotype
        - state
        - factor
        - id

matching:
    fields:
        - genotype
        - state
        - factor
        - id

field_to_column:
    id: strain

table:
    skip_prefixes:
        - "#"
        - "//"

calculator_inputs:
    siqchip:
        required:
            vol_in: volume_in
            vol_all: volume_all
            mass_in: mass_in
            mass_ip: mass_ip
        optional:
            len_in: length_in
            len_ip: length_ip
            dep_in: dep_in
            dep_ip: dep_ip
            lib_vol_in: lib_vol_in
            lib_vol_ip: lib_vol_ip
EOM

# An unclosed flow sequence, which YAML refuses.
printf '%s\n' 'version: [2' > "${cfg_bad}"


succeed "generated calculate-scaling-factor fixtures under ${dir_fix}"
