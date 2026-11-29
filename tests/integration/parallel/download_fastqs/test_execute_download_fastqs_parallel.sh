#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_execute_download_fastqs_parallel.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.5, GPT-5.6);
# - Anthropic Claude Code (Opus 5.5).
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="execute download-fastqs GNU Parallel"

# Source shared test helpers.
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"


if
    ! {
        is_download_enabled && is_parallel_enabled
    }
then
    record_skip \
        "GNU Parallel download-fastqs check disabled; set RUN_DOWNLOAD=1" \
        "RUN_PARALLEL=1 to enable"
    finish
    exit $?
fi


# Define fixture and output paths for a loopback-only GNU Parallel download.
dir_fix="${ROOT_REPO}/tests/fixtures/download_fastqs"
dir_fq="${dir_fix}/fastq"
mta_tpl="${dir_fix}/metadata/local_mixed.template.tsv"

src_se="${dir_fq}/se/tiny_download_se.fastq.gz"
src_r1="${dir_fq}/pe/tiny_download_pe_R1.fastq.gz"
src_r2="${dir_fq}/pe/tiny_download_pe_R2.fastq.gz"

tmp="${TEST_DIR_TMP}/execute_download_fastqs_parallel"
dir_out="${tmp}/out"
dir_sym="${tmp}/links"
dir_err="${tmp}/logs"
dir_log="${TEST_DIR_LOG}/download_fastqs"

mta="${tmp}/local_mixed.tsv"

vw_se="${tmp}/SRR_LOCAL_SE.fastq"
vw_r1="${tmp}/SRR_LOCAL_PE_R1.fastq"
vw_r2="${tmp}/SRR_LOCAL_PE_R2.fastq"

cnt_se="${tmp}/SRR_LOCAL_SE.read_count.txt"
cnt_r1="${tmp}/SRR_LOCAL_PE_R1.read_count.txt"
cnt_r2="${tmp}/SRR_LOCAL_PE_R2.read_count.txt"

out_se="${dir_out}/SRR_LOCAL_SE.fastq.gz"
out_r1="${dir_out}/SRR_LOCAL_PE_R1.fastq.gz"
out_r2="${dir_out}/SRR_LOCAL_PE_R2.fastq.gz"

sym_se="${dir_sym}/tiny_download_se.fastq.gz"
sym_r1="${dir_sym}/tiny_download_pe_R1.fastq.gz"
sym_r2="${dir_sym}/tiny_download_pe_R2.fastq.gz"

cfg="${dir_err}/test_execute_download_parallel.config_parallel.txt"
log_svr="${dir_log}/execute_download_fastqs_parallel_http.log"
log_run="${dir_log}/execute_download_fastqs_parallel.log"
log_env_download="${dir_log}/execute_download_fastqs_parallel_download_env.log"
log_env_parallel="${dir_log}/execute_download_fastqs_parallel_parallel_env.log"
log_out_se="${dir_err}/test_execute_download_parallel.SRR_LOCAL_SE.stdout.txt"
log_err_se="${dir_err}/test_execute_download_parallel.SRR_LOCAL_SE.stderr.txt"
log_pfx="${dir_err}/test_execute_download_parallel.SRR_LOCAL_PE"
log_out_r1="${log_pfx}_R1.stdout.txt"
log_err_r1="${log_pfx}_R1.stderr.txt"
log_out_r2="${log_pfx}_R2.stdout.txt"
log_err_r2="${log_pfx}_R2.stderr.txt"


print_section "${TEST_NAME}"

trap 'cleanup_server_http "${svr_pid:-}"' EXIT

rm -rf "${tmp}"
mkdir -p "${dir_out}" "${dir_sym}" "${dir_err}" "${dir_log}"

require_env_project env_nam || {
    finish
    exit $?
}

require_files_nonempty \
    "${src_se}" \
    "${src_r1}" \
    "${src_r2}" \
    "${mta_tpl}" || {
        finish
        exit $?
    }

# shellcheck disable=SC2154
if
    ! require_env_download \
        "${env_nam}" \
        "${log_env_download}"
then
    finish
    exit $?
fi

if
    ! require_env_parallel \
        "${env_nam}" \
        "${log_env_parallel}"
then
    finish
    exit $?
fi

if
    ! py="$(find_python_loopback)"
then
    record_fail \
        "local HTTP fixture server requires a Python that can bind loopback" \
        "sockets"
    finish
    exit $?
fi

port="$(find_port_free "${py}")"
url_bas="http://127.0.0.1:${port}"
url_src="${url_bas}/se/tiny_download_se.fastq.gz"

(
    cd "${dir_fq}" || exit 1
    "${py}" -m http.server "${port}" --bind 127.0.0.1
) > "${log_svr}" 2>&1 &
svr_pid=$!

if
    wait_http_local "${py}" "${url_src}"
then
    record_pass "loopback HTTP fixture server is reachable"
else
    record_fail \
        "loopback HTTP fixture server did not become reachable; see" \
        "$(print_relpath "${log_svr}")"
    finish
    exit $?
fi

sed "s#__BASE_URL__#${url_bas}#g" \
    "${mta_tpl}" > "${mta}"

require_files_nonempty \
    "${mta}" || {
    finish
    exit $?
}


# Run 'execute_download_fastqs.sh' through local GNU Parallel on one mixed
# SE/PE metadata TSV; with two rows and '--threads 2', the execute wrapper
# writes a GNU Parallel config and dispatches one submit command per row.
if
    run_capture \
        "execute download-fastqs GNU Parallel local HTTP wet run" \
        "${log_run}" \
        "${TEST_BASH}" "${ROOT_REPO}/bin/execute_download_fastqs.sh" \
            --env_nam "${env_nam}" \
            --threads 2 \
            --fil_in "${mta}" \
            --dir_out "${dir_out}" \
            --dir_sym "${dir_sym}" \
            --dir_eo "${dir_err}" \
            --nam_job "test_execute_download_parallel"
then
    record_pass \
        "execute_download_fastqs.sh GNU Parallel local HTTP wet run exits 0"
else
    record_fail \
        "execute_download_fastqs.sh GNU Parallel local HTTP wet run failed;" \
        "see $(print_relpath "${log_run}")"
fi

assert_file_nonempty \
    "${cfg}" \
    "execute download-fastqs GNU Parallel config"

if [[ -s "${cfg}" ]]; then
    assert_pattern_found \
        "${cfg}" \
        "${TEST_BASH} ${ROOT_REPO}/bin/submit_download_fastqs.sh" \
        "execute download-fastqs GNU Parallel config uses Bash-prefixed" \
        "submit command"
fi

assert_fastq_gzip \
    "${out_se}" \
    '^@tiny_download_se_read_1$' \
    "${vw_se}" \
    "${cnt_se}" \
    "${src_se}" \
    "execute download-fastqs GNU Parallel SE accession FASTQ output"

assert_fastq_gzip \
    "${out_r1}" \
    '^@tiny_download_pe_pair_1/1$' \
    "${vw_r1}" \
    "${cnt_r1}" \
    "${src_r1}" \
    "execute download-fastqs GNU Parallel PE R1 accession FASTQ output"

assert_fastq_gzip \
    "${out_r2}" \
    '^@tiny_download_pe_pair_1/2$' \
    "${vw_r2}" \
    "${cnt_r2}" \
    "${src_r2}" \
    "execute download-fastqs GNU Parallel PE R2 accession FASTQ output"

assert_custom_symlink \
    "${sym_se}" \
    "execute download-fastqs GNU Parallel SE custom FASTQ"

assert_custom_symlink \
    "${sym_r1}" \
    "execute download-fastqs GNU Parallel PE R1 custom FASTQ"

assert_custom_symlink \
    "${sym_r2}" \
    "execute download-fastqs GNU Parallel PE R2 custom FASTQ"

assert_file_exists \
    "${log_out_se}" \
    "execute download-fastqs GNU Parallel SE wget stdout log exists"

assert_file_exists \
    "${log_err_se}" \
    "execute download-fastqs GNU Parallel SE wget stderr log exists"

assert_file_exists \
    "${log_out_r1}" \
    "execute download-fastqs GNU Parallel PE R1 wget stdout log exists"

assert_file_exists \
    "${log_err_r1}" \
    "execute download-fastqs GNU Parallel PE R1 wget stderr log exists"

assert_file_exists \
    "${log_out_r2}" \
    "execute download-fastqs GNU Parallel PE R2 wget stdout log exists"

assert_file_exists \
    "${log_err_r2}" \
    "execute download-fastqs GNU Parallel PE R2 wget stderr log exists"


finish
