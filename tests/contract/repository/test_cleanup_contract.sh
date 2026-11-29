#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_cleanup_contract.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5.5).
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="scoped cleanup contract"

# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"

dir_fix="${ROOT_REPO}/tests/fixtures/clean_artifacts"


# Copy the recipe-built checkout to a destination and put the cleanup script in
# it, since the script finds its checkout from its own path.
function place_checkout() {
    local dir_dst="${1}"

    cp \
        -R "${dir_fix}/repo" \
        "${dir_dst}"  # fixture-perturbation: the cleanup deletes from it
    cp \
        "${ROOT_REPO}/tests/support/clean_artifacts.sh" \
        "${dir_dst}/tests/support"  # fixture-perturbation: the code under test
}


# Place a checkout in a new scratch folder, make it a Git repository tracking
# only its sources, and print its path, so each case starts from one state.
function make_checkout() {
    local dir_tmp=""

    dir_tmp="$(mktemp -d "${TEST_DIR_TMP}/cleanup_repo.XXXXXX")"
    place_checkout "${dir_tmp}/repo"
    git -C "${dir_tmp}/repo" init -q
    git -C "${dir_tmp}/repo" add .gitignore tests
    printf '%s\n' "${dir_tmp}/repo"
}


function cleanup_command() {
    local root="${1}"

    shift 1
    "${TEST_BASH}" "${root}/tests/support/clean_artifacts.sh" "$@" \
        > /dev/null 2>&1
}


# Track one more file in a fresh checkout, then preview the cleanup that
# selects its root, which must refuse.
function check_refusal() {
    local path="${1}"
    local selector="${2}"
    local msg_pass="${3}"
    local msg_fail="${4}"
    local dir_new=""

    dir_new="$(make_checkout)"
    git -C "${dir_new}" add -f "${path}"

    if cleanup_command "${dir_new}" --dry_run "${selector}"; then
        record_fail "${msg_fail}"
    else
        record_pass "${msg_pass}"
    fi
}


print_section "${TEST_NAME}"

require_files_nonempty "${dir_fix}/repo/.gitignore" || {
    finish
    exit $?
}

# The selection, confirmation, and cleanup cases share one checkout, in order:
# each relies on the cases before it having removed only what they report.
dir_cko="$(make_checkout)"
dir_aln="${dir_cko}/tests/fixtures/align_fastqs"
dir_art="${dir_cko}/artifacts/tests"
fil_gen="${dir_aln}/generated.dat"
fil_log="${dir_art}/logs/generated.log"
fil_chk="${dir_art}/checkpoint/retained.json"
fil_trn="${dir_art}/transfer/retained.json"
fil_lgc="${dir_art}/legacy_migration/retained.json"
fil_mig="${dir_art}/remaining_standards_migration/retained.json"

if cleanup_command "${dir_cko}" --dry_run; then
    record_fail "dry-run without an explicit selector succeeded"
else
    record_pass "dry-run requires an explicit selector"
fi

if cleanup_command "${dir_cko}" --outputs; then
    record_fail "destructive cleanup without confirmation succeeded"
elif [[ -f "${fil_log}" ]]; then
    record_pass "missing confirmation preserves ignored output"
else
    record_fail "missing confirmation removed ignored output"
fi

if CONFIRM_TEST_CLEANUP=true cleanup_command "${dir_cko}" --outputs; then
    record_fail "true-like cleanup confirmation was accepted"
elif [[ -f "${fil_log}" ]]; then
    record_pass "true-like cleanup confirmation is rejected"
else
    record_fail "invalid confirmation removed ignored output"
fi

if CONFIRM_TEST_CLEANUP=1 cleanup_command "${dir_cko}" --outputs; then
    if [[
        ! -e "${fil_log}"
            && -e "${fil_gen}"
            && -e "${fil_chk}"
            && -e "${fil_trn}"
            && -e "${fil_lgc}"
            && -e "${fil_mig}"
    ]]; then
        record_pass \
            "output cleanup deletes disposable output and preserves retained evidence"
    else
        record_fail "output cleanup crossed its selected boundary"
    fi
else
    record_fail "exactly confirmed output cleanup failed"
fi

if CONFIRM_TEST_CLEANUP=1 cleanup_command "${dir_cko}" --fixtures; then
    if [[
        ! -e "${fil_gen}"
            && -e "${dir_aln}/README.md"
            && -e "${dir_aln}/make.sh"
    ]]; then
        record_pass "fixture cleanup preserves tracked recipe sources"
    else
        record_fail "fixture cleanup removed or retained the wrong paths"
    fi
else
    record_fail "exactly confirmed fixture cleanup failed"
fi

check_refusal \
    tests/fixtures/align_fastqs/unexpected.txt \
    --fixtures \
    "fixture cleanup refuses unexpected tracked paths" \
    "fixture cleanup accepted an unexpected tracked path"

check_refusal \
    tests/fixtures/align_fastqs/stub_notes.txt \
    --fixtures \
    "fixture cleanup refuses a stub name with another extension" \
    "fixture cleanup accepted a stub name with another extension"

check_refusal \
    tests/fixtures/align_fastqs/stub_dir/x.sh \
    --fixtures \
    "fixture cleanup refuses a tracked path below a root's top level" \
    "fixture cleanup accepted a tracked path below a root's top level"

check_refusal \
    artifacts/tests/logs/tracked.txt \
    --outputs \
    "output cleanup refuses tracked output paths" \
    "output cleanup accepted a tracked output path"

# A checkout inside another Git repository has a different root from the one
# the script expects, so the cleanup must refuse it.
dir_mis="$(mktemp -d "${TEST_DIR_TMP}/mismatch_root.XXXXXX")"
git -C "${dir_mis}" init -q
place_checkout "${dir_mis}/nested"

if cleanup_command "${dir_mis}/nested" --dry_run --outputs; then
    record_fail "cleanup accepted a mismatched repository root"
else
    record_pass "cleanup rejects a mismatched repository root"
fi

finish
