#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_test_layout.sh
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


set -euo pipefail

TEST_NAME="test organization"

# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../support/test_helpers.sh"


function check_test_scripts() {
    local file=""
    local findings=0
    local ups=""
    local expected=""

    while IFS= read -r file; do
        # A test reaches the shared helper from its own directory, never
        # through Git, with one '../' for each directory between it and
        # 'tests/' (TEST.HARNESS.REPORTING).
        ups="${file#"${ROOT_REPO}/tests/"}"
        ups="${ups//[!\/]/}"
        ups="${ups//\//../}"
        # shellcheck disable=SC2016
        expected='source "$(dirname "${BASH_SOURCE[0]}")/'
        expected+="${ups}support/test_helpers.sh\""

        if
            ! grep -q '^set -euo pipefail$' "${file}"
        then
            record_fail "test missing safe mode: $(print_relpath "${file}")"
            findings=1
        fi

        if
            ! grep -q '^TEST_NAME=' "${file}"
        then
            record_fail "test missing TEST_NAME: $(print_relpath "${file}")"
            findings=1
        fi

        if
            ! grep -q -x -F "${expected}" "${file}"
        then
            record_fail \
                "test does not source the shared helper by its fixed path:" \
                "$(print_relpath "${file}")"
            findings=1
        fi

        if
            ! grep -q 'print_section "${TEST_NAME}"' "${file}"
        then
            record_fail \
                "test missing print_section: $(print_relpath "${file}")"
            findings=1
        fi
    done < <(
        find \
            "${ROOT_REPO}/tests/contract" \
            "${ROOT_REPO}/tests/integration/local" \
            "${ROOT_REPO}/tests/integration/parallel" \
            "${ROOT_REPO}/tests/integration/slurm" \
            -type f \
            -name 'test_*.sh' \
            -print \
            | LC_ALL=C sort
    )

    if [[ "${findings}" -eq 0 ]]; then
        record_pass "Shell tests follow the shared contract"
    fi
}


function check_boundaries() {
    local finding=""
    local findings=0

    while IFS= read -r finding; do
        [[ -z "${finding}" ]] && continue
        record_fail "test-like executable outside tests/: ${finding}"
        findings=1
    done < <(
        find \
            "${ROOT_REPO}/bin" \
            "${ROOT_REPO}/dev" \
            "${ROOT_REPO}/docs" \
            "${ROOT_REPO}/notebooks" \
            -type f \( \
                -name 'test_*.py' \
                -o -name 'test_*.sh' \
                -o -name '*test_runner*.sh' \
            \) \
            -print \
            | sed "s#^${ROOT_REPO}/##" | LC_ALL=C sort
    )

    [[ -f "${ROOT_REPO}/tests/integration/slurm/coordinator.py" ]] || {
        record_fail "Slurm coordinator is missing from test integration"
        findings=1
    }

    [[ ! -e "${ROOT_REPO}/bin/slurm_bundle.py" ]] || {
        record_fail "test-only Slurm coordinator remains under bin/"
        findings=1
    }

    [[ -f "${ROOT_REPO}/artifacts/README.md" ]] || {
        record_fail "artifact boundary is undocumented"
        findings=1
    }

    if [[ "${findings}" -eq 0 ]]; then
        record_pass "test and artifact boundaries are clean"
    fi
}


# Fixture-root conformance is owned by 'test_fixture_paradigm.sh'. The checks
# that used to live here discovered their corpus with 'find ... -name make.sh',
# which could only ever inspect roots that already had a recipe, so the roots
# most needing inspection were the ones it could not see. The production
# boundary below is a different claim about a different corpus and stays.
function check_production_boundary() {
    local findings=0
    local rc_sh=0
    local rc_py=0

    # 'grep' exits 0 on a match, 1 on none, and 2 on an error, which must fail
    # rather than read as a clean search.
    grep \
        -r -I -q -E \
        '^[[:space:]]*(source|\.)[[:space:]].*tests/(fixtures|support)/' \
        "${ROOT_REPO}/bin" "${ROOT_REPO}/lib/bash" \
        || rc_sh=$?
    grep \
        -r -I -q -E \
        '^(from|import)[[:space:]]+tests([.]|[[:space:]])' \
        "${ROOT_REPO}/src" \
        || rc_py=$?

    if [[ "${rc_sh}" -gt 1 || "${rc_py}" -gt 1 ]]; then
        record_fail "could not search production source for test dependencies"
        findings=1
    elif [[ "${rc_sh}" -eq 0 || "${rc_py}" -eq 0 ]]; then
        record_fail "production source depends on test fixtures or support"
        findings=1
    fi

    if [[ "${findings}" -eq 0 ]]; then
        record_pass "production source is independent of tests"
    fi
}


# Report a Shell file below 'tests/' that asks Git for the repository root.
# 'clean_artifacts.sh' confirms the checkout it cleans, as TEST.CLEANUP.SCOPED
# requires, which is a registered exception.
function check_git_orientation() {
    local file=""
    local findings=0
    local n_file=0
    local fil_exc="${ROOT_REPO}/tests/support/clean_artifacts.sh"

    while IFS= read -r file; do
        n_file=$(( n_file + 1 ))
        [[ "${file}" == "${fil_exc}" ]] && continue

        if
            grep -q -E 'git( -C .*)? rev-parse --show-toplevel' "${file}"
        then
            record_fail \
                "Shell under tests/ finds the repository through Git:" \
                "$(print_relpath "${file}")"
            findings=1
        fi
    done < <(
        find "${ROOT_REPO}/tests" -type f -name '*.sh' -print | LC_ALL=C sort
    )

    if [[ "${n_file}" -eq 0 ]]; then
        record_fail "no Shell file found below tests/"
    elif [[ "${findings}" -eq 0 ]]; then
        record_pass \
            "${n_file} Shell files below tests/ find the repository" \
            "without Git"
    fi
}


print_section "${TEST_NAME}"
check_test_scripts
check_git_orientation
check_boundaries
check_production_boundary
finish
