#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_numeric_output_applicability.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5).
#
# Distributed under the MIT license.


set -euo pipefail

TEST_NAME="numeric output applicability"

# shellcheck source=tests/support/test_helpers.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../support/test_helpers.sh"


print_section "${TEST_NAME}"

# The template ends in its X's, which BSD and GNU mktemp both replace, and
# lives in this test's own directory, so concurrent runs never share a name.
inventory="$(mktemp "${TEST_DIR_TMP}/numeric_inventory.XXXXXX")"
trap 'rm -f "${inventory}"' EXIT

env PYTHONDONTWRITEBYTECODE=1 conda run -n env_protocol python \
    -m dev.audit.numeric_emission_inventory --root "${ROOT_REPO}" \
    --json-out "${inventory}"

env PYTHONDONTWRITEBYTECODE=1 conda run -n env_protocol python \
    -m dev.audit.numeric_output_applicability --root "${ROOT_REPO}" \
    --inventory "${inventory}"
record_pass "numeric applicability evidence and readiness contract pass"

finish
