#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: test_standards_registry.sh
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

TEST_NAME="standards registry"
# shellcheck source=tests/support/test_helpers.sh
source "$(
    git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel
)/tests/support/test_helpers.sh"
cd "${ROOT_REPO}"
print_section "${TEST_NAME}"

arr_cmd=( "${TEST_PYTHON}" )

"${arr_cmd[@]}" -m pytest -q tests/unit/dev_audit/test_standards_registry.py
"${arr_cmd[@]}" -m dev.audit.standards_registry --root . --report-only
record_pass "registry checker and fixtures completed"
finish
