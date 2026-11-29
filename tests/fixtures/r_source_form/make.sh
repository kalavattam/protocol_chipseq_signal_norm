#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: make.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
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

# Declare every generated path up front. The directory names the verdict the
# checker must return for the file inside it.
dir_acc="${dir_fix}/accepted"
dir_rej="${dir_fix}/rejected"

fil_acc_canonical="${dir_acc}/canonical.R"
fil_rej_naming="${dir_rej}/naming.R"
fil_rej_comments="${dir_rej}/comments.R"
fil_rej_layout="${dir_rej}/layout.R"


# Remove stale outputs so regeneration is idempotent.
rm_files "${dir_fix}" \
    "${fil_acc_canonical}" \
    "${fil_rej_naming}" \
    "${fil_rej_comments}" \
    "${fil_rej_layout}"

mkdirs "${dir_acc}" "${dir_rej}"


# Author every file literally. The delimiter is quoted, so no '$' in a fixture
# body reaches the shell. This recipe only writes: which lines the checker must
# report is asserted in 'tests/unit/dev_audit/test_r_source_form.py'.

# Accepted: snake_case, a constant, a class generator, a dotted S3 method
# (an advisory candidate only), comment markers, four-space indentation, a
# spaced control-flow block, and a multiline call in canonical form.
cat << 'EOM' > "${fil_acc_canonical}"
# Load one table and report its rows.
#
#' Roxygen documentation for a function.
load_rows <- function(path, skp_pfx = "#", verbose = FALSE) {
    rows <- read_table(
        path,
        skp_pfx = skp_pfx,
        verbose = verbose
    )

    if (verbose) {
        message("read ", nrow(rows), " rows")
    }

    return(rows)
}

MAX_ROWS <- 100
Counter <- R6Class("Counter")
summary.my_class <- function(object, ...) {
    object
}
label <- paste("a, b", 'c(d', sep = "")
EOM

# Rejected: lowerCamelCase names on lines 1 (function and parameter) and 2, a
# dotted name on line 4, and an UpperCamelCase name that is no class generator
# on line 5.
cat << 'EOM' > "${fil_rej_naming}"
loadRows <- function(filePath) {
    nRows <- 1
}
my.value <- 3
Settings <- list()
EOM

# Rejected: comment markers without their space on lines 1 and 3.
cat << 'EOM' > "${fil_rej_comments}"
#no space
value <- 1
value <- 2  #no space either
# A conforming comment.
EOM

# Rejected: two-space indentation on line 2, a control-flow block with no blank
# line before (line 3) or after (line 5), a call opened with an argument on
# line 6 whose ')' does not stand alone on line 7, and a call with two
# arguments on line 9 and a trailing comma on line 10.
cat << 'EOM' > "${fil_rej_layout}"
load_rows <- function(path) {
  x <- 1
    if (TRUE) {
        x <- 2
    }
    rows <- read_table(path,
        verbose = TRUE)
    rows <- other_call(
        a, b,
        c = 1,
    )
    rows
}
EOM


succeed "generated R source-form fixtures under ${dir_fix}"
