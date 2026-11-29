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

# Declare every generated path up front. 'repo/' is the checkout the cleanup
# script runs in. The test copies it once per case, puts the script in its
# 'tests/support/', and decides there which files Git tracks.
dir_rep="${dir_fix}/repo"
dir_wfl="${dir_fix}/repo/tests/fixtures"
dir_aln="${dir_fix}/repo/tests/fixtures/align_fastqs"
dir_art="${dir_fix}/repo/artifacts/tests"

arr_wfl=(
    align_fastqs
    calculate_scaling_factor
    compute_signal
    download_fastqs
    filter_alignments
    trim_fastqs
)

fil_ign="${dir_rep}/.gitignore"
fil_gen="${dir_aln}/generated.dat"
fil_str="${dir_aln}/unexpected.txt"
fil_nmi="${dir_aln}/stub_notes.txt"
fil_nst="${dir_aln}/stub_dir/x.sh"
fil_log="${dir_art}/logs/generated.log"
fil_trk="${dir_art}/logs/tracked.txt"
fil_chk="${dir_art}/checkpoint/retained.json"
fil_trn="${dir_art}/transfer/retained.json"
fil_lgc="${dir_art}/legacy_migration/retained.json"
fil_mig="${dir_art}/remaining_standards_migration/retained.json"


# Remove stale outputs so regeneration is idempotent.
rm_files "${dir_fix}" \
    "${fil_ign}" \
    "${fil_gen}" \
    "${fil_str}" \
    "${fil_nmi}" \
    "${fil_nst}" \
    "${fil_log}" \
    "${fil_trk}" \
    "${fil_chk}" \
    "${fil_trn}" \
    "${fil_lgc}" \
    "${fil_mig}"

for wfl in "${arr_wfl[@]}"; do
    rm_files "${dir_fix}" \
        "${dir_wfl}/${wfl}/README.md" \
        "${dir_wfl}/${wfl}/make.sh"
done

mkdirs \
    "${dir_rep}/tests/support" \
    "${dir_aln}/stub_dir" \
    "${dir_art}/logs" \
    "${dir_art}/package" \
    "${dir_art}/pycache" \
    "${dir_art}/pytest_cache" \
    "${dir_art}/tmp" \
    "${dir_art}/checkpoint" \
    "${dir_art}/transfer" \
    "${dir_art}/legacy_migration" \
    "${dir_art}/remaining_standards_migration"


# The checkout ignores generated fixtures and test output, and keeps each
# fixture root's README and recipe, as the repository's own ignore file does.
printf '%s\n' \
    '/artifacts/tests/' \
    'tests/fixtures/*/*' \
    '!tests/fixtures/*/README.md' \
    '!tests/fixtures/*/make.sh' \
    > "${fil_ign}"

# Six fixture roots, each with the README and recipe that make it a root.
for wfl in "${arr_wfl[@]}"; do
    mkdirs "${dir_wfl}/${wfl}"
    printf '%s\n' '# fixture' > "${dir_wfl}/${wfl}/README.md"
    printf '%s\n' '#!/usr/bin/env bash' > "${dir_wfl}/${wfl}/make.sh"
done

# Ignored files the cleanup may remove: a generated fixture and a log.
printf '%s\n' 'fixture' > "${fil_gen}"
printf '%s\n' 'output' > "${fil_log}"

# Retained evidence below 'artifacts/tests/', which no cleanup selects.
printf '%s\n' 'retained' > "${fil_chk}"
printf '%s\n' 'retained' > "${fil_trn}"
printf '%s\n' 'retained' > "${fil_lgc}"
printf '%s\n' 'retained' > "${fil_mig}"

# Files a refusal case tracks, one per case: a stray file at a root's top
# level, a stub name with another extension, a stub-like name below the top
# level, and a file in an output root. Untracked, each is ignored output.
printf '%s\n' 'tracked' > "${fil_str}"
printf '%s\n' 'tracked' > "${fil_nmi}"
printf '%s\n' 'tracked' > "${fil_nst}"
printf '%s\n' 'tracked' > "${fil_trk}"


succeed "generated scoped-cleanup fixtures under ${dir_fix}"
