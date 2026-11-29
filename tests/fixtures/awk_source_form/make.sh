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

fil_acc_awk="${dir_acc}/canonical.awk"
fil_acc_call="${dir_acc}/caller.sh"
fil_rej_bang="${dir_rej}/shebang.awk"
fil_rej_head="${dir_rej}/header.awk"
fil_rej_call="${dir_rej}/caller.sh"
fil_rej_order="${dir_rej}/help_order.awk"
fil_rej_under="${dir_rej}/help_underline.awk"
fil_rej_miss="${dir_rej}/help_missing.awk"
fil_rej_reqd="${dir_rej}/help_required.awk"
fil_rej_rept="${dir_rej}/help_repeat.awk"


# Remove stale outputs so regeneration is idempotent.
rm_files "${dir_fix}" \
    "${fil_acc_awk}" \
    "${fil_acc_call}" \
    "${fil_rej_bang}" \
    "${fil_rej_head}" \
    "${fil_rej_call}" \
    "${fil_rej_order}" \
    "${fil_rej_under}" \
    "${fil_rej_miss}" \
    "${fil_rej_reqd}" \
    "${fil_rej_rept}"

mkdirs "${dir_acc}" "${dir_rej}"


# Author every file literally. The delimiter is quoted, so no '$' in a fixture
# body reaches the shell. This recipe only writes: which lines the checker must
# report is asserted in 'tests/unit/dev_audit/test_awk_source_form.py'.

# Accepted: the full header, a documentation block with every section in order,
# and a body.
cat << 'EOM' > "${fil_acc_awk}"
# -*- coding: utf-8 -*-
#
# Script: canonical.awk
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Distributed under the MIT license.


# Usage
# -----
#   gawk -f canonical.awk -v min=<int>
#
#   Print the records whose second field is at least 'min'.
#
# Parameters
# ----------
#   min : int
#     Smallest second field to keep.
#
# Returns
# -------
#   Exits 0.
#
# Output
# ------
#   The kept records to stdout.
#
# Notes
# -----
#   Runtime requirements:
#     - gawk
#
# Examples
# --------
#   1. Keep records with a second field of at least 2.
#     '''bash
#     gawk -f canonical.awk -v min=2 < records.tsv
#     '''


$2 >= min {
    print
}
EOM

# Accepted: callers that run an AWK file with 'gawk -f', and 'awk -f' only in a
# comment and a heredoc body.
cat << 'EOM' > "${fil_acc_call}"
#!/usr/bin/env bash

gawk -f "${fil_awk}" -v min=2 < "${fil_in}"
samtools view "${fil_bam}" | gawk -f "${fil_awk}"
# Callers once ran awk -f here.
cat << 'EOS'
awk -f literal.awk
EOS
awk '{ print $1 }' "${fil_in}"
printf '%s\n' "a #b"  # Only this comment names awk -f.
EOM

# Rejected: an otherwise canonical file that opens with a shebang.
cat << 'EOM' > "${fil_rej_bang}"
#!/usr/bin/env gawk -f
# -*- coding: utf-8 -*-
#
# Script: shebang.awk
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Distributed under the MIT license.


# Usage
# -----
#   gawk -f shebang.awk
#
# Returns
# -------
#   Exits 0.


{ print }
EOM

# Rejected: a header that names another basename, lacks the email row, and is
# followed by one blank line.
cat << 'EOM' > "${fil_rej_head}"
# -*- coding: utf-8 -*-
#
# Script: other.awk
#
# Copyright 2026 by Kris Alavattam
#
# Distributed under the MIT license.

# Usage
# -----
#   gawk -f header.awk
#
# Returns
# -------
#   Exits 0.


{ print }
EOM

# Rejected: five calls on lines 3 to 5, 7, and 8 that run an AWK file with
# 'awk -f', the last after an arithmetic shift and with a '#' in a string.
cat << 'EOM' > "${fil_rej_call}"
#!/usr/bin/env bash

awk -f "${fil_awk}" < "${fil_in}"
awk -v min=2 -f "${fil_awk}" < "${fil_in}"
samtools view "${fil_bam}" | awk -F '\t' -f "${fil_awk}"
n_shift=$(( 1<<width ))
awk -f "${fil_awk}" < "${fil_in}"
echo "a #b" | awk -f "${fil_awk}"
EOM


# Rejected: 'Parameters' after 'Returns', reported on line 19, and a
# 'Description' heading over an underline, reported on line 24.
cat << 'EOM' > "${fil_rej_order}"
# -*- coding: utf-8 -*-
#
# Script: help_order.awk
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Distributed under the MIT license.


# Usage
# -----
#   gawk -f help_order.awk
#
# Returns
# -------
#   Exits 0.
#
# Parameters
# ----------
#   min : int
#     Smallest value to keep.
#
# Description
# -----------
#   A section name AWK help does not use.


{ print }
EOM


# Rejected: 'Usage' with no underline row and 'Returns' with too short a one,
# both reported on the row beneath the name, lines 12 and 15.
cat << 'EOM' > "${fil_rej_under}"
# -*- coding: utf-8 -*-
#
# Script: help_underline.awk
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Distributed under the MIT license.


# Usage
#   gawk -f help_underline.awk
#
# Returns
# -----
#   Exits 0.


{ print }
EOM


# Rejected: a header and a body with no documentation block between them,
# reported on line 11.
cat << 'EOM' > "${fil_rej_miss}"
# -*- coding: utf-8 -*-
#
# Script: help_missing.awk
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Distributed under the MIT license.


{ print }
EOM


# Rejected: a block with only 'Notes', which lacks the required 'Usage' and
# 'Returns', both reported on line 11.
cat << 'EOM' > "${fil_rej_reqd}"
# -*- coding: utf-8 -*-
#
# Script: help_required.awk
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Distributed under the MIT license.


# Notes
# -----
#   Runtime requirements:
#     - gawk


{ print }
EOM


# Rejected: 'Returns' repeated directly after itself, reported on line 19.
cat << 'EOM' > "${fil_rej_rept}"
# -*- coding: utf-8 -*-
#
# Script: help_repeat.awk
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Distributed under the MIT license.


# Usage
# -----
#   gawk -f help_repeat.awk
#
# Returns
# -------
#   Exits 0.
#
# Returns
# -------
#   A second returns section.


{ print }
EOM


succeed "generated AWK source-form fixtures under ${dir_fix}"
