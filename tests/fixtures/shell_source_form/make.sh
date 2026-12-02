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
# checker must return for the script inside it; 'format/' holds the input and
# expected pair for the comment-wrap formatter, which claims a rewrite rather
# than a verdict.
dir_acc="${dir_fix}/accepted"
dir_bnd="${dir_fix}/boundary"
dir_rej="${dir_fix}/rejected"
dir_fmt="${dir_fix}/format"

fil_acc_wrap="${dir_acc}/comment_wrap.sh"
fil_bnd_wrap="${dir_bnd}/comment_wrap.sh"
fil_rej_wrap="${dir_rej}/comment_wrap.sh"
fil_fmt_input="${dir_fmt}/comment_wrap_input.sh"
fil_fmt_expected="${dir_fmt}/comment_wrap_expected.sh"
fil_acc_here="${dir_acc}/herestring.sh"
fil_rej_here="${dir_rej}/herestring.sh"
fil_acc_echo="${dir_acc}/echo_empty.sh"
fil_rej_echo="${dir_rej}/echo_empty.sh"
fil_acc_func="${dir_acc}/function_form.sh"
fil_rej_func="${dir_rej}/function_form.sh"
fil_acc_pair="${dir_acc}/case_pair.sh"
fil_rej_pair="${dir_rej}/case_pair.sh"
fil_acc_case="${dir_acc}/case_indent.sh"
fil_rej_case="${dir_rej}/case_indent.sh"
fil_acc_dry="${dir_acc}/dry_run_spelling.sh"
fil_rej_dry="${dir_rej}/dry_run_spelling.sh"
fil_rej_posix="${dir_rej}/posix_bootstrap.sh"
fil_acc_inline="${dir_acc}/inline_comment.sh"
fil_rej_inline="${dir_rej}/inline_comment.sh"
fil_acc_tab="${dir_acc}/literal_tab.sh"
fil_rej_tab="${dir_rej}/literal_tab.sh"
fil_rej_short="${dir_rej}/short_header.sh"
fil_acc_long="${dir_acc}/long_header.sh"
fil_acc_cond="${dir_acc}/conditional.sh"
fil_rej_cond="${dir_rej}/conditional.sh"
fil_rej_unparsed="${dir_rej}/conditional_unparsed.txt"
fil_acc_shape="${dir_acc}/comment_shape.sh"
fil_rej_shape="${dir_rej}/comment_shape.sh"
fil_acc_array="${dir_acc}/array_name.sh"
fil_rej_array="${dir_rej}/array_name.sh"
fil_acc_var="${dir_acc}/variable_name.sh"
fil_rej_var="${dir_rej}/variable_name.sh"
fil_acc_order="${dir_acc}/function_order.sh"
fil_rej_order="${dir_rej}/function_order.sh"
fil_acc_ctx="${dir_acc}/diagnostic_context.sh"
fil_rej_ctx="${dir_rej}/diagnostic_context.sh"
fil_acc_ind="${dir_acc}/test_indent.sh"
fil_rej_ind="${dir_rej}/test_indent.sh"
fil_acc_opd="${dir_acc}/test_operand.sh"
fil_rej_opd="${dir_rej}/test_operand.sh"
fil_acc_kwd="${dir_acc}/keyword_indent.sh"
fil_rej_kwd="${dir_rej}/keyword_indent.sh"
fil_rej_kwd_unparsed="${dir_rej}/keyword_unparsed.txt"


# Remove stale outputs so regeneration is idempotent.
rm_files "${dir_fix}" \
    "${fil_acc_wrap}" \
    "${fil_bnd_wrap}" \
    "${fil_rej_wrap}" \
    "${fil_fmt_input}" \
    "${fil_fmt_expected}" \
    "${fil_acc_here}" \
    "${fil_rej_here}" \
    "${fil_acc_echo}" \
    "${fil_rej_echo}" \
    "${fil_acc_func}" \
    "${fil_rej_func}" \
    "${fil_acc_pair}" \
    "${fil_rej_pair}" \
    "${fil_acc_case}" \
    "${fil_rej_case}" \
    "${fil_acc_dry}" \
    "${fil_rej_dry}" \
    "${fil_rej_posix}" \
    "${fil_acc_inline}" \
    "${fil_rej_inline}" \
    "${fil_acc_tab}" \
    "${fil_rej_tab}" \
    "${fil_rej_short}" \
    "${fil_acc_long}" \
    "${fil_acc_cond}" \
    "${fil_rej_cond}" \
    "${fil_rej_unparsed}" \
    "${fil_acc_shape}" \
    "${fil_rej_shape}" \
    "${fil_acc_array}" \
    "${fil_rej_array}" \
    "${fil_acc_var}" \
    "${fil_rej_var}" \
    "${fil_acc_order}" \
    "${fil_rej_order}" \
    "${fil_acc_ctx}" \
    "${fil_rej_ctx}" \
    "${fil_acc_ind}" \
    "${fil_rej_ind}" \
    "${fil_acc_opd}" \
    "${fil_rej_opd}" \
    "${fil_acc_kwd}" \
    "${fil_rej_kwd}" \
    "${fil_rej_kwd_unparsed}"

mkdirs "${dir_acc}" "${dir_bnd}" "${dir_rej}" "${dir_fmt}"


# Author every script literally. The delimiter is quoted, so no '$' in a
# fixture body reaches the shell. This recipe only writes: which lines the
# checker must report is asserted in
# 'tests/unit/dev_audit/test_shell_source_form.py'.

# Accepted: greedily wrapped comment prose and every structural boundary the
# wrap facet recognizes, none of which it may report.
cat << 'EOM' > "${fil_acc_wrap}"
#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: comment_wrap.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail


# Read every record of a template before deciding whether to keep the whole
# template, because a decision made one record at a time splits pairs apart.
# Another sentence in the same paragraph fills the remaining width as well.
#
# A blank comment line separates paragraphs, so this short line ends one.
#
# Each step below is short:
# - Sort the records by name so that every template sits on adjacent lines of
#   the file.
# - Count the primary records of each template.
# TODO: decide whether the filter belongs in its own module.
value=1

# Each template stands for one case:
# - Main file:
#   + 'm1' is a pair.
#   + 'm2' is a pair marked as duplicates.
# - Side file:
#   + 'u1' has both mates unaligned.
value=3

# _parse_args
# _filter_records
# _write_output

# shellcheck disable=SC2034  # The value is read by the sourcing script.
value=2

function print_value() {
    # Print the value that the caller passed, followed by one newline, so that
    # callers can read it back with a plain command substitution.
    printf '%s\n' "${1}"
}

cat << 'EOS'
# A heredoc body is literal text,
# and its line breaks are not prose.
EOS
EOM

# Boundary: breaks on the exact edge of the fit test, none of which it may
# report: a word ending at column 80, a bracketed unit that fits only in part,
# a hyphenated join one column too long, the line that ends a list, an indented
# display, and a fenced block.
cat << 'EOM' > "${fil_bnd_wrap}"
#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: comment_wrap.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail


# A word that would end at column 80, one past the boundary, stays on the
# second line, so this break is correct.
value=1

# Keep a pair only when both mates pass, as the help states for each
# ('pe' and 'se') layout, and drop the pair otherwise.
value=2

# Pass the reference only to entries that read or write CRAM, as a commas-
# joined list of paths that the caller builds for each entry in turn.
value=3

# Each step below is short:
# - Count the primary records of each template.
# A sentence after a list ends that list, and its break is not tested.
value=4

# Run the filter on one file:
#     filter_records sample.bam sample.kept.bam 30
# The indented line above is a display that no list item introduces.
value=5

# '''
# A fenced block keeps its line breaks,
# because it holds literal text.
# '''
value=6
EOM

# Rejected: five blocks, each with one premature break: plain prose whose next
# word ends at column 79, a list-item continuation, a hyphenated join that fits
# without a separator, a bracketed unit that fits whole, and a comment indented
# inside a function.
cat << 'EOM' > "${fil_rej_wrap}"
#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: comment_wrap.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail


# Read every record of a template before deciding whether to keep the
# template, because a decision made one record at a time splits pairs apart.
value=1

# Each step below is short:
# - Sort the records by name so that every template sits on adjacent lines
#   of the file, which the filter needs before it can count primary records.
value=2

# Pass the reference only to entries that read or write CRAM, as a comma-
# joined list of paths that the caller builds for each entry in turn.
value=3

# Keep a pair only when both mates pass, in both layouts
# ('pe' and 'se'), and drop the pair otherwise.
value=4

function print_value() {
    # Print the value that the caller passed, followed by one newline,
    # so that callers can read it back with a plain command substitution.
    printf '%s\n' "${1}"
}
EOM

# Format: an input with premature breaks in prose, a list item, and before a
# bracketed unit, and the expected output, written by hand. The hyphenated
# paragraph and the heredoc body stay as written.
cat << 'EOM' > "${fil_fmt_input}"
#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: comment_wrap.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail


# Read every record of a template before deciding whether to keep the
# template, because a decision made one record at a time splits pairs
# apart. A second sentence in the same paragraph is refilled with the
# first.
value=1

# Each step below is short:
# - Sort the records by name so that every template sits on adjacent
#   lines of the file, which the filter needs before it can count primary
#   records.
value=2

# Choose GNU Parallel when more than one job runs and otherwise run serially
# ('par_job == 1'), keeping the bracketed expression whole.
value=3

# A line that ends in a hyphen may break one word or share a suspended
# hyphen, as in single-
# and paired-end data, so this paragraph is left for review.
value=4

cat << 'EOS'
# A heredoc body is literal text, and the
# formatter leaves its line breaks alone.
EOS
EOM

cat << 'EOM' > "${fil_fmt_expected}"
#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: comment_wrap.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


set -euo pipefail


# Read every record of a template before deciding whether to keep the template,
# because a decision made one record at a time splits pairs apart. A second
# sentence in the same paragraph is refilled with the first.
value=1

# Each step below is short:
# - Sort the records by name so that every template sits on adjacent lines of
#   the file, which the filter needs before it can count primary records.
value=2

# Choose GNU Parallel when more than one job runs and otherwise run serially
# ('par_job == 1'), keeping the bracketed expression whole.
value=3

# A line that ends in a hyphen may break one word or share a suspended
# hyphen, as in single-
# and paired-end data, so this paragraph is left for review.
value=4

cat << 'EOS'
# A heredoc body is literal text, and the
# formatter leaves its line breaks alone.
EOS
EOM


# Accepted: one space after every herestring operator, also in command
# substitutions inside double quotes, and look-alikes in quotes, in a string
# after a closed substitution, a comment, a heredoc body, and an arithmetic
# shift.
cat << 'EOM' > "${fil_acc_here}"
#!/usr/bin/env bash

read -r value <<< word
IFS="," read -r -a arr_values <<< "${csv_values}"
n_line="$(wc -l <<< "${value}")"
n_word="`wc -w <<< "${value}"`"
note="$(date) then <<<word in the string"
note="`date` then <<<word in the string"
pattern="<<<word"
printf '%s\n' '<<<word'
total=$(( value << 2 ))
value=1  # A comment may mention <<<word.
cat << 'EOS'
read -r value <<<word
EOS
EOM


# Rejected: five herestrings, on lines 3 to 7, with no space or two spaces, the
# last two in command substitutions inside double quotes.
cat << 'EOM' > "${fil_rej_here}"
#!/usr/bin/env bash

read -r value <<<word
read -r value <<<"${csv_values}"
read -r value <<<  word
n_line="$(wc -l <<<"${value}")"
n_word="`wc -w <<<"${value}"`"
EOM


# Accepted: a bare echo, echo with text or options, and echo "" only in quotes,
# a comment, and a heredoc body.
cat << 'EOM' > "${fil_acc_echo}"
#!/usr/bin/env bash

echo
echo "text"
echo "" text
echo -n ""
printf '%s\n' 'echo ""'
note="echo \"\" in a string"
value=1  # A comment may mention echo "".
value=2  # done; echo ""
msg='x; echo ""'
cat << 'EOS'
echo ""
EOS
EOM


# Rejected: echo "" or echo '' as a whole command on lines 3 to 7, alone,
# before a redirection, after an operator, and inside an if.
cat << 'EOM' > "${fil_rej_echo}"
#!/usr/bin/env bash

echo ""
echo ''
echo "" >&2
[[ -n "${x}" ]] || echo ""
if true; then echo ""; fi
EOM


# Accepted: 'function name() {' with a body below or on the same line, an AWK
# function inside a quoted program, and look-alikes in a comment, a string, and
# a heredoc body.
cat << 'EOM' > "${fil_acc_func}"
#!/usr/bin/env bash

function long_form() {
    :
}

function one_line() { :; }

prog='
    function helper(line, n) {
        return n
    }
'
# A comment may show bare() { as an example.
note="bare() { in a string"
cat << 'EOS'
bare() {
EOS
EOM


# Rejected: a declaration in another form on lines 3, 7, 11, 15, 19, and 24: no
# keyword, a space before the parentheses, no parentheses, a space after the
# name, the brace on the next line, and no space before the brace.
cat << 'EOM' > "${fil_rej_func}"
#!/usr/bin/env bash

bare() {
    :
}

spaced () {
    :
}

function no_parens {
    :
}

function space_parens () {
    :
}

function brace_below()
{
    :
}

function tight(){
    :
}
EOM


# Accepted: one '[_-]' pattern, distinct aliases, the same name in two separate
# case statements, one of them nested, bare '--*', '-*', and '*' catch-all arms,
# and a pair inside a heredoc body.
cat << 'EOM' > "${fil_acc_pair}"
#!/usr/bin/env bash

case "${1}" in
    -c|--chunk[_-]size)
        :
        ;;

    -o|--out)
        case "${2}" in
            --max_job)
                :
                ;;
        esac
        ;;

    --max-job)
        :
        ;;
esac

case "${2}" in
    --chunk_size)
        :
        ;;

    --*)
        :
        ;;

    -*)
        :
        ;;

    *)
        :
        ;;
esac

cat << 'EOS'
--a_b|--a-b)
EOS
EOM


# Rejected: a spelling pair as two alternatives on line 4, in two arms on line
# 12, with two underscores on line 16, a '[_-]' form beside a spelling it covers
# on line 20, and alternatives holding '*' on line 24 and '?' on line 28.
cat << 'EOM' > "${fil_rej_pair}"
#!/usr/bin/env bash

case "${1}" in
    --a_b|--a-b)
        :
        ;;

    --c_d)
        :
        ;;

    --c-d)
        :
        ;;

    --e_f_g|--e-f-g)
        :
        ;;

    --g[_-]h|--g_h)
        :
        ;;

    --dry*)
        :
        ;;

    -k|--ke?p)
        :
        ;;
esac
EOM


# Accepted: one-line arms, a pattern continued with '\' at its first line's
# level, a command ending in its terminator, a comment, a nested statement, a
# terminator inside a quoted string that spans lines, a command ending in ';&'
# before the next pattern, a ';&' and a ';;&' alone at the commands' level, a
# last arm without a terminator, and a case statement inside a heredoc body.
cat << 'EOM' > "${fil_acc_case}"
#!/usr/bin/env bash

case "${1}" in
    -a|--all) : ;;
    -b|\
    --both)
        step_a
        ;;

    # A comment is not judged.
    -c)
        step_b \
            --flag
        step_c ;;

    -d)
        case "${2}" in
            x)
                :
                ;;
        esac
        ;;

    -e)
        printf '%s\n' "a
b;;"
        ;;

    -f)
        step_a ;&
    -g)
        step_b
        ;&
    -h)
        step_c
        ;;&

    *)
        :
esac

cat << 'EOS'
case "${1}" in
a)
;;
esac
EOS
EOM


# Rejected, one finding each: a pattern two levels inside 'case' on line 4, a
# terminator at its pattern's level on line 10, a command at its pattern's
# level on line 13, and terminators two levels inside their pattern on lines 18
# and 22, the second ';;&'.
cat << 'EOM' > "${fil_rej_case}"
#!/usr/bin/env bash

case "${1}" in
        -a)
            :
            ;;

    -b)
        :
    ;;

    -c)
    step_a
        ;;

    -d)
            :
            ;;

    -e)
        :
            ;;&
esac
EOM


# Accepted: the exact dry-run arm, alone and among other aliases, in a nested
# case statement, names that only start like a dry-run spelling, another tool's
# '--dry-run' closing a command substitution outside any case statement, and a
# dry-run look-alike inside a heredoc body.
cat << 'EOM' > "${fil_acc_dry}"
#!/usr/bin/env bash

case "${1}" in
    -dr|--dry[_-]run)
        :
        ;;

    -d|--dir|--dry_mode|--dryer)
        :
        ;;

    -y|--yes|-dr|--dry[_-]run)
        case "${2}" in
            -dr|--dry[_-]run)
                :
                ;;
        esac
        ;;
esac

out="$(
    rsync -a src/ dst/ \
        --dry-run)"

cat << 'EOS'
    -dr|--dry)
EOS
EOM


# Rejected: an added '--dry' on line 4, a lone '--dry_run' on line 8, no '-dr'
# on line 12, a dry-run spelling with capitals on line 16, and '--dr' on line
# 20.
cat << 'EOM' > "${fil_rej_dry}"
#!/usr/bin/env bash

case "${1}" in
    -dr|--dry|--dry[_-]run)
        :
        ;;

    -dr|--dry_run)
        :
        ;;

    --dry[_-]run)
        :
        ;;

    -dr|--DryRun|--dry[_-]run)
        :
        ;;

    -n|--dr)
        :
        ;;
esac
EOM


# Rejected under the POSIX bootstrap's path: a bare function, which sh needs, a
# spelling pair on line 8, and an added '--dry' on line 12, the only findings
# there.
cat << 'EOM' > "${fil_rej_posix}"
#!/bin/sh

show_help() {
    :
}

case "${1}" in
    --a_b|--a-b)
        :
        ;;

    -dr|--dry|--dry[_-]run)
        :
        ;;
esac
EOM


# Accepted: two spaces before an inline '#', an aligned run with more, a
# parameter expansion, a '#' in quotes or inside a word, an empty inline
# comment, a full-line comment, and a heredoc body.
cat << 'EOM' > "${fil_acc_inline}"
#!/usr/bin/env bash

value=1  # Two spaces before.
other=22   # An aligned run may use more.
count="${#arr[@]}"  # A parameter expansion is not a comment.
url="https://example.org/#frag"  # A '#' inside quotes is literal.
word=a#b
note=1  #
# A full-line comment is not inline.
cat << 'EOS'
value=1 #heredoc
EOS
EOM


# Rejected: one space before the '#' on line 3, no space after it on line 4,
# and neither on line 5.
cat << 'EOM' > "${fil_rej_inline}"
#!/usr/bin/env bash

value=1 # One space before.
value=2  #No space after.
value=3 #Neither.
EOM


# Accepted: a tab written as an escape with printf and $'\t', and a chosen
# separator written as '|'.
cat << 'EOM' > "${fil_acc_tab}"
#!/usr/bin/env bash

printf '%s\t%s\n' "chrI" "0"
row="chrI"$'\t'"10"
while IFS='|' read -r label value; do
    :
done <<< "name|value"
EOM


# Rejected: a literal tab inside a string on line 3 and inside a heredoc body
# on line 5, and a tab in a code line's leading indentation on line 8, which
# the indentation facet reports instead. The recipe writes the tabs through
# '$tab' so that it holds none itself.
tab=$'\t'
printf '%s\n' \
    '#!/usr/bin/env bash' \
    '' \
    "value=\"a${tab}b\"" \
    "cat << 'EOS'" \
    "x${tab}y" \
    'EOS' \
    'if true; then' \
    "${tab}:" \
    'fi' \
    > "${fil_rej_tab}"


# Rejected: a retired marker on line 12 and a comment that breaks early on line
# 13, just below a nine-row header that ends at its license row, inside the
# sixteen rows a fixed bound once skipped.
cat << 'EOM' > "${fil_rej_short}"
#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: short_header.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Distributed under the MIT license.


#  Retired marker below the header.
# This comment breaks
# early.
value=1
EOM


# Accepted: an eighteen-row header whose wrapped attribution rows, on lines
# 13 and 17, belong to the header, which ends at its license row.
cat << 'EOM' > "${fil_acc_long}"
#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: long_header.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-4- and GPT-5-series models; most recent:
#   GPT-5.6);
#  Wrapped row inside the header.
# - Anthropic Claude Code (Opus 5.5).
#
# Another row.
#  Wrapped row inside the header.
# Distributed under the MIT license.


value=1
EOM

# Accepted: each #46 form, chains that stay chains, '<' between strings, a
# shift, a redirection beside a test, a long chain member hoisted into a flag,
# quoted captures tested on the keyword's line and under a bare keyword, and
# look-alikes in a string, an AWK program, and a heredoc body, none of which
# the conditional facets report.
cat << 'EOM' > "${fil_acc_cond}"
#!/usr/bin/env bash

if
    ! grep -q 'x' "${fil}"
then
    :
fi

if [[
    "${rc}" -eq 0
        && "$(print_ids "${fil_1}")" \
            == "$(print_ids "${fil_8}")"
        && -s "${fil}"
]]; then
    :
fi

if ((
    BASH_VERSINFO[0] < 4
        || ( BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 4 )
)); then
    :
fi

if [[ -n "${x}" ]] && grep -q y "${fil}"; then
    :
fi

if ! grep -q y "${fil}" || [[ -z "${y}" ]]; then
    :
fi

if (( i + 1 < n )) && [[ -n "${arr[i + 1]}" ]]; then
    :
fi

if
    ! build_bam \
        "${in_sam}" \
        "${in_bam}" \
||
    ! build_cram \
        "${in_sam}" \
        "${in_cram}"
then
    :
fi

if
    ! {
        step_a && step_b
    } > "${log}" 2>&1
then
    :
fi

if
    ! (
        set -o pipefail
        step_a | step_b
    )
then
    :
fi

[[ -n "${x}" ]] \
    || die "x is required."

for retired in \
    scripts \
    analysis
do
    :
done

for item in a b c; do
    :
done

if [[ "${a}" < "${b}" ]]; then
    :
fi

(( mask = 1 << 2 ))
[[ -s "${fil}" ]] && sort < "${fil}" > "${out}"

msg="ends with &&"
note="a plain string that spans lines &&
ends on the next one"
awk '
    $1 > 0 &&
    $2 < 9
' "${fil}"

cat << 'EOS'
if \
    true
then
fi
for x in a b \
    c; do
EOS

if ! out="$(step_a)"; then
    :
fi

while
    line="$(step_b)"
do
    :
done

ok_ab=false

if [[
    -n "${a}"
        && -n "${b}"
]]; then
    ok_ab=true
fi

if [[ "${ok_ab}" == true ]] && grep -q x "${fil}"; then
    :
fi
EOM


# Rejected, one finding each: 'if \' on line 3, 'if ! \' on line 9, a group
# opened on the 'if' line on line 15, a test opened and continued on the 'if'
# line on line 21 with its closer sharing line 22, a '\' after the opener on
# line 26 and inside the brackets on line 27, a trailing '&&' on line 34, '>'
# on a number on line 40, two mergeable chains on lines 44 and 48, items on a
# 'for' line on line 52, 'do' sharing a header's last line on line 60, a
# trailing '&&' outside a test on line 64, a trailing '&&' inside a quoted
# multi-line command substitution on line 68, two mergeable chains with a
# negated member on lines 72 and 76, an unquoted capture tested on line 80, a
# backtick capture under a bare 'while' on line 85, and chain members whose
# test brackets span lines on lines 90, 99, 108, and 121, the last a block's
# last member with nothing after its closer, and a multi-line arithmetic
# expansion in a chain member on line 131, which keyword_indent reports as a
# member that spans lines.
cat << 'EOM' > "${fil_rej_cond}"
#!/usr/bin/env bash

if \
    true
then
    :
fi

if ! \
    false
then
    :
fi

if ! {
    step_a
}; then
    :
fi

if [[ "${a}" == "b" \
    && -n "${c}" ]]; then
    :
fi

if [[ \
    -n "${a}" \
        && -n "${b}"
]]; then
    :
fi

if [[
    -n "${a}" &&
        -n "${b}"
]]; then
    :
fi

if [[ "${#arr[@]}" > 0 ]]; then
    :
fi

if [[ -n "${a}" ]] || [[ -n "${b}" ]]; then
    :
fi

if (( rc != 0 )) || [[ ! -s "${fil}" ]]; then
    :
fi

for item in a b \
    c
do
    :
done

for item in \
    a \
    b; do
    :
done

cd "${dir}" &&
    ls

out="$(
    step_a &&
        step_b
)"

if [[ -n "${a}" ]] && ! [[ -s "${fil}" ]]; then
    :
fi

if ! (( n > 0 )) || [[ -z "${b}" ]]; then
    :
fi

if ! out=$(step_a); then
    :
fi

while
    line=`step_b`
do
    :
done

if [[
    -n "${a}"
        && -n "${b}"
]] && grep -q x "${fil}"; then
    :
fi

if
    grep -q x "${fil}" \
        || ((
            n > 0
                && m > 0
        ))
then
    :
fi

if
    [[
        -n "${a}"
            && -n "${b}"
    ]] \
&&
    grep -q x "${fil}"
then
    :
fi

if
    grep -q x "${fil}" \
&&
    [[
        -n "${a}"
            && -n "${b}"
    ]]
then
    :
fi

if
    grep -q x "${fil}" \
        && step_a $((
            n + 1
        ))
then
    :
fi
EOM


# Rejected: a bare '||' line after a block whose last line has no '\', on line
# 6. Bash cannot parse it, so it is not named '.sh': the syntax contract parses
# every '.sh' file under 'tests/', generated fixtures included.
cat << 'EOM' > "${fil_rej_unparsed}"
#!/usr/bin/env bash

if
    ! build_a \
        "${x}"
||
    ! build_b \
        "${y}"
then
    :
fi
EOM


# Accepted: a wrapped line that starts with a number, a continuation aligned
# under a list item's text, commented-out code, a directive, a decorative rule
# line, a row of '|'-separated labels, a sentence closed inside parentheses,
# and numbered or hanging lines in a heredoc body, none of which the
# comment-shape facets report.
cat << 'EOM' > "${fil_acc_shape}"
#!/usr/bin/env bash

# Count the steps, which run from 1 to
# 5. Each one writes a line.
x=1

# A list explains the cases:
# - first, a case whose text
#   continues under the item's text.
x=2

# if [[ -n "${x}" ]]; then
#     echo "commented-out code"
# fi
x=3

# shellcheck disable=SC2034
y=4

# ---- Legacy section ----
y=5

# label|input|expected output
y=6

# A sentence may close inside parentheses (as this one does.)
y=7

exp="# Step 1: a quoted string's own lines
# 1. are text, not comments
#     even when they hang"
echo "${exp}"

cat << 'EOS'
# 1. A numbered line in a heredoc body
#     hangs past the marker
EOS
EOM


# Rejected, one finding each: a numbered comment on line 3, a '5 and 6.' label
# on line 6, a hanging continuation on line 10, a lowercase start on line 13,
# prose with no terminal punctuation on line 16, and ' -- ' as a dash on line
# 19.
cat << 'EOM' > "${fil_rej_shape}"
#!/usr/bin/env bash

# 1. Number the first step.
x=1

# 5 and 6. Number two steps.
x=2

# A comment whose continuation
#     hangs past the marker.
x=3

# lowercase starts this comment.
x=4

# No terminal punctuation here
x=5

# A dash -- written as two hyphens.
x=6
EOM


# Accepted: arrays named 'arr_' by assignment, with flags, by 'mapfile',
# 'readarray', and 'read -a', in either case; 'mapfile' filling 'MAPFILE';
# 'read' with no '-a'; an associative array assigned after its '-A'
# declaration; two arrays declared on one line; a nameref assigned a list;
# flagless 'arr_' locals given a list later, at once, and after a scalar on
# their line; 'declare -p'; and look-alikes in arithmetic, a string, a comment,
# a command substitution, and a heredoc body.
cat << 'EOM' > "${fil_acc_array}"
#!/usr/bin/env bash

arr_val=( a b )
declare -g arr_all=()
readonly ARR_SEEN=( x )
mapfile -t arr_lines < "${fil_in}"
mapfile -t < "${fil_in}"
readarray -d '' -t arr_items < "${fil_in}"
IFS=',' read -r -a arr_fields <<< "${csv_fields}"
IFS=',' read -ra arr_parts <<< "${csv_parts}"
read -r line < "${fil_in}"
declare -A map_seen=()
map_seen=( [a]=1 )
local -a arr_one arr_two=( a b )
local -n out_ref="${1}"
out_ref=( a b )
local arr_late
local arr_list=( a b )
local nam="x" arr_more=( q )
arr_late=( a )
declare -p arr_val > /dev/null
(( n_mid=(n_lo + n_hi) / 2 ))
echo "values=( a b )"
# values=( a b )
out="$(cmd)"
cat << 'EOS'
values=( a b )
EOS
EOM


# Rejected, one name each on lines 3 to 19: an assignment alone, with
# 'declare -g' and 'readonly', and after '&&'; 'mapfile', 'readarray', and
# 'read -a', alone and clustered as '-ra'; an assignment inside a quoted
# command substitution; the 'local -a' and 'local -A' declarations; the second
# name of a 'local -A' line; a nameref and two scalars named 'arr_'; a list
# after a scalar on a flagless 'local' line; and a list assigned after ';',
# which ends the declaration, reported once.
cat << 'EOM' > "${fil_rej_array}"
#!/usr/bin/env bash

values=( a b )
declare -g all=()
readonly SEEN=( x )
[[ -n "${x}" ]] && extra=( y )
mapfile -t lines < "${fil_in}"
readarray -d '' -t items < "${fil_in}"
IFS=',' read -r -a fields <<< "${csv_fields}"
IFS=',' read -ra parts <<< "${csv_parts}"
out="$(inner=( z ); echo "${inner[0]}")"
local -a vals=()
local -A arr_seen=()
local -A map_ok bad_seen=()
local -n arr_ref="${1}"
local arr_nam="${1}"
local -i arr_len=0
local nam="x" other=( q )
local x=1; ys=( b )
EOM


# Accepted: snake_case names assigned alone, after '&&', and on 'local' and
# 'declare' lines; readonly names in SCREAMING_SNAKE_CASE, with 'readonly' and
# 'readonly -a', one holding digits; a lowercase 'local -r' name, left to
# review; exported names in SCREAMING_SNAKE_CASE or all lowercase, with
# 'export' and 'declare -x'; a camelCase function named after 'export -f';
# names with one uppercase segment, left to review; and look-alikes in a
# string, a comment, and a heredoc body.
cat << 'EOM' > "${fil_acc_var}"
#!/usr/bin/env bash

fil_in="${1}"
local nam_smp="x" n_lines=0
declare -i n_reads=0
readonly DIR_BASE="/tmp"
readonly -a ARR_KEYS=( a b )
readonly N_MAX2=1
local -r fil_ref="${2}"
export PATH="${PATH}:/opt"
export http_proxy="${3}"
declare -x LC_ALL=C
export -f runStep
fil_A="${4}"
bt2_X_set=true
[[ -n "${x}" ]] && n_done=1
echo "a; myVar=1"
# a; myVar=1
out="$(printf '%s' "${fil_in}")"
cat << 'EOS'
a; myVar=1
readonly lower=1
EOS
EOM


# Rejected, one finding each on lines 3 to 25: camelCase names assigned alone,
# on 'local' and 'declare' lines, and after '&&' and 'then'; readonly names not
# in SCREAMING_SNAKE_CASE, alone, mixed-case, and after ';'; exported names
# holding both letter cases, with 'export' and 'declare -x'; camelCase names
# assigned after ';', 'do', a brace, and inside a command substitution; on
# lines 17 to 22, camelCase names assigned after '||', with '+=', with a
# subscript, and after 'else', an UpperCamelCase segment, and two on one line,
# reported once; and on lines 23 to 25, readonly and exported names after a
# brace, inside a command substitution, and after 'then'.
cat << 'EOM' > "${fil_rej_var}"
#!/usr/bin/env bash

myVar="${1}"
local nSamples=0
declare -i NumReads=0
[[ -n "${x}" ]] && fooBar=1
if true; then lastRun=1; fi
readonly dir_base="/tmp"
readonly Dir_Base="/tmp"
x=1; readonly bad_const=2
export Fil_Out="${3}"
declare -x fil_Out=x
local ok=1; badName=2
for x in a; do lastSeen=1; done
{ inBrace=1; }
out="$(inSub=1; echo x)"
[[ -n "${x}" ]] || orVar=1
nCount+=1
arrVals[0]=x
if x; then :; else elseVar=1; fi
Abc_def=1
myVar=1; otherVar=2
{ readonly lower_a=1; }
x="$(export Mixed_b=1)"
if x; then readonly lower_c=1; fi
EOM


# Accepted: top-level calls after each function's declaration, in an 'if' test
# and body, after '&&', and in '$(...)'; a function body and a one-line
# function calling one declared later; and look-alikes before a declaration: an
# array list, 'trap', a longer name, a string, a comment, and a heredoc body.
cat << 'EOM' > "${fil_acc_order}"
#!/usr/bin/env bash

function quick_step() { run_step; }
arr_steps=( run_step finish_step )
trap clean_up EXIT
run_step_all
echo "a; run_step"
# a; run_step
cat << 'EOS'
a; run_step
EOS

function show_help() {
    echo "usage"
}

function main() {
    run_step
    finish_step
}

function run_step() {
    :
}

function finish_step() { :; }

function clean_up() {
    :
}

if show_help; then
    run_step
fi

[[ -n "${1:-}" ]] && finish_step
out="$(run_step)"
main "${@}"
EOM


# Rejected, one finding each: top-level calls before the declaration, alone on
# line 3; after 'if', in '$(...)', and after '&&', 'do', and '!' on lines 4 to
# 10; after ';', '|', a brace, a subshell's '(', 'then', 'else', 'elif',
# 'while', and 'until' on lines 11 to 19; two on line 20, reported once; and on
# line 26, after another function's body closes.
cat << 'EOM' > "${fil_rej_order}"
#!/usr/bin/env bash

set_up
if check_env; then
    :
fi
out="$(get_value)"
[[ -n "${out}" ]] && set_up
for x in a; do check_env; done
( ! check_env )
true; set_up
echo x | check_env
{ set_up; }
( set_up )
if true; then set_up; fi
if false; then :; else set_up; fi
if false; then :; elif check_env; then :; fi
while check_env; do break; done
until set_up; do :; done
set_up; check_env

function set_up() {
    :
}

check_env

function check_env() {
    :
}

function get_value() { echo x; }
EOM


# Accepted: a top-level diagnostic naming its file; inside a function, one
# naming the function after '::', one with the run script and '>', and one
# derived by 'print_context_diag'; the plain helper; a '_func' helper given
# another function; helpers naming their caller with 'BASH_SOURCE[1]' or
# 'FUNCNAME[1]'; look-alikes in a string, a comment, and a heredoc body; and top
# level again after a one-line function and closed bodies.
cat << 'EOM' > "${fil_acc_ctx}"
#!/usr/bin/env bash

echo "error($(basename "${BASH_SOURCE[0]}")):" \
    "top-level code names its file." >&2

# A comment may quote echo "error(check.sh::main):" at top level.

function check_one() {
    echo "error($(basename "${BASH_SOURCE[0]}")::${FUNCNAME[0]}):" \
        "a function names itself." >&2
    echo "error(${0##*/}>check.sh::check_one):" \
        "a library names the run script first." >&2
    echo "warning($(print_context_diag 2)):" \
        "a derived context passes." >&2
    echo_err "the plain helper finds its caller."
    echo_err_func "${func}" "a helper reports for another function."
    echo "echo_err_func ${FUNCNAME[0]} in a string"
    # echo_err_func "${FUNCNAME[0]}" in a comment.
}

function one_line() { :; }

function die_for() {
    echo "error($(basename "${BASH_SOURCE[1]}")):" "on behalf of a file." >&2
}

function note_for() {
    echo "note(${FUNCNAME[1]}):" "on behalf of a function." >&2
}

echo "error(check.sh):" \
    "top level again after the bodies close." >&2

cat << 'EOS'
echo "error(check.sh::main):" "in a heredoc body"
EOS
EOM


# Rejected: a top-level context naming a function on line 3; inside a function,
# contexts naming only the file on lines 7 and 9; and '_func' helpers given
# '${FUNCNAME[0]}' quoted on line 11 and '${FUNCNAME}' bare on line 12; and a
# context that only mentions 'FUNCNAME[1]' as text on line 13.
cat << 'EOM' > "${fil_rej_ctx}"
#!/usr/bin/env bash

echo "error(check.sh::main):" \
    "top-level code names no function." >&2

function check_one() {
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "a function's diagnostic names only its file." >&2
    echo "warning(check.sh):" \
        "a literal file alone." >&2
    echo_err_func "${FUNCNAME[0]}" "the caller passed explicitly."
    echo_note_func ${FUNCNAME} "unquoted, without an index."
    echo "warning(FUNCNAME[1] named):" \
        "a literal mention is not the caller." >&2
}
EOM


# Accepted: a multi-line '[[ ]]' test with its operand and operators at their
# levels and a group laid out from its own line; a comparison continued past
# its left operand; a multi-line '(( ))' test; and a pipeline inside a command
# substitution, which is left to review.
cat << 'EOM' > "${fil_acc_ind}"
#!/usr/bin/env bash

if [[
    -n "${a}"
        && -n "${b}"
        && (
            -z "${c}"
                || -n "${d}"
        )
]]; then
    :
fi

if [[
    "${a_long_left_operand}" \
        == "${b}"
]]; then
    :
fi

if ((
    a > 1
        || b > 2
)); then
    :
fi

if [[
    "$(printf '%s' "${a}" \
        | wc -c)" -gt 1
]]; then
    :
fi
EOM


# Rejected, one departure each: a first operand two levels in on line 4, an
# operator at the operand's level on line 5, a group's operator at its
# operand's level on line 14 and its ')' one level in on line 15, a continued
# comparison at the left operand's level on line 22, and a closer one level in
# on line 23.
cat << 'EOM' > "${fil_rej_ind}"
#!/usr/bin/env bash

if [[
        -n "${a}"
    && -n "${b}"
]]; then
    :
fi

if [[
    -n "${a}"
        && (
            -z "${c}"
            || -n "${d}"
            )
]]; then
    :
fi

if [[
    "${left}" \
    == "${b}"
    ]]; then
    :
fi
EOM


# Accepted: one operand on each line of a multi-line test, a group written on
# one line as one operand, a group laid out over lines, and '&&' inside a
# multi-line command substitution and inside a one-line one.
cat << 'EOM' > "${fil_acc_opd}"
#!/usr/bin/env bash

if [[
    -n "${a}"
        && ( -z "${b}" && -n "${c}" )
        || (
            -z "${d}"
                && -n "${e}"
        )
]]; then
    :
fi

if [[
    "${rc}" -eq 0
        && "$(
            cd "${dir}" && pwd
        )" == "$(cd "${dir}" && pwd)"
]]; then
    :
fi

if ((
    a < 4
        || ( a == 4 && b < 4 )
)); then
    :
fi
EOM


# Rejected, two operands on one line each: in a '[[ ]]' test on line 4, in a
# '(( ))' test beside a group on line 10, after a leading operator on line 17,
# and inside a group laid out over lines on line 25.
cat << 'EOM' > "${fil_rej_opd}"
#!/usr/bin/env bash

if [[
    -n "${a}" && -n "${b}"
]]; then
    :
fi

if ((
    a < 4 || ( a == 4 && b < 4 )
)); then
    :
fi

if [[
    -n "${a}"
        || -z "${b}" && -n "${c}"
]]; then
    :
fi

if [[
    -n "${a}"
        && (
            -z "${c}" || -n "${d}"
        )
]]; then
    :
fi
EOM


# Accepted: a chain under a bare 'if', an 'elif' over a prefix assignment and a
# command that forwards another with its own options, the block form with a
# pipeline continuation, a negated brace group holding a 'case' and closed
# before a redirection, a bare 'while' over a prefix assignment on the
# command's line, a capture from a multi-line command substitution, and a
# multi-line 'for' header.
cat << 'EOM' > "${fil_acc_kwd}"
#!/usr/bin/env bash

if
    [[ -n "${a}" ]] \
        && grep -q x "${b}" \
        || ! cmp -s "${a}" "${b}"
then
    :
elif
    PYTHONDONTWRITEBYTECODE=1 \
    run_capture \
        "label" \
        "${log}" \
        "${TEST_BASH}" "${scr}" \
            --flag "${a}"
then
    :
fi

if
    ! build_fixture \
        "${a}" \
        | grep -q x \
||
    [[ -s "${b}" ]]
then
    :
fi

if
    ! {
        case "${a}" in
            x) printf 'x\n' ;;
        esac
        printf '%s\n' "${b}"
    } > /dev/null 2>&1
then
    :
fi

while
    IFS= read -r line
do
    :
done < "${a}"

if
    out="$(
        printf '%s' "${a}"
    )"
then
    :
fi

for item in \
    "${a}" \
    "${b}" "${c}"
do
    :
done
EOM


# Rejected, one departure each: a chain's first member two levels in on line 4
# and an operator-led member one level in on line 5, a chain member that spans
# lines on line 12, a block's first argument too shallow on line 20, its bare
# '||' one level in on line 21, and the next invocation off its level on line
# 22, a command one level past its prefix assignment on line 29, a subshell's
# closer one level in on line 38, 'then' off its keyword on line 39 and on the
# test's line on line 44, a 'for' item two levels in on line 49 and 'do' off
# its header on line 51, a keyword line whose test goes on past it on lines 55
# and 61, and 'then' after a substitution's closer on line 70.
cat << 'EOM' > "${fil_rej_kwd}"
#!/usr/bin/env bash

if
        [[ -n "${a}" ]] \
    && grep -q x "${b}"
then
    :
fi

if
    run_tool \
        "${a}" \
        && grep -q x "${b}"
then
    :
fi

if
    ! build_fixture \
      "${a}" \
    ||
      [[ -s "${b}" ]]
then
    :
fi

if
    CONFIRM=1 \
        run_tool "${a}"
then
    :
fi

if
    ! (
        set -o pipefail
        printf '%s\n' "${a}" | grep -q x
        )
  then
    :
fi

if
    grep -q x "${a}"; then
    :
fi

for item in \
      "${a}" \
    "${b}"
  do
    :
done

if grep -q x \
    "${a}"
then
    :
fi

if out="$(
    printf '%s' "${a}"
)"; then
    :
fi

if
    out="$(
        printf '%s' "${a}"
    )"; then
    :
fi
EOM


# Rejected: a chain member line without '\' on line 4 and a last test line
# ending in '\' on line 11. Bash cannot parse either, so the file is not named
# '.sh'.
cat << 'EOM' > "${fil_rej_kwd_unparsed}"
#!/usr/bin/env bash

if
    grep -q x "${a}"
        && grep -q y "${b}"
then
    :
fi

if
    grep -q x "${a}" \
then
    :
fi
EOM


succeed "generated Shell source-form fixtures under ${dir_fix}"
