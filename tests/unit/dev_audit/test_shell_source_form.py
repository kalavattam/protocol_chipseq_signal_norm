#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_shell_source_form.py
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


"""
Tests for the deliberately narrow Shell source-form checker.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

from dev.audit.shell_conditionals import (
    FACET_CHAIN,
    FACET_FOR,
    FACET_KEYWORD,
    FACET_LAYOUT,
    FACET_NUMBER,
    FACET_OPERATOR,
    mask_code,
)
from dev.audit.shell_source_form import (
    DIAGNOSTIC_RULE_ID,
    HEREDOC_SEPARATOR_MESSAGE,
    HERESTRING_MESSAGE,
    POSIX_BOOTSTRAP,
    RULE_COMMENT,
    SUPERSEDED_MESSAGE,
    check_text,
    read_array_name,
    read_declared_names,
)
from dev.tools.comment_wrap_format import LICENSE_ROW, find_header_end

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "shell_source_form"
SHAPE_FACETS = frozenset(
    {"numbered_comment", "hanging_indent", "comment_prose"},
)
CONDITIONAL_FACETS = frozenset(
    {
        FACET_CHAIN,
        FACET_FOR,
        FACET_KEYWORD,
        FACET_LAYOUT,
        FACET_NUMBER,
        FACET_OPERATOR,
    },
)


def messages(text: str, path: str = "tool.sh") -> list[str]:
    """
    Return stable messages for one in-memory Shell source.
    """

    return [finding.message for finding in check_text(text, path)]


def diagnostic_messages(text: str, path: str = "tool.sh") -> list[str]:
    """
    Return only direct-echo diagnostic-form messages.
    """

    return [
        finding.message
        for finding in check_text(text, path)
        if finding.rule_id == DIAGNOSTIC_RULE_ID
    ]


def test_accepts_recognized_naming_indentation_and_heredocs() -> None:
    """
    Canonical fixture-defined forms pass the bounded checker.
    """

    text = """
function parse_args() {
    local -a arr_values=()
    declare -ra arr_readonly=()
    cat << 'EOM'
literal text
EOM
    python << PY
print('ok')
PY
}
"""

    assert messages(text) == []


def test_rejects_recognized_noncanonical_forms() -> None:
    """
    The checker reports only its declared simple source forms.
    """

    text = """
function ParseArgs() {
  declare -a values=()
\tcat << EOF
literal text
EOF
}
"""

    output = messages(text)

    assert "recognized function name is not snake_case" in output
    assert "recognized array declaration should use the arr_ prefix" in output
    assert "leading indentation contains a tab" in output
    assert (
        "ordinary Shell-text heredoc should use EOM instead of EOF" in output
    )


def test_function_names_allow_one_leading_underscore() -> None:
    """
    Accept one leading underscore and block two, a capital, or camel case.

    One leading underscore marks a private helper.
    """

    accepted = """
function _sort_qname_bam() {
    :
}
"""
    rejected = """
function __helper() {
    :
}

function _Helper() {
    :
}

function badName() {
    :
}
"""

    findings = check_text(rejected, "tool.sh")

    assert messages(accepted) == []
    assert [item.message for item in findings] == [
        "recognized function name is not snake_case",
        "recognized function name is not snake_case",
        "recognized function name is not snake_case",
    ]
    assert [item.line for item in findings] == [2, 6, 10]
    assert all(
        item.facet == "function_name" and item.blocking for item in findings
    )


def test_indentation_blocks_code_lines_and_skips_string_lines() -> None:
    """
    Block code indentation off a four-space multiple, but not a string's.

    A line that continues a quoted string begins inside it, so its leading
    whitespace is data; a tab there is a literal tab. A line inside a command
    substitution is code, even within double quotes, and so is the line after a
    closed string or a heredoc whose body holds an unpaired quote.
    """

    text = """
arr_calls=(
    "first --fq_1 x\\
 --fq_2 y"
)
awk '
   { print }
' file
  echo after
value="$(
  date
)"
  echo odd
cat << EOM
 it's data
EOM
  echo next
text="a
\tb"
"""

    findings = check_text(text, "tool.sh")
    indentation = [item for item in findings if item.facet == "indentation"]
    tabs = [item for item in findings if item.facet == "literal_tab"]

    assert [item.line for item in indentation] == [9, 11, 13, 17]
    assert all(item.blocking for item in indentation)
    assert [item.line for item in tabs] == [19]


def test_requires_exactly_one_space_before_a_heredoc_delimiter() -> None:
    """
    Reject a missing or repeated heredoc operator separator.
    """

    joined = "\npython - <<PY\nprint('ok')\nPY\n"
    quoted = "\npython - <<'PY'\nprint('ok')\nPY\n"
    widened = "\npython - <<  PY\nprint('ok')\nPY\n"
    indented = "\npython - <<- PY\nprint('ok')\nPY\n"
    separator = (
        "heredoc operator and delimiter must be separated by exactly one space"
    )

    assert messages(joined) == [separator]
    assert messages(quoted) == [separator]
    assert messages(widened) == [separator]
    assert messages(indented) == []


def test_heredoc_separator_excludes_herestrings_and_shifts() -> None:
    """
    Keep herestrings and arithmetic shifts outside the separator facet.
    """

    herestring = '\nIFS="," read -r -a arr_values <<< "${csv_values}"\n'
    bare_herestring = "\nread -r value <<<word\n"
    spaced_shift = "\nvalue=$(( total << width ))\n"
    joined_shift = "\nvalue=$((total<<width))\n"
    guarded_shift = "\nif (( total<<width > limit )); then\n    :\nfi\n"

    assert messages(herestring) == []
    assert HEREDOC_SEPARATOR_MESSAGE not in messages(bare_herestring)
    assert messages(spaced_shift) == []
    assert messages(joined_shift) == []
    assert messages(guarded_shift) == []


def test_rejects_local_array_without_arr_prefix() -> None:
    """
    Recognize the claimed simple local -a declaration boundary.
    """

    assert messages("local -a values=()\n") == [
        "recognized array declaration should use the arr_ prefix",
    ]


def test_associative_array_takes_the_map_prefix() -> None:
    """
    An associative array takes 'map_', in either case; an indexed one 'arr_'.
    """

    accepted = "local -A map_val=()\ndeclare -rA MAP_TIME=()\n"
    rejected = "local -A arr_val=()\ndeclare -A seen=()\n"

    assert messages(accepted) == []
    assert messages(rejected) == [
        "recognized associative array declaration should use the map_ prefix",
        "recognized associative array declaration should use the map_ prefix",
    ]
    assert messages("local -a map_val=()\n") == [
        "recognized array declaration should use the arr_ prefix",
    ]


def test_array_name_accepts_arr_arrays_and_lookalikes() -> None:
    """
    Arrays named 'arr_' pass, as do look-alikes outside array code.
    """

    assert facet_lines("accepted/array_name.sh", "array_name") == []


def test_array_name_rejects_each_misnamed_array_as_blocking() -> None:
    """
    Report each misnamed array, nameref, or scalar once, as blocking.
    """

    relative = "rejected/array_name.sh"

    findings = check_text(
        (FIXTURES / relative).read_text(encoding="utf-8"),
        relative,
    )

    arrays = [item for item in findings if item.facet == "array_name"]

    assert sorted(item.line for item in arrays) == list(range(3, 20))
    assert all(item.blocking for item in arrays)


def test_array_name_reads_assignments_after_then_do_and_else() -> None:
    """
    An assignment after 'then', 'do', or 'else' starts a command too.
    """

    text = (
        "if true; then values=( a ); fi\n"
        "while true; do items=( b ); done\n"
        "if true; then :; else parts=( c ); fi\n"
    )

    assert [item.line for item in check_text(text, "tool.sh")] == [1, 2, 3]


def test_read_declared_names_reads_values_whole() -> None:
    """
    Read each declared name, keeping a list or substitution as one value.
    """

    assert read_declared_names("arr_a arr_b=( a b ) c") == [
        ("arr_a", None),
        ("arr_b", "( a b )"),
        ("c", None),
    ]
    assert read_declared_names("x=$(cmd a b) y") == [
        ("x", "$(cmd a b)"),
        ("y", None),
    ]
    assert read_declared_names("x=1 -- y") == [("x", "1")]
    assert read_declared_names("x=1; ys=( b )") == [("x", "1")]
    assert read_declared_names("x=1 | y") == [("x", "1")]


def test_read_array_name_skips_option_values() -> None:
    """
    Find the array after its options, skipping each option's value.
    """

    assert read_array_name("read", "-r -a arr_x") == "arr_x"
    assert read_array_name("read", "-ra arr_x") == "arr_x"
    assert read_array_name("read", "-aarr_x") == "arr_x"
    assert read_array_name("read", "-d , -a arr_x") == "arr_x"
    assert read_array_name("read", "-r line") is None
    assert read_array_name("mapfile", "-d , -t arr_x") == "arr_x"
    assert read_array_name("mapfile", "-n5 -t arr_x") == "arr_x"
    assert read_array_name("mapfile", "-t") is None


def test_variable_name_accepts_snake_case_constants_and_lookalikes() -> None:
    """
    Snake-case variables, constants, exports, and quoted look-alikes pass.
    """

    assert facet_lines("accepted/variable_name.sh", "variable_name") == []


def test_variable_name_rejects_each_departure_as_blocking() -> None:
    """
    Report a camelCase name, a lowercase constant, and a mixed-case export.
    """

    relative = "rejected/variable_name.sh"
    camel = "spell a variable name in snake_case, not camelCase"
    constant = "spell a readonly name in SCREAMING_SNAKE_CASE"
    exported = "spell an exported project name in SCREAMING_SNAKE_CASE"

    findings = [
        item
        for item in check_text(
            (FIXTURES / relative).read_text(encoding="utf-8"),
            relative,
        )
        if item.facet == "variable_name"
    ]

    assert [(item.line, item.message) for item in findings] == [
        (3, camel),
        (4, camel),
        (5, camel),
        (6, camel),
        (7, camel),
        (8, constant),
        (9, constant),
        (10, constant),
        (11, exported),
        (12, exported),
        (13, camel),
        (14, camel),
        (15, camel),
        (16, camel),
        (17, camel),
        (18, camel),
        (19, camel),
        (20, camel),
        (21, camel),
        (22, camel),
        (23, constant),
        (24, exported),
        (25, constant),
    ]
    assert all(item.blocking for item in findings)


def test_file_name_reports_a_shell_file_name_off_snake_case() -> None:
    """
    Report a '.sh' file name that is not lowercase snake_case, once.
    """

    def read_file_lines(path: str) -> list[int]:
        return [
            item.line
            for item in check_text("", path)
            if item.facet == "file_name" and item.blocking
        ]

    for path in (
        "lib/bash/align_fastqs.sh",
        "tests/unit/test_x2.sh",
        "install/scripts/install_envs_entrypoint.sh",
        "<memory>",
    ):
        assert read_file_lines(path) == []

    for path in (
        "lib/bash/alignFastqs.sh",
        "bin/Align.sh",
        "bin/align-fastqs.sh",
        "bin/align__fastqs.sh",
        "install/scripts/Install.sh",
    ):
        assert read_file_lines(path) == [1]


def test_function_order_accepts_calls_after_declaration() -> None:
    """
    Calls after a declaration, calls inside bodies, and look-alikes pass.
    """

    assert facet_lines("accepted/function_order.sh", "function_order") == []


def test_function_order_rejects_each_early_call_as_blocking() -> None:
    """
    Report each top-level call before its function's declaration once.
    """

    relative = "rejected/function_order.sh"

    findings = [
        item
        for item in check_text(
            (FIXTURES / relative).read_text(encoding="utf-8"),
            relative,
        )
        if item.facet == "function_order"
    ]

    assert [item.line for item in findings] == [
        3,
        4,
        *range(7, 21),
        26,
    ]
    assert all(item.blocking for item in findings)


def test_diagnostic_context_accepts_named_functions_and_lookalikes() -> None:
    """
    Contexts that name their function, or derive it, pass; so do look-alikes.
    """

    relative = "accepted/diagnostic_context.sh"

    assert facet_lines(relative, "diagnostic_context") == []
    assert facet_lines(relative, "func_argument") == []


def test_diagnostic_context_rejects_misnamed_contexts_as_blocking() -> None:
    """
    Block each misnamed context and each _func call given its caller.
    """

    relative = "rejected/diagnostic_context.sh"

    findings = check_text(
        (FIXTURES / relative).read_text(encoding="utf-8"),
        relative,
    )

    assert facet_lines(relative, "diagnostic_context") == [3, 7, 9, 13]
    assert facet_lines(relative, "func_argument") == [11, 12]
    assert all(item.blocking for item in findings if item.facet)


def test_diagnostic_form_blocks_and_context_reads_a_merged_prefix() -> None:
    """
    Block each form finding, and judge a merged prefix's context too.

    A prefix merged with its prose breaks the form, and its context is judged
    as if it stood alone, so one inside a function that names no function, or
    one outside any function that names one, is reported twice.
    """

    text = """
function report() {
    echo "error(tool.sh): text." >&2
    echo "error(tool.sh::report): text." >&2
}

echo "error(tool.sh::report): text." >&2
echo "error(tool.sh): text." >&2
"""

    findings = [
        item
        for item in check_text(text, "tool.sh")
        if item.rule_id == "SHELL.DIAGNOSTIC.FORM"
    ]

    assert sorted((item.line, item.facet) for item in findings) == [
        (3, "diagnostic_context"),
        (3, "diagnostic_form"),
        (4, "diagnostic_form"),
        (7, "diagnostic_context"),
        (7, "diagnostic_form"),
        (8, "diagnostic_form"),
    ]
    assert all(item.blocking for item in findings)


def test_diagnostic_stream_and_type_block() -> None:
    """
    Block an error diagnostic left on stdout and a type not in snake_case.

    Only an error must reach stderr, so a warning without '>&2' passes here.
    """

    text = """
function report() {
    echo "error(tool.sh::report):" \\
        "to stdout."
    echo "warning(tool.sh::report):" \\
        "a warning may go elsewhere."
    echo "error(tool.sh::report):" \\
        "to stderr." >&2
    echo "Error(tool.sh::report):" \\
        "capitalized." >&2
    echo "dryRun(tool.sh::report):" \\
        "camel case." >&2
}
"""

    findings = [
        item
        for item in check_text(text, "tool.sh")
        if item.facet in {"diagnostic_stream", "diagnostic_type"}
    ]

    assert [(item.line, item.facet) for item in findings] == [
        (3, "diagnostic_stream"),
        (9, "diagnostic_type"),
        (11, "diagnostic_type"),
    ]
    assert all(item.blocking for item in findings)


def test_context_basename_reports_basename_of_the_run_script() -> None:
    """
    Report a context naming the run script through basename, in any spelling.

    The parameter expansion passes, and so does the defining file's basename,
    which a login shell's '-bash' cannot reach. So does basename of another
    word, with $0 inside a nested substitution or after the substitution or
    backticks end.
    """

    text = """
function report() {
    echo "error($(basename "${0}")::report):" \\
        "quoted." >&2
    echo "error($(basename $0)::report):" \\
        "unquoted." >&2
    echo "error($(basename -- "${0}")::report):" \\
        "after an option." >&2
    echo "error(`basename $0`::report):" \\
        "in backticks." >&2
    echo "error($(basename "${0}" .sh)::report):" \\
        "with a suffix." >&2
    echo "error($(basename -s .sh "$0")::report):" \\
        "after an option and its argument." >&2
    echo "error($(basename "${0%.sh}")::report):" \\
        "on an expansion." >&2
    echo "error(${0##*/}::report):" \\
        "expanded." >&2
    echo "error($(basename "${BASH_SOURCE[0]}")::report):" \\
        "the defining file." >&2
    echo "error($(basename "$(dirname "$0")")::report):" \\
        "the run script's directory." >&2
    echo "error($(basename "${fil}") $0::report):" \\
        "$0 after the substitution." >&2
    echo "error(`basename "${fil}"` $0::report):" \\
        "$0 after the backticks." >&2
}
"""

    findings = [
        item
        for item in check_text(text, "tool.sh")
        if item.facet == "context_basename"
    ]

    assert [item.line for item in findings] == [3, 5, 7, 9, 11, 13, 15]
    assert all(item.blocking for item in findings)


def test_test_indent_accepts_the_46_levels() -> None:
    """
    Operands, operators, groups, and closers at their levels pass.
    """

    assert facet_lines("accepted/test_indent.sh", "test_indent") == []


def test_test_indent_rejects_each_level_departure() -> None:
    """
    Block each operand, operator, group, comparison, and closer departure.
    """

    relative = "rejected/test_indent.sh"

    findings = check_text(
        (FIXTURES / relative).read_text(encoding="utf-8"),
        relative,
    )

    assert facet_lines(relative, "test_indent") == [4, 5, 14, 15, 22, 23]
    assert all(
        item.blocking for item in findings if item.facet == "test_indent"
    )


def test_test_operand_accepts_one_operand_per_line() -> None:
    """
    One operand per line, one-line groups, and substitutions pass.
    """

    assert facet_lines("accepted/test_operand.sh", "test_operand") == []


def test_test_operand_reports_two_operands_on_one_line() -> None:
    """
    Block each line of a multi-line test that holds two operands.
    """

    relative = "rejected/test_operand.sh"

    findings = check_text(
        (FIXTURES / relative).read_text(encoding="utf-8"),
        relative,
    )

    assert facet_lines(relative, "test_operand") == [4, 10, 17, 25]
    assert all(
        item.blocking for item in findings if item.facet == "test_operand"
    )


def test_keyword_indent_accepts_each_keyword_form() -> None:
    """
    A chain, the block form, single commands, and a 'for' header pass.
    """

    relative = "accepted/keyword_indent.sh"

    assert facet_lines(relative, "keyword_indent") == []
    assert facet_lines(relative, "for_header") == []


def test_keyword_indent_reports_each_departure() -> None:
    """
    Block each chain, block, command, closer, and keyword departure.
    """

    relative = "rejected/keyword_indent.sh"

    findings = check_text(
        (FIXTURES / relative).read_text(encoding="utf-8"),
        relative,
    )
    lines = facet_lines(relative, "keyword_indent")

    assert lines == [4, 5, 12, 20, 21, 22, 29, 38, 39, 44, 55, 61, 70]
    assert facet_lines(relative, "for_header") == [49, 51]
    assert all(
        item.blocking for item in findings if item.facet == "keyword_indent"
    )
    assert all(
        item.blocking for item in findings if item.facet == "for_header"
    )


def test_keyword_indent_reports_a_misplaced_member_backslash() -> None:
    """
    Report a chain line without '\\' and a last test line with one.
    """

    relative = "rejected/keyword_unparsed.txt"

    assert facet_lines(relative, "keyword_indent") == [4, 11]


def test_keyword_indent_leaves_a_long_test_member_to_test_layout() -> None:
    """
    Report a chain member whose test brackets span lines as test_layout only.

    The block-form message would keep the member's brackets spanning lines,
    where the owner text hoists the member. A member holding a multi-line
    arithmetic expansion is no test, so it keeps the block-form message.
    """

    relative = "rejected/conditional.sh"

    assert 99 in facet_lines(relative, "test_layout")
    assert facet_lines(relative, "keyword_indent") == [3, 9, 15, 131]


def test_excludes_posix_bootstrap_from_bash_only_forms() -> None:
    """
    The explicit POSIX bootstrap is not treated as maintained Bash.
    """

    observed = messages(
        "ParseArgs() {\n  :\n}\n",
        "install/scripts/install_envs_entrypoint.sh",
    )

    assert observed == []


def test_accepts_split_direct_echo_diagnostics() -> None:
    """
    Prefix-only first arguments and bounded prose continuations pass.
    """

    text = """
if [[ -z "${value}" ]]; then
    echo "error(test_helpers.sh):" \\
        "TEST_ARTIFACT_ROOT must be an absolute non-root path. This is" \\
        "additional text split across adjacent arguments." >&2
fi
"""

    assert diagnostic_messages(text) == []


def test_rejects_message_joined_to_diagnostic_prefix() -> None:
    """
    A diagnostic prefix and prose may not share the first argument.
    """

    text = (
        'echo "error(test_helpers.sh): TEST_ARTIFACT_ROOT must be an absolute '
        'non-root path." >&2\n'
    )

    assert diagnostic_messages(text) == [
        "recognized diagnostic source line exceeds 79 columns",
        "diagnostic prefix must be the first quoted argument by itself",
    ]


def test_rejects_bad_continuation_shape_and_width() -> None:
    """
    Continuation indentation, quoting, edge spaces, and width are bounded.
    """

    overlong = "x" * 80
    text = (
        'echo "warning(validate):" \\\n'
        '  " leading space" \\\n'
        f'    "{overlong}" trailing\n'
    )

    output = diagnostic_messages(text)

    continuation = (
        "diagnostic continuation must be indented one additional level"
    )
    nonempty = (
        "diagnostic prose argument must be nonempty without edge whitespace"
    )

    assert continuation in output
    assert nonempty in output
    assert "recognized diagnostic source line exceeds 79 columns" in output
    assert "diagnostic final line has an unrecognized source suffix" in output


def test_diagnostic_check_is_stable_and_ignores_literal_text() -> None:
    """
    Repeated scans are stable and heredoc-like text is not a direct command.
    """

    text = """
cat << 'EOM'
echo "error(literal): this is expected output."
EOM
value='echo "error(data): not executable source."'
printf 'error(%s): %s\n' "${name}" "${message}" >&2
echo_err "error(helper): helper-owned output."
"""
    first = check_text(text)

    assert first == check_text(text)
    assert [
        finding for finding in first if finding.rule_id == DIAGNOSTIC_RULE_ID
    ] == []


def test_rejects_echo_split_before_the_diagnostic_prefix() -> None:
    """
    The echo command and prefix belong together on the first source line.
    """

    text = """
echo \\
    "error(run_python.sh): command failed." >&2
"""

    assert diagnostic_messages(text) == [
        "diagnostic echo and prefix must share the first source line",
        "diagnostic prefix must be the first quoted argument by itself",
    ]


def test_diagnostic_width_boundary_is_79_columns() -> None:
    """
    A 79-column continuation passes and an 80-column continuation fails.
    """

    pass_line = f'    "{"x" * 69}" >&2'
    fail_line = f'    "{"x" * 70}" >&2'

    assert len(pass_line) == 79
    assert len(fail_line) == 80
    assert (
        diagnostic_messages(f'echo "debug(worker):" \\\n{pass_line}\n') == []
    )
    assert diagnostic_messages(f'echo "debug(worker):" \\\n{fail_line}\n') == [
        "recognized diagnostic source line exceeds 79 columns",
    ]


def test_rejects_empty_context_and_incomplete_continuation() -> None:
    """
    A context is required and a continued prefix needs diagnostic prose.
    """

    assert diagnostic_messages('echo "error(): message." >&2\n') == [
        "diagnostic script-or-function context must be nonempty",
    ]
    assert diagnostic_messages('echo "note(worker):" \\\n') == [
        "diagnostic continuation is incomplete",
    ]


def test_rejects_single_quoted_diagnostic_prefix() -> None:
    """
    Recognized direct diagnostics use the governed double-quoted form.
    """

    assert diagnostic_messages("echo 'error(worker): message.' >&2\n") == [
        "diagnostic prefix must use a double-quoted first argument",
    ]


def test_split_echo_preserves_rendered_spacing() -> None:
    """
    Adjacent quoted arguments preserve the prior visible diagnostic.
    """

    original = subprocess.run(
        ["bash", "-c", 'echo "error(worker): message text." >&2'],
        check=False,
        capture_output=True,
        text=True,
    )
    split = subprocess.run(
        [
            "bash",
            "-c",
            'echo "error(worker):" \\\n    "message text." >&2',
        ],
        check=False,
        capture_output=True,
        text=True,
    )

    assert original.returncode == split.returncode == 0
    assert original.stdout == split.stdout == ""
    assert original.stderr == split.stderr


def test_rejects_superseded_ordinary_comment_markers() -> None:
    """
    Require '# ' for new ordinary comments.

    'SHELL.COMMENT.FORM' records '#  ' and '#+ ' as superseded rather than as
    compatibility forms, so source written now may not use them.
    """

    header = "\n" * 16
    accepted = f"{header}# One ordinary comment.\nvalue=1\n"
    wide = f"{header}#  One ordinary comment.\nvalue=1\n"
    continued = (
        f"{header}# One ordinary comment,\n#+ continued here.\nvalue=1\n"
    )
    expected = SUPERSEDED_MESSAGE

    assert expected not in messages(accepted)
    assert expected in messages(wide)
    assert expected in messages(continued)
    assert all(
        item.blocking
        for item in check_text(continued, "tool.sh")
        if item.message == expected
    )


def test_superseded_marker_check_spares_owned_syntax() -> None:
    """
    Leave the bounded header, directives, and heredoc bodies alone.

    Each carries separately owned syntax, so a retired ordinary marker inside
    them is not an ordinary comment at all.
    """

    header = "\n" * 16
    directive = f"{header}#  shellcheck disable=SC2034\nvalue=1\n"
    in_header = (
        "#  Copyright row spacing.\n# Distributed under the MIT license.\n"
        "\nvalue=1\n"
    )
    heredoc = f"{header}cat << 'EOM'\n#  Literal body row.\nEOM\n"
    expected = SUPERSEDED_MESSAGE

    assert expected not in messages(directive)
    assert expected not in messages(in_header)
    assert expected not in messages(heredoc)


def test_comment_facets_end_the_header_at_its_license_row() -> None:
    """
    The header ends at its license row, however many rows it has.

    A retired marker just below a short header is reported, and a wrapped
    attribution row inside a long header is not.
    """

    relative = "rejected/short_header.sh"
    facets = ("", "comment_wrap", "retired_marker")
    short = sorted(
        line for facet in facets for line in facet_lines(relative, facet)
    )
    text = (FIXTURES / relative).read_text(encoding="utf-8")
    long = [
        line
        for facet in facets
        for line in facet_lines("accepted/long_header.sh", facet)
    ]

    assert [line for line in short if line < 16] == [12, 13]
    assert wrap_lines(text, relative) == [13]
    assert long == []
    assert find_header_end(["value=1", LICENSE_ROW]) == 0


def wrap_lines(text: str, path: str) -> list[int]:
    """
    Return the lines that the comment-wrap facet reports.
    """

    return [
        finding.line
        for finding in check_text(text, path)
        if finding.rule_id == RULE_COMMENT
        and finding.message.startswith("comment breaks before")
    ]


def test_comment_wrap_fixtures_accept_and_bound_greedy_prose() -> None:
    """
    Report nothing for greedy prose and for breaks on the fit-test edge.

    The accepted script holds every structural boundary the facet recognizes,
    and the boundary script holds breaks that are one column or one unit too
    long to move, so neither may produce any finding. The comment-shape facets
    read the same scripts on their own terms: the boundary script's indented
    command display is a hanging-indent finding.
    """

    for name in ("accepted/comment_wrap.sh", "boundary/comment_wrap.sh"):
        text = (FIXTURES / name).read_text(encoding="utf-8")

        findings = check_text(text, f"tests/{name}")

        assert [i for i in findings if i.facet not in SHAPE_FACETS] == []


def test_comment_wrap_fixture_rejects_one_break_per_block() -> None:
    """
    Report exactly one premature break in each rejected block.

    Blocks are separated by blank lines. Each holds one break, so a facet that
    misses a case or reports a structural boundary changes the count of some
    block.
    """

    name = "rejected/comment_wrap.sh"
    text = (FIXTURES / name).read_text(encoding="utf-8")
    lines = text.splitlines()
    starts = [
        number
        for number, line in enumerate(lines, 1)
        if number > 16 and line.strip() and not lines[number - 2].strip()
    ]
    found = wrap_lines(text, f"tests/{name}")
    per_block = [
        sum(start <= line < end for line in found)
        for start, end in zip(
            starts,
            [*starts[1:], len(lines) + 1],
            strict=True,
        )
    ]

    assert per_block == [1, 1, 1, 1, 1]
    assert all(
        item.facet == "comment_wrap" and item.blocking
        for item in check_text(text, f"tests/{name}")
        if item.message.startswith("comment breaks before")
    )


def facet_lines(relative: str, facet: str) -> list[int]:
    """
    Return the lines of one fixture's findings for one facet.
    """

    path = FIXTURES / relative
    findings = check_text(path.read_text(encoding="utf-8"), relative)

    return [item.line for item in findings if item.facet == facet]


def test_herestring_separator_accepts_one_space_and_lookalikes() -> None:
    """
    One space passes; quotes, comments, heredocs, and shifts are not operators.
    """

    relative = "accepted/herestring.sh"

    findings = check_text(
        (FIXTURES / relative).read_text(encoding="utf-8"),
        relative,
    )

    assert facet_lines(relative, "herestring_separator") == []
    assert findings == []


def test_herestring_separator_rejects_missing_or_doubled_space() -> None:
    """
    Report a missing or doubled space after '<<<' as blocking.

    The facet also reads a command substitution inside double quotes as code.
    """

    relative = "rejected/herestring.sh"

    findings = check_text(
        (FIXTURES / relative).read_text(encoding="utf-8"),
        relative,
    )

    assert facet_lines(relative, "herestring_separator") == [3, 4, 5, 6, 7]
    assert {item.message for item in findings} == {HERESTRING_MESSAGE}
    assert all(item.blocking for item in findings)


def test_function_form_accepts_the_keyword_form_and_lookalikes() -> None:
    """
    The keyword form, an AWK function, and quoted look-alikes pass.
    """

    assert facet_lines("accepted/function_form.sh", "function_form") == []


def test_function_form_rejects_other_declarations_as_blocking() -> None:
    """
    Report each declaration not written 'function name() {'.
    """

    relative = "rejected/function_form.sh"

    findings = [
        item
        for item in check_text(
            (FIXTURES / relative).read_text(encoding="utf-8"),
            relative,
        )
        if item.facet == "function_form"
    ]

    assert [item.line for item in findings] == [3, 7, 11, 15, 19, 24]
    assert all(item.blocking for item in findings)


def test_case_pair_accepts_one_pattern_per_name() -> None:
    """
    A '[_-]' pattern, distinct aliases, and separate statements pass.
    """

    assert facet_lines("accepted/case_pair.sh", "case_pair") == []


def test_case_pair_rejects_split_spellings_as_blocking() -> None:
    """
    Report a name spelled with '_' and '-' apart in one case statement.
    """

    relative = "rejected/case_pair.sh"

    findings = [
        item
        for item in check_text(
            (FIXTURES / relative).read_text(encoding="utf-8"),
            relative,
        )
        if item.facet == "case_pair"
    ]

    assert [item.line for item in findings] == [4, 12, 16, 20, 24, 28]
    assert all(item.blocking for item in findings)


def test_case_indent_accepts_the_arm_levels_and_lookalikes() -> None:
    """
    One-line arms, a continued pattern, nesting, and quoted data pass.
    """

    assert facet_lines("accepted/case_indent.sh", "case_indent") == []


def test_case_indent_rejects_each_level_departure_as_blocking() -> None:
    """
    Report a pattern, a command, and a terminator off its level.
    """

    relative = "rejected/case_indent.sh"

    findings = [
        item
        for item in check_text(
            (FIXTURES / relative).read_text(encoding="utf-8"),
            relative,
        )
        if item.facet == "case_indent"
    ]

    assert [item.line for item in findings] == [4, 10, 13, 18, 22]
    assert all(item.blocking for item in findings)


def test_dry_run_spelling_accepts_the_exact_arm_and_lookalikes() -> None:
    """
    The exact '-dr|--dry[_-]run' arm and names that only start alike pass.
    """

    lines = facet_lines("accepted/dry_run_spelling.sh", "dry_run_spelling")

    assert lines == []


def test_dry_run_spelling_rejects_other_dry_run_arms_as_blocking() -> None:
    """
    Report an arm that adds a dry-run spelling or leaves one of the three out.
    """

    relative = "rejected/dry_run_spelling.sh"

    findings = [
        item
        for item in check_text(
            (FIXTURES / relative).read_text(encoding="utf-8"),
            relative,
        )
        if item.facet == "dry_run_spelling"
    ]

    assert [item.line for item in findings] == [4, 8, 12, 16, 20]
    assert "found '--dry|--dry[_-]run|-dr'" in findings[0].message
    assert all(item.blocking for item in findings)


def test_posix_bootstrap_reports_case_arm_facets_only() -> None:
    """
    Under the bootstrap's path, only the two case-arm facets read the file.
    """

    text = (FIXTURES / "rejected/posix_bootstrap.sh").read_text(
        encoding="utf-8",
    )

    findings = check_text(text, POSIX_BOOTSTRAP)

    assert [(item.line, item.facet) for item in findings] == [
        (8, "case_pair"),
        (12, "dry_run_spelling"),
    ]


def test_inline_comment_accepts_two_spaces_and_lookalikes() -> None:
    """
    Two or more spaces before '#', and '#' outside a comment, pass.
    """

    assert facet_lines("accepted/inline_comment.sh", "inline_comment") == []


def test_inline_comment_rejects_tight_spacing_as_blocking() -> None:
    """
    Report one space before '#', or text directly after it.
    """

    relative = "rejected/inline_comment.sh"

    findings = [
        item
        for item in check_text(
            (FIXTURES / relative).read_text(encoding="utf-8"),
            relative,
        )
        if item.facet == "inline_comment"
    ]

    assert [item.line for item in findings] == [3, 4, 5]
    assert all(item.blocking for item in findings)


def test_literal_tab_accepts_escapes_and_pipe_separators() -> None:
    """
    Tabs written as escapes and '|' separators pass.
    """

    assert facet_lines("accepted/literal_tab.sh", "literal_tab") == []


def test_literal_tab_rejects_each_tab_line_once() -> None:
    """
    Report a tab in a string or heredoc body; leading tabs go elsewhere.
    """

    relative = "rejected/literal_tab.sh"

    findings = check_text(
        (FIXTURES / relative).read_text(encoding="utf-8"),
        relative,
    )

    assert facet_lines(relative, "literal_tab") == [3, 5]
    assert all(item.blocking for item in findings if item.facet)
    assert [
        item.line for item in findings if item.message.startswith("leading")
    ] == [8]


def test_echo_empty_accepts_bare_echo_and_lookalikes() -> None:
    """
    A bare echo passes, as do echo "" in quotes, a comment, and a heredoc.
    """

    assert facet_lines("accepted/echo_empty.sh", "echo_empty") == []


def test_echo_empty_rejects_an_empty_argument_as_blocking() -> None:
    """
    Report echo with one empty argument as a whole command.
    """

    relative = "rejected/echo_empty.sh"

    findings = check_text(
        (FIXTURES / relative).read_text(encoding="utf-8"),
        relative,
    )

    assert facet_lines(relative, "echo_empty") == [3, 4, 5, 6, 7]
    assert all(item.blocking for item in findings if item.facet)


def conditional_findings(relative: str) -> list[tuple[int, str]]:
    """
    Return the line and facet of one fixture's #46 findings.
    """

    path = FIXTURES / relative
    findings = check_text(path.read_text(encoding="utf-8"), relative)

    return [
        (item.line, item.facet)
        for item in findings
        if item.facet in CONDITIONAL_FACETS
    ]


def test_conditional_facets_accept_the_46_forms_and_lookalikes() -> None:
    """
    Each #46 form, chains that stay chains, and look-alikes report nothing.
    """

    assert conditional_findings("accepted/conditional.sh") == []


def test_conditional_facets_report_each_departure_once() -> None:
    """
    Report each #46 departure once, under its own facet, as blocking.

    Maintained Shell reports none of the six facets, so all of them block.
    """

    relative = "rejected/conditional.sh"
    text = (FIXTURES / relative).read_text(encoding="utf-8")

    findings = conditional_findings(relative)

    assert findings == [
        (3, "conditional_keyword"),
        (9, "conditional_keyword"),
        (15, "conditional_keyword"),
        (21, "test_layout"),
        (22, "test_layout"),
        (26, "test_layout"),
        (27, "test_layout"),
        (34, "leading_operator"),
        (40, "number_comparison"),
        (44, "test_chain"),
        (48, "test_chain"),
        (52, "for_header"),
        (60, "for_header"),
        (64, "leading_operator"),
        (68, "leading_operator"),
        (72, "test_chain"),
        (76, "test_chain"),
        (80, "conditional_keyword"),
        (85, "conditional_keyword"),
        (90, "test_layout"),
        (99, "test_layout"),
        (108, "test_layout"),
        (121, "test_layout"),
    ]
    assert {
        item.facet: item.blocking
        for item in check_text(text, relative)
        if item.facet in CONDITIONAL_FACETS
    } == {
        FACET_CHAIN: True,
        FACET_FOR: True,
        FACET_KEYWORD: True,
        FACET_LAYOUT: True,
        FACET_NUMBER: True,
        FACET_OPERATOR: True,
    }


def test_leading_operator_reports_a_block_without_its_backslash() -> None:
    """
    Report a bare operator line whose block above ends without '\\'.
    """

    findings = conditional_findings("rejected/conditional_unparsed.txt")

    assert findings == [(6, "leading_operator")]


def test_mask_code_carries_quotes_across_lines_and_keeps_columns() -> None:
    """
    Mask a string that spans lines and a comment, but not a substitution.
    """

    lines = [
        (1, "x='a &&"),
        (2, "b' && y  # c ||"),
        (3, 'z="$(f "q ||")" ||'),
    ]

    masked = mask_code(lines)

    assert [code for _, _, code in masked] == [
        "x='xxxx",
        "x' && y",
        'z="$(f "xxxx")" ||',
    ]
    assert [len(code) for _, _, code in masked] == [7, 7, 18]


def shape_findings(relative: str) -> list[tuple[int, str]]:
    """
    Return the line and facet of one fixture's comment-shape findings.
    """

    path = FIXTURES / relative
    findings = check_text(path.read_text(encoding="utf-8"), relative)

    return [
        (item.line, item.facet)
        for item in findings
        if item.facet in SHAPE_FACETS
    ]


def test_comment_shape_accepts_wrapped_numbers_lists_and_code() -> None:
    """
    A wrapped number, a list continuation, and commented-out code pass.
    """

    assert shape_findings("accepted/comment_shape.sh") == []


def test_comment_shape_reports_each_departure_as_blocking() -> None:
    """
    Report numbered, hanging, and prose departures once each, as blocking.
    """

    relative = "rejected/comment_shape.sh"
    text = (FIXTURES / relative).read_text(encoding="utf-8")

    assert shape_findings(relative) == [
        (3, "numbered_comment"),
        (6, "numbered_comment"),
        (10, "hanging_indent"),
        (13, "comment_prose"),
        (16, "comment_prose"),
        (19, "comment_prose"),
    ]
    assert all(
        item.blocking
        for item in check_text(text, relative)
        if item.facet in SHAPE_FACETS
    )


def test_comment_shape_skips_inventories_and_proper_names() -> None:
    """
    Skip tagged and one-row function inventories, and lowercase proper names.

    A one-row inventory names a function the file declares; any other lone word
    stays prose, and so does a lowercase start with no capital or digit, and a
    tagged row of more than one word.
    """

    text = """
# check_unity

# _calculate_dep_fct   #LEGACY
# _get_fil_out_part

# siQ mode reads no CRAM.

# bwa-mem2 writes the BAM.

# todo

# lowercase start.

# _first_step   #LEGACY
# fix it later   #TODO

function check_unity() {
    :
}
"""

    findings = [
        (item.line, item.message)
        for item in check_text(text, "tool.sh")
        if item.facet in SHAPE_FACETS
    ]

    assert findings == [
        (11, "begin ordinary comment prose with a capital letter"),
        (11, "end ordinary comment prose with terminal punctuation"),
        (13, "begin ordinary comment prose with a capital letter"),
        (16, "end ordinary comment prose with terminal punctuation"),
    ]
