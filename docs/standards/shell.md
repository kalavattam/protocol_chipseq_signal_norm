
# Shell standard
This document owns maintained Bash runtime, source-layout realization, source form, comments, static analysis, execution semantics, sourcing, wrapper and processing topology, submit bootstrap, parser diagnostics, and Shell-test source form. Shared source-layout semantics belong to [`source_layout.md`](source_layout.md), help semantics to [`help.md`](help.md), literal headers and shebang profiles to [`source_headers.md`](source_headers.md), general test operations to [`testing.md`](testing.md), and placement to [`repository_layout.md`](repository_layout.md).

<br />

## Shell syntax and runtime (`SHELL.SYNTAX`)
**Classification:** `advisory` with deterministic parseability and declared-runtime evidence.

**Scope:** Maintained Shell entrypoints, sourced libraries, installers, fixture recipes, and Shell tests.

Use Bash for maintained Shell except the explicit POSIX environment bootstrap and the Git hooks in `dev/hooks/`. Bash code requires Bash 4.4 or newer and may use arrays, `[[ ]]`, arithmetic evaluation, `mapfile`, process substitution, and other supported Bash features. Parse Bash files with the resolved project Bash and parse `install/scripts/install_envs_entrypoint.sh` and each Git hook with `sh -n`.

Git runs a hook with the committing shell’s environment, which outside `env_protocol` may offer only an old system Bash. A Git hook in `dev/hooks/` is therefore POSIX `sh`, holds no rule, and only hands its input to a repository checker in `env_protocol`, as `dev/hooks/commit-msg` hands the message to `dev/audit/commit_message.py`.

The literal shebang row belongs to `source_headers.md`; this rule owns whether the chosen interpreter and syntax match runtime behavior. Do not claim POSIX compatibility for Bash source.

**Automation:** `tests/contract/repository/test_shell_syntax.sh` parses maintained Shell and checks the Bash floor and the POSIX exceptions, parsing the bootstrap and every file in `dev/hooks/` with `sh -n`. Registry coverage is `subset` because parsing does not prove runtime portability.

**Semantic remainder:** Review external Shell-version behavior and constructs not exercised on all supported hosts.

**Exceptions:** Only the named POSIX bootstrap and the Git hooks in `dev/hooks/`, which hold no rules, use `/bin/sh` semantics.

<br />

## Safe-mode boundaries (`SHELL.RUNTIME.SAFE_MODE`)
**Classification:** `advisory` with deterministic declaration and exception portions.

**Scope:** Directly executed Shell entrypoints, sourced libraries, and test orchestration.

Direct workflow and maintenance scripts normally use `set -euo pipefail` after runtime guards and before substantive work. Sourced libraries must not unilaterally change the caller’s Shell options. Handle expected nonzero statuses explicitly rather than disabling safety for a broad region.

The canonical test runner uses `set -u` and aggregates individual failures intentionally; it is the explicit runner exception. Individual Shell tests use `set -euo pipefail` unless the shared harness requires a narrower, documented control-flow exception.

**Automation:** Source-form contracts inventory recognized safe-mode declarations, ordering, and named exceptions with `subset` coverage.

**Semantic remainder:** Review commands whose status is data, cleanup that must continue after failure, and sourced code that inherits caller options.

**Exceptions:** The canonical aggregate runner may omit `-e` and `pipefail` only while its tests prove complete failure aggregation and final nonzero status.

<br />

## Shell source form (`SHELL.SOURCE.FORM`)
**Classification:** `advisory` with deterministic simple-form portions.

**Scope:** Maintained Bash outside literal help and other heredoc bodies. The `case`-pattern paragraph below also binds the POSIX bootstrap `install/scripts/install_envs_entrypoint.sh`, whose `sh` reads `[_-]` the same way; the rest of this rule does not.

Use four-space code indentation and spaces rather than tabs. Never write a literal tab character anywhere in a line, heredoc bodies included: write a tab that is part of the data as `\t`, with `printf` or `$'\t'`, and use `|` for a separator the code chooses, read with `IFS='|'`, as [`SOURCE.TEXT.TABS`](source_layout.md#literal-tabs-sourcetexttabs) requires. Put lifecycle and public functions before their invocation. Declare every maintained Bash function as `function name() {`, the brace on the declaration line; a one-line body follows the brace on that line. The POSIX bootstrap and the Git hooks, whose `sh` has no `function` keyword, write `name() {`. Keep conditionals and continuations readable, quote expansions unless intentional splitting or globbing is documented, and use arrays for command construction rather than assembled command strings.

When a bracket or arithmetic test (`[[ ]]`, `(( ))`) does not fit one readable line, end its opening line with the opener (`if [[`, `elif [[`, `while [[`, `if ! [[`, or `((` in those positions) and nothing after it, not even `\`. Indent the first operand one level from the opener, put one operand on each line, and begin each continuation line with its operator, `&&` or `||`, one level deeper than the first operand; an operator never ends a line. A parenthesized group inside the test indents its own operators one level further than the group. Put the closer, `]]; then`, `)); then`, or `]]` alone where no `then` follows, on its own line at the opener’s indentation. Write no `\` inside the brackets, since Bash allows a newline there between terms. The one exception is a comparison too long for one line: end the left operand’s line with `\` and begin the next line with the comparison operator (`==`, `!=`, `=~`, and the like), one level further. `(( ))` allows a newline before an operator and needs no exception. The form applies to multi-line tests outside `if` and `while` too:
```bash
if [[
    "${rc}" -eq 0
        && "${out}" == *"'--len_def' has no effect"*
        && -s "${dir_out}/sf.tsv.part.000000"
]]; then
```

Never compare numbers with `<` or `>` inside `[[ ]]`, where those operators compare strings, so `[[ 10 < 9 ]]` is true; write `-lt`, `-gt`, and their kin, or use `(( ))`.

A chain of tests joined by `&&` or `||` becomes one `[[ ]]` when each member is a `[[ ]]` test or a `(( ))` test holding a single comparison of two plain operands (a variable, `${#arr[@]}`, `$#`, or a literal), which the merged test writes with `-eq`, `-ne`, `-lt`, `-le`, `-gt`, or `-ge`. A negated member merges too: its `!` moves inside the merged test, before the member’s own test, which is put in parentheses when it holds `&&` or `||`, so `[[ -n "${x}" ]] && ! [[ -s "${fil}" ]]` becomes `[[ -n "${x}" && ! -s "${fil}" ]]`. A chain that fits on one line merges too, so `if (( rc != 0 )) || [[ ! -s "${fil_out}" ]]; then` becomes `if [[ "${rc}" -ne 0 || ! -s "${fil_out}" ]]; then` (ruled 2026-11-29). Any other chain, one with a command member or a `(( ))` member that holds arithmetic, `&&`, `||`, or a bare truth test, stays a chain. When it does not fit one line, put `if` alone on its line with nothing after it, one member on each line, the first indented one level and each operator-led line one level further, `\` at the end of every member line but the last, since Bash needs it outside the brackets, and `then` alone at the `if` indentation. A negated member carries its own `!` at the start of its line. A member’s brackets stay on one line; hoist a member too long for one line into a variable before the test. A guard, a test whose failure runs a handler, also begins its continuation line with the operator: `[[ -n "${x}" ]] \` then `|| die "..."`.

When a chain member is a command that spans lines, write each member as a block: its invocation one level in, with its `!` at the start of that line when negated, and its arguments and any `|` continuation one level further. Between blocks, put the operator, `&&` or `||`, alone on its own line at the `if` indentation, with no `\` after it, since Bash allows a newline after the operator. Every block but the last ends its last line with `\`, since a line that begins with `&&` or `||` needs one on the line before it. Keep the bare `if` and `then`. The block form applies only when a member spans lines, and `elif` and `while` take it too (ruled 2026-11-29):
```bash
if
    ! build_filter_alignments_fixture_bam \
        "${in_sam}" \
        "${in_bam}" \
||
    ! build_filter_alignments_fixture_cram \
        "${in_sam}" \
        "${ref_fa}" \
        "${in_cram}"
then
```

When `if`, `elif`, or `while` tests a single command, including an assignment from a command substitution, a brace group, or a subshell, and the test does not fit one line, put the keyword alone on its line with nothing after it, neither `\` nor `!`. Put the command on the next line, indented one level and beginning with `!` when negated, and put `then` or `do` alone at the keyword’s indentation. Bash 5 parses `if !` followed by a newline and silently drops the negation, so `!` never ends a line. A brace group or subshell opens on the command’s line as `{` or `(`, after any `!`, and closes alone on its own line at that indentation, with any redirection after the closer; it never opens on the `if` line, as in `if ! {` closed by `}; then`. Quote a command substitution as `"$(...)"`.

A `for` header that runs over more than one line puts `for name in \` alone on its first line, the items on continuation lines indented one level, one per line or a few that read together, each line but the last ending in `\`, and `do` alone at the `for` indentation. Unlike the `if` line, the `\` after `in` stays, since without it Bash reads the next line as a new command. A header that fits on one line keeps `for name in a b c; do`.

In argument-parsing `case` patterns, represent a deliberately supported underscore/hyphen spelling pair with one bounded `[_-]` form, such as `--chunk[_-]size`, rather than duplicating equivalent arms. Keep distinct semantic aliases explicit, and do not use broader `?` or `*` patterns that accept unintended near misses. An arm that accepts dry run spells it exactly `-dr|--dry[_-]run`, the Shell form of the three spellings [`HELP.ALIAS.PUBLIC`](help.md#public-aliases-helpaliaspublic) accepts, so it names no other dry-run spelling and leaves none of the three out.

Apply [`SOURCE.NAMING.SEMANTICS`](source_layout.md) using Shell-native forms. Maintained function names use `snake_case` verb phrases. One leading underscore marks a helper that is not part of a library’s public interface, such as `_sort_qname_bam`; sibling libraries and tests may still call it, and [`help.md`](help.md) applies its private-helper exceptions by this marker. Do not use two leading underscores or a capital letter after the underscore. Local and ordinary variables use `snake_case` noun phrases. Use `csv_*` only for an unparsed comma-separated string, `arr_*` only for a parsed indexed array, `map_*` only for an associative array, declared with `declare -A` or `local -A` (ruled 2026-11-29), and an unprefixed name for a scalar. A nameref (`local -n`) is not an array of its own, so it takes neither prefix, which also keeps it from shadowing a caller’s array of the name it would take. Readonly semantic constants and exported environment contracts use `SCREAMING_SNAKE_CASE`; inherited external environment variables preserve their exact names. Do not use `lowerCamelCase` or `UpperCamelCase` for project-defined functions, variables, or filenames.

Do not promote mutable globals to constant spelling. Controlled project, domain, and tool abbreviations remain acceptable when local and evident; opaque abbreviations remain review candidates. Shell source filenames use lowercase `snake_case`.

Indent `case` patterns one level inside `case`, commands one level inside the pattern, and terminators with their pattern. Use one empty line between adjacent nontrivial arms when it improves scanning; bounded case-arm spacing remains advisory.

Write a heredoc redirection as `<<` or `<<-`, exactly one space, then the delimiter. `<<DELIM` with no separating space is not a maintained form. Write a herestring the same way: `<<<`, exactly one space, then the word. The separator serves the same purpose in both operators — it keeps the redirection legible as an operator followed by its operand — so `<<<"${value}"` is not a maintained form either.

Leave the delimiter unquoted by default. Single-quote it only when the body must reach the command literally: that is, when the body contains `$`, a backtick, or a backslash sequence whose expansion would corrupt the intended value. The presence of such a character does not by itself require quoting, because a body may contain it precisely in order to be expanded. A rendered help heredoc that interpolates current option defaults is the ordinary unquoted case; an embedded interpreter body that must receive `${...}` verbatim is the ordinary quoted case. Quoting is therefore a deliberate literal-semantics decision about intent, not a lexical property of the body, and an unnecessarily quoted delimiter hides whether the body depends on expansion.

Use `EOM` for ordinary Shell-text heredocs. Use a language-specific delimiter such as `PY` for embedded interpreter input. Another meaningful delimiter is permitted when required to avoid a collision or express literal semantics. Heredoc bodies follow their content owner: help bodies follow `help.md`, embedded Python follows Python source expectations, and literal fixtures remain unchanged. Do not reindent or reflow a heredoc without reviewing rendered behavior.

Diagnostics identify the failing script or function and direct errors to stderr. Use `printf` when format control matters; `echo` remains acceptable for simple fixed diagnostics. Do not print success before the operation succeeds.

**Automation:** `dev/audit/shell_source_form.py` checks only fixture-defined simple naming declarations, selected indentation forms, recognized heredoc delimiters, and the exact one-space heredoc operator separator. Its `array_name` facet reports each name on a `local` or `declare` line with `-a` or `-A` that does not begin with `arr_`, or with `map_` when the flags include `-A`, and an indexed array assigned as `name=(`, alone, after `readonly`, or as any name on a `local` or `declare` line without `-a` or `-A`, or filled by `mapfile`, `readarray`, or `read -a`, whose name does not begin with `arr_`. It also reports a nameref, and a `local` or `declare` scalar given a value, named `arr_` or `map_`. Prefixes match in either letter case. It reads masked code, so a string, a comment, or an arithmetic expression is never judged, ends a declaration at an unquoted `;`, `|`, or `&`, and skips an assignment to a name the file declares with `-A` or `-n`; an array first created by `+=`, or by a `read` or `mapfile` call that spans lines, stays review-owned. Maintained Shell reports no `array_name` finding, so the facet blocks through `tests/contract/repository/test_shell_source_form_gate.sh` (ruled 2026-11-30). An exception, for a name that code outside the repository reads or writes, would be registered in `dev/config/rules.toml` under [`GOV.EXCEPTION.OWNED`](governance.md#exceptions-govexceptionowned) with a narrow suppression; none exists. Arithmetic shifts are excluded from that separator facet, because `<<` inside `(( ))` is a shift operator rather than a redirection. A separate facet reports a herestring `<<<` followed by no space or more than one, outside quotes, comments, and heredoc bodies; a command substitution inside double quotes is code, and the quoting is read from the operator’s own physical line. A facet that maintained Shell no longer breaks blocks: `tests/contract/repository/test_shell_source_form_gate.sh` fails on each finding of a blocking facet, asserts the inspected-file count against Git, and warns once with the count of each advisory facet. Another facet reports each line that holds a literal tab, heredoc bodies included, other than a tab in a code line’s leading indentation, which the indentation facet reports; maintained Shell reports none, so it blocks through `tests/contract/repository/test_shell_source_form_gate.sh`. Another facet reports a function declared without the `function` keyword (`name() {`) and a `function` declaration not written `function name() {`: without parentheses, with a space before them, or with the brace on another line. It skips the POSIX bootstrap, and a `function` line whose parentheses hold a parameter list, which is an AWK function inside a quoted program. Another facet, `function_name`, reports a `function name() {` declaration whose name is not lowercase `snake_case` with at most one leading underscore, such as `__helper`, `_Helper`, or `badName`; maintained Shell reports none, so it blocks through `tests/contract/repository/test_shell_source_form_gate.sh`. Another facet, `variable_name`, reads masked code outside the POSIX bootstrap and judges each name on a `local` or `declare` line, after `readonly` or `export`, or assigned at the start of a command (ruled 2026-12-02). It reports a name with a lowercase letter beside an uppercase one, as in camelCase, a `readonly` name not in `SCREAMING_SNAKE_CASE`, and an `export` name or one declared with `-x` that holds both letter cases. It reports at most one name per line and skips a function named after `export -f` or `readonly -f`. Another facet, `file_name`, reports a `.sh` path whose file name is not lowercase `snake_case`, the POSIX bootstrap included. Maintained Shell reports neither, so both block through `tests/contract/repository/test_shell_source_form_gate.sh`. Whether `snake_case` admits a single uppercase segment, such as `fil_A`, stays review-owned, as do an all-lowercase export, which may be an inherited variable, a name declared with `-r` on a `local` or `declare` line, a mutable global spelled as a constant, and a name assigned by `read`, `for`, `mapfile`, or `${name=value}`. Another facet, `function_order`, reads masked code outside the POSIX bootstrap and reports a call, at the top level of a file outside every function body, to a function the file declares with `function name() {` on a later line. A call counts at the start of a line or a command, after `;`, `&&`, `||`, `|`, `!`, `if`, `then`, `do`, or another keyword, and inside `$(...)`; a name in an array list or after `trap` is not a call. Maintained Shell reports no `function_order` finding, so it blocks through `tests/contract/repository/test_shell_source_form_gate.sh`. A call inside a function body to a function declared later, which Bash resolves only when the call runs, and a call through `command`, `eval`, or a variable stay review-owned. The `indentation` facet reports a code line whose leading indentation holds a tab or is not a multiple of four spaces, other than a comment or a line beginning with `)`; a line that begins inside a quoted string an earlier line opened is data, not code, so it is not judged, and a tab at its start is a literal-tab finding. Maintained Shell reports no `indentation` finding, so it blocks through `tests/contract/repository/test_shell_source_form_gate.sh`. Another facet reports an option arm of a `case` statement that spells one name with underscores and with hyphens, as two alternatives or in two arms of the same statement, or a `[_-]` pattern beside a spelling it already covers, in place of one `[_-]` pattern, and an option alternative holding `?` or `*` other than a bare `-*` or `--*` catch-all; each statement keeps its own names, and it also reads the POSIX bootstrap. Another facet, `dry_run_spelling`, reports an option arm of a `case` statement whose dry-run spellings are not exactly `-dr` and `--dry[_-]run`, reading as a dry-run spelling any alternative that, with its hyphens, underscores, and `[_-]` removed and case ignored, reads `dr`, `dry`, or `dryrun`; like the case-pair facet, it also reads the POSIX bootstrap. Another facet, `case_indent`, reads each `case` statement whose `in` ends its line and reports a pattern not one level inside `case`, a line of an arm that spans lines less than one level inside its pattern, and a terminator alone on its line not one level inside its pattern, level with the arm’s commands (ruled 2026-12-01); a pattern continued with `\`, a comment, and a line that begins inside a quoted string are not judged, and it does not read the POSIX bootstrap. Maintained Shell reports no `case_indent` finding since its 12 outlying terminators moved, so it blocks through `tests/contract/repository/test_shell_source_form_gate.sh`; how much deeper than one level a later command line of an arm sits stays review-owned. Six facets realize the conditional forms above, reading `dev/audit/shell_conditionals.py`’s masked copy of each code line, in which quoted text, comments, and heredoc bodies are blanked, with quote state carried across lines, while a command substitution, inside double quotes or not, is read as code, so an operator inside a string or an AWK program is never judged. `conditional_keyword` reports `if`, `elif`, `while`, or `until` followed only by `\`, a line ending in `!`, a brace group or subshell opened on the keyword’s line, and a tested assignment from an unquoted command substitution, `$(...)` or backticks, on the keyword’s line or on the line under a bare keyword. `test_layout` reports a multi-line `[[ ]]` or command-position `(( ))` test whose opening line holds more than its opener, whose closer shares its line with an operand, or that holds a `\` other than before a line beginning with a comparison operator, and one that is a chain member, with `&&` or `||` leading to its opener or following its closer. `leading_operator` reports a code line ending in `&&` or `||`, with or without `\`, and a line holding `&&` or `||` alone whose code line before it does not end in `\`. `number_comparison` reports `<` or `>` inside `[[ ]]` beside an integer literal, `$#`, `$?`, `${#...}`, or `$((...))`. `for_header` reports a multi-line `for` header with items on its first line and one whose last line holds `do` after its items. `test_chain` reports an `if`, `elif`, `while`, or `until` test that is a chain of two or more members joined by `&&` or `||`, each a `[[ ]]` test or a `(( ))` test holding one comparison of two plain operands, at least one of them `[[ ]]`, and a negated member counts as the test it negates. Maintained Shell reports no finding under any of the six, so all six block through `tests/contract/repository/test_shell_source_form_gate.sh`. A seventh facet, `test_indent`, reports a multi-line `[[ ]]` or command-position `(( ))` test whose first operand is not one level past its opener’s line, an operator-led line not one level past the first operand, a parenthesized group opened at a line’s end that does not lay out its operands and operators the same way from its own line or whose `)` does not stand at that line’s indentation, a line beginning with a comparison operator not one level past the line before it, or a closer not at the opener’s indentation. Maintained Shell reports no `test_indent` finding since the form-only sweep, so it blocks through `tests/contract/repository/test_shell_source_form_gate.sh`. Two more facets realize the rest of the form. `test_operand` reports a line of a multi-line test that holds an `&&` or `||` after its leading operator outside the groups and substitutions the line opens itself, so a group written on one line is one operand. `keyword_indent` reports an `if`, `elif`, `while`, or `until` line whose test goes on past it, ending in `\` or leaving a group or substitution open, other than the opener of a multi-line test. It reads the test under a bare `if`, `elif`, `while`, or `until` up to the `then` or `do` at its depth and reports `then` or `do` not alone at the keyword’s indentation, and a last test line ending in `\`. In a chain it reports a first member not one level in, an operator-led member not two levels in, a member that spans lines, which takes the block form, and a member line but the last without `\`. In the block form and a single command it reports an invocation, or a prefix assignment on a line of its own, not one level in, a first continuation line not one level past it, any later continuation line less, and a bare operator off the keyword’s indentation. In every form it reports a group or substitution opened at the test’s depth whose closer does not stand at its opener line’s indentation followed only by a quote, a redirection, a pipe, or `\`. Lines inside a group, a substitution, or a quoted string that an earlier line opened are not judged. The `for_header` facet also reports a multi-line header’s item line not one level in and `do` off the `for` indentation. The lines of a multi-line command substitution inside a test, how much deeper than the first a later continuation line sits, as when a helper forwards a command with its own options, and which `for` items read together stay review-owned; Maintained Shell reports no `test_operand` finding since its form-only sweep, so it blocks through `tests/contract/repository/test_shell_source_form_gate.sh`; since its own form-only sweep, which also moved 21 commands level with their prefix assignments, maintained Shell reports no `keyword_indent` finding either, so it blocks the same way. Each facet this field says blocks does so through that contract; any facet it does not is advisory until its count reaches zero. Whether a delimiter’s quoting is necessary remains review-owned, because no checker can decide expansion intent from the body alone. Shell syntax and related audits provide additional evidence. Coverage is `subset`; no checker claims to parse arbitrary Bash layout, decide readability, or infer quoting intent.

**Semantic remainder:** Review readability, whether a quoted delimiter is genuinely required, continuations beyond the specified conditional form, heredoc semantics, and whether command construction preserves argument boundaries.

**Exceptions:** Generated command fixtures and literal expected output preserve their owned representation.

<br />

## Shell diagnostic source form (`SHELL.DIAGNOSTIC.FORM`)
**Classification:** `advisory` with deterministic recognized-source portions.

**Scope:** Maintained direct `echo` diagnostics whose first argument begins with a repository message-type and script-or-function prefix, and calls of the shared diagnostic helpers in `lib/bash/core/format_outputs.sh`.

Put the complete `message_type(script_or_function):` prefix in the first double-quoted `echo` argument and put diagnostic prose in one or more following double-quoted arguments. Use a lowercase `snake_case` message type and a nonempty script or function identity. End the prefix line with `\`, indent each continuation argument one additional level, and keep stderr redirection on the final line when the diagnostic belongs on stderr.

Keep every physical source line within 79 columns. Break prose at word boundaries into additional adjacent quoted arguments as needed. Do not embed leading or trailing whitespace in a prose argument: `echo` supplies the single separating space between arguments.

```bash
run="${0##*/}"
run="${run#-}"
echo "error(${run}>$(basename "${BASH_SOURCE[0]}")):" \
    "TEST_ARTIFACT_ROOT must be an absolute non-root path. This is" \
    "additional text to make my point about breaking text across multiple" \
    "lines. Let me know if you need more information." >&2
```

Name the reporting context as `<file>::<function>`, where `<file>` is the basename of the file that defines the reporting function (`BASH_SOURCE`) and `<function>` is that function (`FUNCNAME`). When the defining file is not the script that was run, put the run script’s basename (`$0`) and `>` before it, read as “ran, then reached”: `error(submit_download_fastqs.sh>download_fastqs.sh::download_fastq):`. When the two are the same file, name it once: `error(execute_download_fastqs.sh::parse_tbl_dl):`. Outside any function, the context is the file alone, `error(execute_download_fastqs.sh):` or `error(submit_download_fastqs.sh>check_source.sh):`. When no script was run, as under `bash -c` or in an interactive shell, `$0` names the shell, and the context names it the same way: `error(bash>check_inputs.sh::validate_var):`. Take the basename as `${0##*/}` with any leading `-` removed, because a login shell’s `$0` is `-bash` and `basename` reads it as an option. A helper that reports on behalf of another function names that function, not itself. The shared helpers in `lib/bash/core/format_outputs.sh` derive this context; a direct `echo` writes the same visible prefix.

Report through `echo_err`, `echo_warn`, or `echo_note`, which take the calling function themselves. Use `echo_err_func`, `echo_warn_func`, or `echo_note_func` only in a helper that reports on behalf of another function, passing that function’s name; passing `"${FUNCNAME[0]}"` names the caller the plain helper already finds (ruled 2026-10-12).

Use `printf` or a role-appropriate diagnostic helper when formatting, escaping, exact whitespace, or arbitrary content makes adjacent fixed `echo` arguments unsuitable. Preserve the same visible prefix and output-stream contract.

**Automation:** `dev/audit/shell_source_form.py` reports recognized direct-`echo` prefix separation, continuation indentation and quoting, argument-edge whitespace, and 79-column source-width findings. Its `diagnostic_context` facet reports a direct `echo` diagnostic, whose prefix stands alone or is merged with its prose, inside a function, a `function name() {` body closed by `}` at its indentation, whose context holds no `::`, calls no `print_context_diag`, and names no caller through a `${FUNCNAME[1]` or `${BASH_SOURCE[1]` expansion, as a helper reporting on behalf of its caller does, and one outside any function whose context holds `::`. Its `func_argument` facet reports a call of `echo_err_func`, `echo_warn_func`, or `echo_note_func` whose first argument is `${FUNCNAME[0]}` or `${FUNCNAME}`, quoted or not. Both find the command in masked code, so a string or a comment is never judged; whether a context needs the run script and `>` before its file, and whether a function truly reports on behalf of its caller, stay review-owned. Maintained Shell reports no finding under either facet, so both block through `tests/contract/repository/test_shell_source_form_gate.sh` (ruled 2026-11-30); the version guards that run before the helpers load sit at top level, and a `_func` call on behalf of another function names it, so neither is reported and no exception exists. Every other finding this field names is the `diagnostic_form` facet; maintained Shell reports none since its form-only sweep, so it blocks through `tests/contract/repository/test_shell_source_form_gate.sh`, and a prefix merged with its prose cannot pass unreported. The `diagnostic_stream` facet reports a direct `echo` diagnostic of type `error` whose final line does not end in `>&2`, since errors go to stderr; a redirection of an enclosing group or function stays review-owned. The `diagnostic_type` facet reports a direct `echo` whose first argument opens with a word, `(`, a context, and `):` when that word is not a lowercase `snake_case` message type, such as `Error` or `dryRun`. Maintained Shell reports neither, so both block through the same contract. The `context_basename` facet reports a direct `echo` diagnostic whose context takes the run script’s basename with `basename` on `$0` or an expansion of it, such as `${0%.sh}`, in `$(...)` or backticks, whatever options, option arguments, or suffix it takes, which a login shell’s `-bash` breaks, rather than `${0##*/}` with any leading `-` removed; maintained Shell reports none since its two were fixed, so it blocks through the same contract. Focused fixtures provide `subset` coverage.

**Semantic remainder:** Review message type, context identity, wording, output-stream ownership, whether content is truly fixed, and whether a shared helper or `printf` is clearer.

**Exceptions:** Literal expected-output fixtures, heredoc bodies, and externally specified exact diagnostics retain their separately owned representation.

<br />

## Shell source layout (`SHELL.SOURCE.LAYOUT`)
**Classification:** `advisory` with deterministic simple-form portions.

**Scope:** Maintained Shell commands, assignments, arrays, multiline invocations, pipelines, conditionals, loops, `case` arms, functions, heredocs, and result or status-transfer regions.

Realize [`SOURCE.LAYOUT.PARAGRAPHS`](source_layout.md) with Shell syntax. Keep related assignments, validations, command-array construction, and short invocations contiguous. Put one blank line between distinct setup, acquisition, validation, transformation, side-effect, cleanup, dispatch, and result or status phases.

Put a blank-line boundary before and after each noncompact sibling conditional, loop, or `case` dispatch. Keep `elif`, `else`, `fi`, `done`, individual `case` arm terminators, and `esac` attached to the construct they complete. A direct single-transfer guard may remain compact with a related validation sequence.

Review multiline commands, command arrays, assignments, pipelines, and repeated `case` arms for both hyper-density and mechanical fragmentation. Preserve argument boundaries with arrays and quote expansions according to `SHELL.SOURCE.FORM`; Shell multiline arrays and invocations use continuation syntax and do not acquire a trailing comma. Break long invocations at semantic argument groups and use stable continuation indentation rather than visual alignment.

A multiline invocation’s first line names only what runs: the command, plus its subcommand (`samtools view`) or, for an interpreter, its script (`"${TEST_BASH}" "${ROOT_REPO}/bin/execute_align_fastqs.sh"`). End that line with `\` and put every argument and option on continuation lines indented one level, either one per line or several on a line when they form one group by meaning, such as a record’s fields:
```bash
write_sam_line \
    'q_low' '99' 'chrS' '851' '5' '10M' \
    '=' '901' '60' "${seq_dia}" "${qua_dia}"
```

Do not start the arguments on the command’s line, as in `write_opt_set pe pe 50 \`. A diagnostic keeps the first-line prefix that [`SHELL.DIAGNOSTIC.FORM`](#shell-diagnostic-source-form-shelldiagnosticform) prescribes, a conditional keeps the form in [`SHELL.SOURCE.FORM`](#shell-source-form-shellsourceform), and a line that ends before `|`, `&&`, `||`, or a redirection may carry its command’s arguments, since the break falls between commands rather than inside one. `source_helpers` and `source_helpers_submit` keep their leading arguments on the first line, as in `source_helpers "${dir_fnc}" \` and `source_helpers_submit "${0##*/}" "${dir_scr}" \`, with one module per continuation line: those arguments say where the modules come from, so they belong with what runs.

Environment assignments that prefix a command on lines of their own stand at the command’s indentation, one to a line, since they are part of what runs rather than arguments, and the arguments sit one level further (ruled 2026-12-01):
```bash
PYTHONDONTWRITEBYTECODE=1 \
ROOT_REPO="${ROOT_REPO}" \
python3 -m dev.audit.help_style \
    --root "${ROOT_REPO}"
```

Keep `if`/`elif`/`else`/`fi`, loops and `done`, `case` and `esac`, function declarations, and heredoc boundaries syntactically connected. Apply compact-guard and transfer semantics to `return`, `exit`, `break`, and `continue`, and separate a transfer after substantive diagnostics, mutation, cleanup, or result preparation.

Use `echo` for one simple blank output line, and write it with no argument at all: `echo`, not `echo ""`. The empty argument contributes nothing to the emitted line and only obscures that the line break itself is the whole purpose of the call. Continue to use `printf` when formatting, escaping, exact data, or portability of arbitrary content matters; this narrow form does not convert every `printf '\n'` call.

`X`, `Y`, and `Z` remain evidence concepts under [`SOURCE.LAYOUT.CANDIDATES`](source_layout.md). This standard establishes no numeric values before a representative Shell pilot that measures multiline commands, arrays, assignments, pipelines, and status-transfer regions.

**Automation:** `dev/audit/shell_source_form.py` reports `echo ""` or `echo ''` as a whole command, outside quotes, comments, and heredoc bodies, under this rule; maintained Shell has none, so the facet blocks through `tests/contract/repository/test_shell_source_form_gate.sh`. Under a bare `if`, `elif`, `while`, or `until`, the `keyword_indent` facet of [`SHELL.SOURCE.FORM`](#shell-source-form-shellsourceform) reports a prefix assignment whose command stands at another indentation, and a first continuation line not one level past its command. No Shell semantic-layout checker, density producer, candidate schema, or threshold fixture implements the rest of this rule. Existing source-form, line-length, wrapper, and ShellCheck audits cover only their registered subsets.

**Semantic remainder:** Review paragraph boundaries, pipeline and command grouping, guard compactness, transfer separation, quoting-sensitive wraps, and whether comments, arrays, intermediate state, or helper extraction best resolve a candidate.

**Exceptions:** Shell-required connected syntax and literal heredoc bodies retain their owned form. Generated commands and fixtures require owned applicability exclusions; other deviations use the governed exception process.

<br />

## Shell comments (`SHELL.COMMENT.FORM`)
**Classification:** `advisory` with deterministic marker, wrap, spacing, and attachment opportunities.

**Scope:** Ordinary full-line, continuation, paragraph-separator, and inline comments in maintained Shell source outside literal heredoc bodies.

Apply [`SOURCE.COMMENT.ATTACHMENT`](source_layout.md). Begin each nonempty ordinary comment line with `# ` and use exactly `#` for an empty separator inside a multiline comment. Use one blank line before a phase comment and no blank line between the comment and the paragraph it governs.

Inline comments use two spaces before `#` and one space after it when Shell tokenization and the surrounding construct permit an inline comment. Keep them short; promote an overlong explanation to an attached preceding block or maintained documentation.

Two spaces is a minimum rather than a required column. A run of adjacent inline comments may be aligned to one shared column when both bounds hold: the longest aligned line stays within 79 columns, and the alignment column is at or below column 40. Otherwise the two-space minimum applies to every line in the run. [`SOURCE.DELIMITED.MULTILINE`](source_layout.md) prefers one continuation indentation level over fragile visual alignment, and that preference stands: it governs continued code, whose alignment column is owned by the enclosing construct and therefore moves whenever the construct is renamed, rewrapped, or reindented. An inline-comment column is owned by the comment run instead, is reflowed as one unit, and is bounded — which is what these two limits do, keeping a single long member from dragging the run toward the margin or past it. Beyond either bound the alignment becomes the fragile kind, and the minimum applies. Alignment is permitted here, never required.

Ordinary comment prose uses sentence capitalization, complete sentences, and terminal punctuation, and wraps greedily through column 79 under [`SOURCE.PROSE.WRAP`](source_layout.md#greedy-ordinary-source-prose-sourceprosewrap). Shebangs, source headers, ShellCheck directives, generated markers, parameter expansions, and literal fixtures retain their separately owned syntax. The `#  ` and `#+ ` ordinary-comment forms are superseded, and the bounded `S3-MIG-005` migration removed them from maintained Shell; they are not documentation markers or compatibility forms.

**Automation:** `dev/audit/shell_source_form.py` reports the retired `#  ` and `#+ ` ordinary-comment markers outside the bounded source header, ShellCheck directives, and heredoc bodies. The bounded source header ends at its license row, as [`SOURCE.HEADER.STRUCTURE`](source_headers.md#header-structure-and-profiles-sourceheaderstructure) bounds it, not at a fixed row. That facet exists because the marker is the one part of this rule a checker can decide alone, and because new source kept acquiring the retired form by imitating unmigrated neighbors rather than by reading this rule. Maintained Shell reports none since the `S3-MIG-005` migration, so this `retired_marker` facet blocks through `tests/contract/repository/test_shell_source_form_gate.sh` (ruled 2026-11-30). The same checker reports a premature break in ordinary comment prose: two adjacent full-line comments at one indentation where the next line’s first word, or the bracketed or quoted unit that word opens, still fits through column 79 after the line above. It excludes the structural boundaries this rule recognizes: the bounded source header, ShellCheck directives, fenced verbatim blocks, a following list item or tagged item such as `TODO:`, a line within a block that already holds a list item unless it is indented under that item, an indented display that no list item introduces, a following line that begins a formula (an opening bracket or a digit, on a line holding ` = `), and inventories of adjacent one-identifier rows such as a function list. Any other formula or multiword unit the checker cannot recognize stays review-owned. `dev/tools/comment_wrap_format.py` refills the paragraphs this facet reports, under the same exclusions, when run with `--write`. Maintained Shell reports no premature break, so this `comment_wrap` facet blocks through `tests/contract/repository/test_shell_source_form_gate.sh`. No checker implements the remainder: attachment, prose quality, and the distinction between an ordinary comment and separately owned syntax stay review-owned, and no migration fixture set exists. Another facet reports an inline comment with fewer than two spaces before its `#`, or with text directly after the `#`, outside the bounded header and heredoc bodies; maintained Shell reports none, so it blocks through `tests/contract/repository/test_shell_source_form_gate.sh`. Both inline-alignment bounds are measurable and could be checked once a facet exists; none reports them today, so an aligned run is review-owned like the rest of this rule. Three more facets realize [`SOURCE.COMMENT.ATTACHMENT`](source_layout.md#comment-attachment-sourcecommentattachment)’s shape and prose obligations: `numbered_comment`, `hanging_indent`, and `comment_prose`, as that rule’s Automation field describes. Maintained Shell reports no finding under any of them since their comment-only sweep, so all three block through the same contract.

**Semantic remainder:** Review comment role, attachment, usefulness, directive boundaries, heredoc context, whether an aligned comment run improves scanning, and whether the explanation belongs in help or maintained documentation.

**Exceptions:** Separately owned shebangs, headers, directives, generated content, and literal heredocs or fixtures are applicability exclusions rather than ordinary-comment exceptions.

<br />

## Source directives and roles (`SHELL.SOURCE.DIRECTIVES`)
**Classification:** `advisory` with deterministic recognized-policy portions.

**Scope:** Bash `source` directives, source-only libraries, dual-role helpers, and direct-execution guards.

Resolve repository libraries from a path anchored to the current source file, not the caller’s working directory. Use the shared source helper when repeated sourcing must be idempotent. A source-only library returns to its caller and must not execute workflow work while loaded. A dual-role file separates definitions from an explicit direct-execution guard.

Place ShellCheck source directives immediately above the source operation they describe and keep their target accurate. Do not use a directive to conceal a dynamically unresolved path when the repository can compute a stable source path.

**Automation:** `dev/audit/source_policy.py` discovers current maintained Shell paths and checks recognized source anchoring, direct guards, help sourcing, and role contracts with `subset` coverage.

**Semantic remainder:** Classify source-only versus dual-role intent and assess dynamic paths that static analysis cannot resolve.

**Exceptions:** Environment activation hooks may source an externally supplied path only when the public input contract validates it before use.

<br />

## Shell static analysis (`SHELL.STATIC_ANALYSIS`)
**Classification:** `advisory` with deterministic inventory and provenance evidence.

**Scope:** Maintained Bash entrypoints, sourced libraries, installers, fixture recipes, and Shell tests discovered by the repository ShellCheck runner.

Run ShellCheck through `dev/audit/run_shellcheck.sh` with external-source following and the repository source path. The runner uses `${CONDA_PREFIX}/bin/shellcheck` directly, requires that path to be executable, and verifies version 0.10.0; it never selects ShellCheck through `PATH`. Check maintained Bash with `--shell=bash`, exclude `install/scripts/install_envs_entrypoint.sh` and the Git hooks in `dev/hooks/` from that set, and check them separately with `--shell=sh`. An ambient Homebrew or system executable is not repository evidence.

Keep statically resolvable `source=` directives exact. Use `SC1090` or `SC1091` suppressions only for genuinely dynamic or externally supplied sources. Every suppression has a narrow owner, rationale, and review trigger. A clean inventory is evidence, not automatic promotion to blocking enforcement.

Treat ShellCheck status 0 as a completed clean inventory and status 1 as a completed inventory with findings. Any other status is an infrastructure failure. Retain raw structured findings plus the executable, version, language-specific and total file counts, finding counts, raw statuses, and final status with each validation run.

**Automation:** `dev/audit/run_shellcheck.sh`, fixture-backed status and discovery contracts, and the registered command check explicit executable provenance in activated and non-activated caller contexts, Bash/POSIX splitting, invocation flags, structured evidence, and status classification with `subset` coverage. ShellCheck diagnostics remain upstream facets beneath this owner.

**Semantic remainder:** Review false positives, dynamic-source intent, suppression scope, portability, and whether findings should become blocking repository contracts.

**Exceptions:** A suppression does not authorize use of an executable outside `env_protocol` or conceal a statically resolvable repository source.

<br />

## Shell line length (`SHELL.LINE_LENGTH`)
**Classification:** `advisory` with deterministic bounded-pilot portions.

**Scope:** Maintained Shell source outside exempt heredoc, URL, checksum, regex, parser-label, and fixture-literal contexts.

Keep ordinary Shell source within 79 columns when a readable split preserves behavior. Prefer semantic command-array and condition boundaries. Direct `echo` diagnostics follow `SHELL.DIAGNOSTIC.FORM`; do not split indivisible URLs, checksums, regular expressions, literal repository paths, or literal interface text merely to satisfy a count.

**Automation:** `tests/contract/repository/test_shell_line_length.sh` reports repository-wide candidates and strict bounded pilots. Coverage is `subset`, not `exact`.

**Semantic remainder:** Decide whether a line is indivisible and whether a proposed split improves readability without changing quoting or execution.

**Exceptions:** Owned literal and indivisible forms remain documented checker exclusions.

<br />

## Unknown-option diagnostics (`SHELL.PARSER.UNKNOWN_OPTION`)
**Classification:** `deterministic` for recognized parser roles.

**Scope:** Maintained top-level Shell parsers and local function parsers.

An unknown option emits the repository-standard error through the role-appropriate helper, preserves the exact offending token, emits applicable help, and returns or exits with status 1. Report it through `echo_err`, which names the function inside one and the script outside, as [`SHELL.DIAGNOSTIC.FORM`](#shell-diagnostic-source-form-shelldiagnosticform) describes, not through a `_func` variant given the parser’s own name (ruled 2026-11-30). Do not silently shift or reinterpret an unknown option as a positional value.

**Automation:** `dev/audit/unknown_option_helpers.py` emits `SHELL.UNKNOWN_OPTION` summary evidence and maps its message, helper, help, and status facets to this owner; the helper facet wants `echo_err` in every parser role. Focused fixtures provide `subset` coverage for recognized parser forms.

**Semantic remainder:** Identify forwarding and parser roles not represented by the recognized source forms.

**Exceptions:** A command that intentionally forwards an option must document the forwarding boundary and stop local parsing before that token.

<br />

## Wrapper topology (`SHELL.WRAPPER_TOPOLOGY`)
**Classification:** `advisory` with deterministic lifecycle and interface portions.

**Scope:** Maintained `execute_*.sh`, `submit_*.sh`, related user-facing wrappers, and their sourced libraries.

A wrapper owns user-interface orchestration: runtime guard, safe mode, source resolution, help and argument parsing, validation, environment handling, command construction, dispatch, and final status. Keep full help in one centralized owner and route help semantics to `help.md`.

Execute wrappers own user-facing orchestration and select serial, GNU Parallel, or Slurm dispatch. They construct the submit-worker command and may invoke it directly, through Parallel, or through `sbatch`. Submit wrappers are bounded worker entrypoints: they validate one worker payload, resolve task-specific selection such as `SLURM_ARRAY_TASK_ID`, and invoke the processing primitive without resubmitting work. Shared processing functions own reusable per-item computation and must not acquire wrapper parsing, environment activation, engine selection, or scheduler policy. Build commands as arrays and preserve dry-run output from the same argument vector used for execution.

Separate debug printing, state mutation, command construction, and dispatch once any block becomes more than a few lines. Debug helpers are read-only and return success when debugging is disabled. State-conversion helpers perform one transformation and leave validation separate. A helper that writes a global documents that generated global and its type through `help.md`.

Do not encode brittle repository-wide script counts. Discover maintained wrappers from owned paths and classify explicit compatibility delegates separately.

**Automation:** Wrapper-style, interface, and source-policy contracts check recognized lifecycle, centralized help, command arrays, dry-run parity, and directory contracts with `subset` coverage.

**Semantic remainder:** Review responsibility placement, environment lifetime, dispatch equivalence, and behavior-sensitive command changes.

**Exceptions:** A compatibility delegate may omit ordinary lifecycle stages only when it performs no independent work and has an explicit migration owner.

<br />

## Processing boundaries (`SHELL.PROCESSING.BOUNDARY`)
**Classification:** `advisory` with deterministic dependency-direction portions.

**Scope:** Execute, submit, and processing functions and the calls among them.

Execute wrappers dispatch submit-worker commands serially, through Parallel, or through Slurm. Submit wrappers validate and adapt one dispatched unit, then call the reusable processor; they do not submit a second scheduler job or duplicate the processor. Processing functions receive validated values, perform bounded workflow work, and return status; they do not parse top-level CLI options, emit top-level help, activate the project environment, select an execution engine, or submit scheduler jobs.

Keep local, Parallel, and Slurm paths behaviorally aligned at the processing boundary. Mode-specific setup that changes the processor’s required inputs is explicit and tested.

**Automation:** Dependency and wrapper contracts inspect recognized calls and retired topology with `subset` coverage.

**Semantic remainder:** Decide whether setup belongs to orchestration or reusable processing and whether execution engines remain equivalent.

**Exceptions:** A scheduler-only packaging helper may live beside submit logic when it has no local processing responsibility.

<br />

## Submit bootstrap (`SHELL.SUBMIT.BOOTSTRAP`)
**Classification:** `advisory` with deterministic recognized-interface portions.

**Scope:** Maintained submit wrappers, compatibility delegates, and source helpers used before submission.

A submit wrapper retains its approved Bash declaration even when intentionally non-executable. Before scheduler or environment work, it establishes the Bash version contract, distinguishes sourced from direct use, resolves repository sources, and runs `main` only under the direct-execution guard. A worker-only wrapper rejects an unsupported Bash with top-level status 1 before newer syntax or side effects; functions return status rather than exiting the caller.

Direct submit interfaces must not source another submit wrapper as implementation. A compatibility submit interface delegates explicitly to its canonical owner, preserves arguments and status, and performs no competing orchestration. Guards and compatibility decisions precede work with side effects. When helper discovery genuinely depends on user-supplied `--dir_scr`, bootstrap parsing collects only that value, resolves the helper root, and delegates all ordinary parsing and orchestration to the owned lifecycle.

**Automation:** `dev/audit/source_policy.py --submit-bootstrap` and runtime interface contracts emit shebang, mode, source-contract, compatibility, guard-order, guard-contract, and direct-contract facets beneath this owner. Coverage is `subset`.

**Semantic remainder:** Review environment ordering, scheduler semantics, and whether a delegate remains justified.

**Exceptions:** Only registered compatibility delegates may omit independent `main` orchestration.

<br />

## Startup sourcing (`STARTUP.SOURCING`)
**Classification:** `advisory` with deterministic isolation-load evidence.

**Scope:** Maintained sourceable files below `lib/bash/`.

Every sourceable library loads in isolation after its declared prerequisites are available, defines behavior without starting a workflow, and leaves the caller in control. Load-time code may establish constants and definitions but must not parse CLI arguments, invoke production commands, or exit the caller.

**Automation:** `tests/contract/repository/test_startup_sources.sh` sources every maintained library in isolation and reports load failures or immediate exits. Coverage is `subset`.

**Semantic remainder:** Review global mutation, traps, option changes, expensive initialization, and side effects not detected by isolation loading.

**Exceptions:** None permit production workflow execution at source time.

<br />

## Embedded programs in Shell (`SHELL.EMBED.PROGRAMS`)
**Classification:** `advisory` while unconverted cases remain; blocking once the source-derived inventory reaches zero.

**Scope:** Programs that maintained Shell carries as strings or heredocs, and scripts or stub executables that a test writes at run time.

Realize [`SOURCE.EMBED.PROGRAMS`](source_layout.md) with these limits, counted in program lines:
- Inline Bash (`"${TEST_BASH}" -c '...'` or `bash -c '...'`): one line, a single command. Longer Bash becomes a named function in the same file or in `tests/support/`. Moving it costs nothing, since it stays in the same language, and inline Bash escapes `shellcheck`.
- `awk`: three program lines, enough for a one- or two-rule filter beside its single use.
- `perl`: none. A `perl` program is rewritten in `gawk`, which `env_protocol.yml` pins; `perl` reaches the environment only as another package’s dependency, at no version this repository chooses.
- `sed`: one line.
- Python: `python -c` with one line, and no heredocs.
- A test that writes a script or stub executable at run time, with a heredoc, `printf`, or `cat`, embeds a program of the script’s language, whatever its length, and the program moves to its home. A fixture recipe that writes a stub into its root’s `tool/` is writing it to that home, so the recipe’s heredoc is not an embedded program.

In `lib/` and `bin/`, an AWK program whose input is sequencing or alignment records (from `samtools view`, from `zcat` or `gzip -cd`, or from a BAM, SAM, CRAM, FASTQ, BED, or bedGraph file) lives in `lib/awk/` and runs as `gawk -f`, whatever its length. A change to one of those files carries a full-library timing in its proof.

[`awk.md`](awk.md) owns the form, documentation, and checking of each `.awk` file.

Inline `sed` keeps to the forms that BSD and GNU `sed` share, since it runs on the system `sed`: macOS has BSD `sed`, and the cluster has GNU. GNU-only forms are flagged: `-i`, `-r`, `-z`, the `\+`, `\|`, and `\?` escapes, and long options.

**Automation:** `dev/audit/embedded_programs.py` counts each kind above in maintained Shell, outside heredoc bodies and quoted strings, with `subset` coverage: Python heredocs and multi-line `-c` programs, multi-line `bash -c`, AWK over three lines, multi-line and GNU-only `sed`, and `perl`. It does not judge an AWK call’s input.

**Semantic remainder:** Judge an `awk` call’s real input, which can follow the program’s closing quote, and whether a short program reads better as a named function.

**Exceptions:** A `sed` that fills a run-time value into a recipe-built template is a one-line `sed` and needs no exception.

<br />

## Shell-test source form (`SHELL.TEST.SOURCE_FORM`)
**Classification:** `advisory` with deterministic recognized-structure evidence.

**Scope:** Maintained Shell tests below `tests/contract/` and `tests/integration/`.

Individual Shell tests declare Bash, enable ordinary safe mode, set `TEST_NAME`, source `tests/support/test_helpers.sh`, report through the shared harness, and call `finish` when they reach normal completion. Tests use harness-provided scratch and log roots rather than repository-relative ad hoc paths.

For a multiline assertion or capture helper call, put the helper name on its own line and each helper positional argument on its own continuation line. Keep one short human-readable label as one quoted argument, attach explanatory comments to the call they introduce, and separate adjacent multiline helper-call blocks with one empty line except inside Shell control-flow conditions.

`testing.md` owns taxonomy, gates, fixtures, evidence, cleanup, and result semantics. The aggregate runner is not an individual test and follows its explicit safe-mode and reporting exceptions.

**Automation:** The test-layout contract scans contract, local, Parallel, and ordinary Slurm Shell tests and maps source-form findings to this owner. Coverage is `subset` for conditional and generated forms.

**Semantic remainder:** Review clarity, appropriate helper reuse, and intentional early-exit paths.

**Exceptions:** A test that cannot reach `finish` after a fatal prerequisite must record that disposition through the shared helper.
