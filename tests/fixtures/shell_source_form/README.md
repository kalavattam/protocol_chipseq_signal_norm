
# Shell source-form test fixtures
These fixtures are synthetic micro-fixtures for fast, deterministic tests of facets of the bounded Shell source-form checker in `dev/audit/shell_source_form.py`. The comment-wrap facet realizes [`SOURCE.PROSE.WRAP`](../../../docs/standards/source_layout.md) for ordinary Shell comments under [`SHELL.COMMENT.FORM`](../../../docs/standards/shell.md); the other facets realize parts of [`SHELL.SOURCE.FORM`](../../../docs/standards/shell.md).

They are intentionally small and hand-checkable. Running `make.sh` regenerates the fixture set deterministically.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/shell_source_form/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

Each directory names the verdict the checker must return for the script inside it, except `format/`, whose pair claims a rewrite by `dev/tools/comment_wrap_format.py` rather than a verdict. The recipe writes and does nothing else; which lines the checker must report is asserted in `tests/unit/dev_audit/test_shell_source_form.py`.

Because the outputs are ignored, they are invisible to the checker’s own discovery, which asks Git for maintained Shell paths, so the rejected script never reaches a repository-wide run.

<br />

## Files
Readable provenance:
- `make.sh`

Generated scripts the checker must accept:
- `accepted/comment_wrap.sh`: greedily wrapped comment prose, a blank-comment paragraph separator, a list with an indented continuation, a `-` list with `+` child items, a `TODO:` item, a function inventory, a ShellCheck directive, an indented comment inside a function, and comment-like lines in a heredoc body
- `accepted/function_form.sh`: `function name() {` with a body below or on the same line, an AWK function with parameters inside a quoted program, and look-alikes in a comment, a string, and a heredoc body
- `accepted/case_pair.sh`: one `[_-]` pattern, distinct aliases, the same name in two separate `case` statements, one of them nested, bare `--*`, `-*`, and `*` catch-all arms, and a pair inside a heredoc body
- `accepted/case_indent.sh`: one-line arms, a pattern continued with `\` at its first line’s level, a command ending in its terminator, a comment, a nested statement, a terminator inside a quoted string that spans lines, a command ending in `;&` before the next pattern, a `;&` and a `;;&` alone at the commands’ level, a last arm without a terminator, and a `case` statement inside a heredoc body
- `accepted/dry_run_spelling.sh`: the exact dry-run arm `-dr|--dry[_-]run`, alone and among other aliases, in a nested `case` statement, names such as `--dry_mode` that only start like a dry-run spelling, another tool’s `--dry-run` closing a command substitution outside any `case` statement, and a dry-run look-alike inside a heredoc body
- `accepted/long_header.sh`: an eighteen-row header ending at its license row, whose wrapped rows on lines 13 and 17 belong to the header and are not reported
- `accepted/inline_comment.sh`: two spaces before an inline `#`, an aligned run with more, a parameter expansion, a `#` in quotes or inside a word, an empty inline comment, a full-line comment, and a heredoc body
- `accepted/literal_tab.sh`: a tab written as an escape with `printf` and `$'\t'`, and a chosen separator written as `|`
- `accepted/echo_empty.sh`: a bare `echo`, `echo` with text or options, and `echo ""` only in quotes, a comment, and a heredoc body
- `accepted/herestring.sh`: herestrings with one space, also inside command substitutions within double quotes, and `<<<` look-alikes in quotes, in a string after a closed `$(...)` or backtick substitution, a comment, a heredoc body, and an arithmetic shift
- `accepted/comment_shape.sh`: a wrapped comment line that starts with a number, a continuation aligned under a list item’s text, commented-out code, a ShellCheck directive, a decorative rule line, a row of `|`-separated labels, a sentence closed inside parentheses, numbered, hanging, and unpunctuated lines that begin inside a double-quoted string, and numbered or hanging lines in a heredoc body
- `accepted/array_name.sh`: arrays named `arr_` by assignment, with flags, by `mapfile`, `readarray`, and `read -a`, in either case; `mapfile` filling `MAPFILE`; `read` with no `-a`; an associative array assigned after its `-A` declaration; two arrays declared on one line; a nameref assigned a list; flagless `arr_` locals given a list later, at once, and after a scalar on their line; `declare -p`; and look-alikes in arithmetic, a string, a comment, a command substitution, and a heredoc body
- `accepted/variable_name.sh`: `snake_case` names assigned alone, after `&&`, and on `local` and `declare` lines; readonly names in `SCREAMING_SNAKE_CASE`, with `readonly` and `readonly -a`, one holding digits; a lowercase `local -r` name, left to review; exported names in `SCREAMING_SNAKE_CASE` or all lowercase, with `export` and `declare -x`; a camelCase function named after `export -f`; names with one uppercase segment, left to review; and look-alikes in a string, a comment, and a heredoc body
- `accepted/function_order.sh`: top-level calls after each function’s declaration, in an `if` test and body, after `&&`, and in `$(...)`; a function body and a one-line function calling one declared later; and look-alikes before a declaration: an array list, `trap`, a longer name, a string, a comment, and a heredoc body
- `accepted/diagnostic_context.sh`: a top-level diagnostic naming its file; inside a function, one naming the function after `::`, one with the run script and `>`, and one derived by `print_context_diag`; the plain helper; a `_func` helper given another function; helpers naming their caller with `BASH_SOURCE[1]` or `FUNCNAME[1]`; look-alikes in a comment, a string, and a heredoc body; and top level again after a one-line function and closed bodies
- `accepted/test_indent.sh`: a multi-line `[[ ]]` test with its operand and operators at their levels and a group laid out from its own line, a comparison continued past its left operand, a multi-line `(( ))` test, and a pipeline inside a command substitution, which is left to review
- `accepted/test_operand.sh`: one operand on each line of a multi-line test, a group written on one line as one operand, a group laid out over lines, and `&&` inside a multi-line command substitution and inside a one-line one
- `accepted/keyword_indent.sh`: a chain under a bare `if`, an `elif` over a prefix assignment and a command that forwards another with its own options, the block form with a pipeline continuation, a negated brace group holding a `case` and closed before a redirection, a bare `while`, a capture from a multi-line command substitution, and a multi-line `for` header
- `accepted/conditional.sh`: each #46 form (a bare `if` over a negated command, a multi-line `[[ ]]` test with leading operators and a comparison split before its operator, a multi-line `(( ))` test, the block form, a group and a subshell under a bare `if`, a guard, multi-line and one-line `for` headers), chains that stay chains (a command, a negated command, or an arithmetic member), `<` between strings, a shift, a redirection beside a test, a long chain member hoisted into a flag, quoted captures tested on the `if` line and under a bare `while`, and `&&` at the end of a plain string, of an AWK program line, and in a heredoc body

Generated scripts on the exact edge of the fit test, which must also pass:
- `boundary/comment_wrap.sh`: a next word that would end at column 80, a bracketed unit whose first word fits but whole unit does not, a hyphenated join one column too long, the line that ends a list, an indented display, and a fenced block

Generated scripts the checker must reject:
- `rejected/comment_wrap.sh`: five blocks, each with one premature break: plain prose whose next word ends at column 79, a list-item continuation, a hyphenated join that fits only without a separator, a bracketed unit that fits whole, and a comment indented inside a function
- `rejected/function_form.sh`: a declaration in another form on lines 3, 7, 11, 15, 19, and 24: no keyword, a space before the parentheses, no parentheses, a space after the name, the brace on the next line, and no space before the brace
- `rejected/case_pair.sh`: a spelling pair as two alternatives on line 4, in two arms on line 12, with two underscores on line 16, a `[_-]` form beside a spelling it covers on line 20, and alternatives holding `*` on line 24 and `?` on line 28
- `rejected/case_indent.sh`: one departure each: a pattern two levels inside `case` on line 4, a terminator at its pattern’s level on line 10, a command at its pattern’s level on line 13, and terminators two levels inside their pattern on lines 18 and 22, the second `;;&`
- `rejected/dry_run_spelling.sh`: an added `--dry` on line 4, a lone `--dry_run` on line 8, no `-dr` on line 12, `--DryRun`, a dry-run spelling with capitals, on line 16, and `--dr` on line 20
- `rejected/short_header.sh`: a retired `#  ` marker on line 12 and a comment that breaks early on line 13, just below a nine-row header that ends at its license row
- `rejected/posix_bootstrap.sh`: read under the POSIX bootstrap’s path, a bare function that `sh` needs, a spelling pair on line 8, and an added `--dry` on line 12, which are the only findings
- `rejected/inline_comment.sh`: one space before the `#` on line 3, no space after it on line 4, and neither on line 5
- `rejected/literal_tab.sh`: a literal tab inside a string on line 3 and inside a heredoc body on line 5, and a tab in a code line’s leading indentation on line 8, which the indentation facet reports instead
- `rejected/echo_empty.sh`: `echo ""` or `echo ''` as a whole command on lines 3 to 7, alone, before a redirection, after an operator, and inside an `if`
- `rejected/herestring.sh`: five herestrings on lines 3 to 7 with no space or two spaces after `<<<`, the last two in a `$(...)` and a backtick substitution inside double quotes
- `rejected/conditional.sh`: one #46 departure each: `if \` on line 3, `if ! \` on line 9, a group opened on the `if` line on line 15, a test opened and continued on the `if` line on line 21 with its closer sharing line 22, a `\` after the opener on line 26 and inside the brackets on line 27, a trailing `&&` on line 34, `>` on a number on line 40, two mergeable chains on lines 44 and 48, items on a `for` line on line 52, `do` sharing a header’s last line on line 60, a trailing `&&` outside a test on line 64, a trailing `&&` inside a quoted multi-line command substitution on line 68, two mergeable chains with a negated member on lines 72 and 76, an unquoted capture tested on line 80, a backtick capture under a bare `while` on line 85, and chain members whose test brackets span lines on lines 90, 99, 108, and 121, the last a block’s last member with nothing after its closer, and a multi-line arithmetic expansion in a chain member on line 131, which `keyword_indent` reports as a member that spans lines
- `rejected/comment_shape.sh`: a numbered comment on line 3, a `5 and 6.` label on line 6, a hanging continuation on line 10, a lowercase start on line 13, prose with no terminal punctuation on line 16, and ` -- ` as a dash on line 19, each an advisory comment-shape finding
- `rejected/array_name.sh`: one name on each of lines 3 to 19, each an advisory `array_name` finding: an assignment alone, with `declare -g` and `readonly`, and after `&&`; `mapfile`, `readarray`, and `read -a`, alone and clustered as `-ra`; an assignment inside a quoted command substitution; the `local -a` and `local -A` declarations; the second name of a `local -A` line; a nameref and two scalars named `arr_`; a list after a scalar on a flagless `local` line; and a list assigned after `;`, which ends the declaration, reported once
- `rejected/variable_name.sh`: one finding each on lines 3 to 25: camelCase names assigned alone, on `local` and `declare` lines, and after `&&` and `then`; readonly names not in `SCREAMING_SNAKE_CASE`, alone, mixed-case, and after `;`; exported names holding both letter cases, with `export` and `declare -x`; camelCase names assigned after `;`, `do`, a brace, and inside a command substitution; on lines 17 to 22, camelCase names assigned after `||`, with `+=`, with a subscript, and after `else`, an UpperCamelCase segment, and two on one line, reported once; and on lines 23 to 25, readonly and exported names after a brace, inside a command substitution, and after `then`
- `rejected/function_order.sh`: one finding each: top-level calls before the declaration, alone on line 3; after `if`, in `$(...)`, and after `&&`, `do`, and `!` on lines 4 to 10; after `;`, `|`, a brace, a subshell’s `(`, `then`, `else`, `elif`, `while`, and `until` on lines 11 to 19; two on line 20, reported once; and on line 26, after another function’s body closes
- `rejected/diagnostic_context.sh`: a top-level context naming a function on line 3, contexts inside a function naming only the file on lines 7 and 9, each a `diagnostic_context` finding, and `_func` helpers given `${FUNCNAME[0]}` quoted on line 11 and `${FUNCNAME}` bare on line 12, each a `func_argument` finding, and a context that only mentions `FUNCNAME[1]` as text on line 13, a `diagnostic_context` finding
- `rejected/test_indent.sh`: one `test_indent` departure each: a first operand two levels in on line 4, an operator at the operand’s level on line 5, a group’s operator at its operand’s level on line 14 and its `)` one level in on line 15, a continued comparison at the left operand’s level on line 22, and a closer one level in on line 23
- `rejected/test_operand.sh`: two operands on one line each: in a `[[ ]]` test on line 4, in a `(( ))` test beside a group on line 10, after a leading operator on line 17, and inside a group laid out over lines on line 25
- `rejected/keyword_indent.sh`: one departure each: a chain’s first member two levels in on line 4 and an operator-led member one level in on line 5, a chain member that spans lines on line 12, a block’s first argument too shallow on line 20, its bare `||` one level in on line 21, and the next invocation off its level on line 22, a command one level past its prefix assignment on line 29, a subshell’s closer one level in on line 38, `then` off its keyword on line 39 and on the test’s line on line 44, a `for` item two levels in on line 49 and `do` off its header on line 51, a keyword line whose test goes on past it on lines 55 and 61, and `then` after a substitution’s closer on line 70
- `rejected/conditional_unparsed.txt`: a bare `||` line after a block whose last line has no `\`, on line 6; Bash cannot parse it, so it is not named `.sh`, since `tests/contract/repository/test_shell_syntax.sh` parses every `.sh` file under `tests/`
- `rejected/keyword_unparsed.txt`: a chain member line without `\` on line 4 and a last test line ending in `\` on line 11; Bash cannot parse either, so it is not named `.sh`

Generated formatter pair:
- `format/comment_wrap_input.sh` and `format/comment_wrap_expected.sh`: premature breaks in prose, in a list item, and before a bracketed unit, refilled by hand in the expected file; a paragraph with a line ending in a hyphen and a heredoc body stay as written

Every case lies below the 16 header rows the checker skips.

<br />

## Expected checker behavior
The accepted and boundary scripts produce no findings. `rejected/comment_wrap.sh` produces exactly one `SHELL.COMMENT.FORM` wrap finding in each of its five blank-line-separated blocks. Each other rejected script produces findings of its own facet only, or for the two conditional files of the six #46 facets only, on the lines its description names.

Formulas and other multiword units the facet cannot recognize, comment usefulness, and whether a break is semantically deliberate are deliberately outside what these fixtures decide.

<br />

## Current and deferred test coverage
Current coverage in `tests/unit/dev_audit/test_shell_source_form.py`:
- accepted and boundary scripts report no finding;
- each rejected block reports exactly one wrap finding; and
- each facet’s accepted script reports nothing and its rejected script reports that facet on the named lines; and
- the conditional files report each #46 departure once, under its own facet; and
- the comment-shape files report each numbered, hanging, and prose departure once, as advisory; and
- the array-name files report each unprefixed array once, as advisory; and
- the diagnostic-context files report each misnamed context and each `_func` call given `${FUNCNAME[0]}` once, as advisory.

Current coverage in `tests/unit/dev_audit/test_comment_wrap_format.py`:
- the formatter turns the input into the expected file, is idempotent, and leaves for review exactly the lines the checker still reports.

The checker imports its wrap rules from the formatter, so the two cannot disagree.

Deferred:
- repository-wide inspection, which reports the current wrap findings as an advisory inventory rather than a gate.
