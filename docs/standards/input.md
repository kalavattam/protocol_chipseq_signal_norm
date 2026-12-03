
# Input standard
This document owns shared input contracts that are not scientific computation rules.

<br />

## Line-oriented text input (`INPUT.LINES`)
**Classification:** `advisory` with deterministic selected-path evidence.

**Scope:** Every maintained reader, in any language, of line-oriented text data: bedGraph, BED, chromosome sizes, the siQ-ChIP metadata table, the scaling-factor tables, and the FASTQ download table.

A reader classifies each line through one shared function of its language. A header is a line that begins at column 1 with one of the reader’s configured prefixes (`#`, `track`, and `browser` unless the reader’s own configuration names others), and the reader skips it. A blank line, a whitespace-only line, and a line with whitespace before a header prefix are refused, naming the file and the line number: `line N in '<path>' is blank; blank lines are not allowed.` or `line N in '<path>' starts with whitespace before '<prefix>'; header lines must start at column 1.` An empty prefix list makes no line a header and still refuses blank lines. Format checks belong to the format’s own parser, not to this line rule.

Python realizes this contract in `utilities/utils_io.check_data_line`, which every Python reader calls, directly or through `utilities/utils_io.iter_data_lines` beside it. The Shell and AWK readers `check_unity.sh`, `combine_parts_scaling_factor.sh`, `write_header.sh`, `process_tables.sh`, and the download-table reader `parse_tbl_dl` in `execute_download_fastqs.sh` are deferred under a staged migration. Until they migrate, they keep their present line handling. The migration’s responsible owner is this rule, `INPUT.LINES`, as its exclusion record in `dev/config/rules.toml` states. The migration is tracked in [`protocol` #111](https://github.com/kalavattam/protocol_chipseq_signal_norm/issues/111). The migration is complete when each reads through one shared Shell or AWK realization of this contract with the same messages, a test shows each refusal, and this list is empty.

**Automation:** `tests/unit/utilities/test_data_lines.py` tests `check_data_line` and drives every Python reader with a blank line, a whitespace-only line, and an indented header. Coverage is `subset`.

**Semantic remainder:** Whether a new reader of line-oriented text data reaches its language’s shared function.

**Exceptions:** None. A reader that needs other header prefixes passes its own; no reader skips blank lines.
