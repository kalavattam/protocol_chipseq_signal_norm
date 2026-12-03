
# Output standard
This document owns shared output contracts that are not scientific computation rules.

<br />

## Numeric rendering (`OUTPUT.NUMERIC.RENDERING`)
**Classification:** `semantic-only` with an approved post-round invariant and deterministic evidence inventory.

**Scope:** All inventoried maintained Python user-facing numeric emission sites with an interface-owned or inherited `dp` are presumed applicable. A site may be excluded only through explicit reviewed classification as not `dp`-governed or as an owned protocol exception.

Only after explicit site enrollment, a written value is the shortest decimal digits that read back exactly when `dp` is unset or 17 or more, or the value correctly rounded to `dp` significant digits, ties to even on the binary value, when `dp` is 1 to 16. It is spelled out without an exponent, with non-informative trailing zeros and a trailing decimal point removed. Zero and negative zero are written `0`, and `nan`, `inf`, and `-inf` are spelled once, kept distinct from finite handling. A `dp` below 1 is refused. Counts are written in full and never take `dp`. JSON output keeps JSON numbers, rounded to `dp` significant digits first when `dp` is set. Approved protocol exceptions are recorded.

Python realizes this contract in `utilities/utils_format.format_value`, which every enrolled Python writer calls. No Shell code writes a `dp`-governed number, so a Shell implementation remains deferred with inventory and intended parity preserved.

**Automation:** `dev/audit/numeric_emission_inventory.py` completely enumerates only its versioned, recognized static Python and Shell sink classes. `dev/audit/numeric_output_applicability.py` separately validates stable applicability references and migration readiness. The inventory records dynamic, indirect, generated, sourced, eval-like, embedded-language, dynamic-stream, unrecognized-writer, and otherwise unsupported constructs as explicit review candidates. The result is not a complete semantic or runtime emission-site inventory. It changes no output. Coverage is `independent evidence`.

**Semantic remainder:** Global `S3-MIG-002` and pre-0.3.0 numeric-migration readiness may close only when every inventoried maintained Python user-facing numeric candidate has exactly one terminal disposition: applicable `dp`-governed and migrated; explicitly excepted by an authoritative owner with rationale; or proved not to be `dp`-governed. Any unresolved candidate blocks global closure. A selected bounded cohort may be ready when every member has a valid terminal disposition, but never implies global readiness while unresolved candidates remain elsewhere.

**Exceptions:** Fixed-width machine protocols and significant-digit diagnostics are candidates for review, not implicit exceptions.

<br />

## Table cells (`OUTPUT.TABLE.CELLS`)
**Classification:** `advisory` with deterministic selected-path evidence.

**Scope:** Every TSV table a maintained Python writer in `src/` writes.

A table is plain tab-separated text, one row per line, with no quoting. A header names each column once, every row has as many cells as the header, and a table has at least one row. No cell holds a tab or a line break, and no line starts with `#`, so `utilities/utils_io.load_tsv` reads back what was written. A number is spelled under `OUTPUT.NUMERIC.RENDERING`, a missing value (`None`) is an empty cell, and a boolean is `true` or `false`. Python realizes this in `utilities/utils_io.write_tsv`, which spells each cell with `utilities/utils_format.format_cell`.

**Automation:** `tests/unit/utilities/test_io.py` writes tables through `write_tsv` and reads them back through `load_tsv`, and tests each refusal. `tests/unit/utilities/test_format.py` tests each spelling of `format_cell`. Coverage is `subset`.

**Semantic remainder:** Whether a new table writer in `src/` calls `write_tsv`.

**Exceptions:** `sum_bdg` prints one `<path><TAB><total>` line per input, with no header. This is a temporary exception, and until it ends `sum_bdg` keeps its present output. The exception’s responsible owner is this rule, `OUTPUT.TABLE.CELLS`, as its exclusion record in `dev/config/rules.toml` states. It is tracked in [`protocol` #115](https://github.com/kalavattam/protocol_chipseq_signal_norm/issues/115). It ends when #115 lands and those lines carry a header.

<br />

## Alignment-file header record (`OUTPUT.ALIGNMENT.RECORD`)
**Classification:** `advisory` with deterministic fixture evidence.

**Scope:** Every SAM, BAM, or CRAM file that a maintained chain writes as an output, including additional outputs such as the `--qname` BAM, in every chain that writes alignment files (today `align_fastqs`, `filter_alignments`, and `qsort_bam`).

A reader must be able to learn from the header alone everything the pipeline did to the file, whether the settings that shaped it are public or hidden. Keep every tool’s own `@PG` line: never pass `--no-PG` when writing an output, and never strip `@PG` lines from one.

Each chain also adds a pipeline record to every output: `@CO` lines, one fact per line, in two groups.

- Content lines, each starting `pipeline:`, hold the facts that determine what the file contains: the chain; the pipeline commit, marked when the working tree has uncommitted changes; every option in effect that can change the file’s content, with its value, defaults and hidden settings included; every step the chain skipped; every setting that changes what the file means, such as a hidden measurement setting whose output is unfiltered; and the inputs, named without their directories. These lines hold nothing that varies between runs that make the same file, so the same inputs, options, and commit give the same content lines.
- Run lines, each starting `pipeline-run:`, hold the context of the run: thread counts and other resource options, the start time, the host name, and the full input and output paths.

A chain that reads an alignment file with a record keeps it and appends its own, so the records accumulate in the order the chains ran.

The record survives every later step and conversion within the chain, including sorting, duplicate marking, and conversion to CRAM. A chain step that rewrites the header carries the record forward.

**Automation:** No dedicated checker, and no execution-registry entry is dedicated to this rule ID. Each chain’s fixture tests read the headers of all its outputs, with `samtools view -H --no-PG` so that reading adds no `@PG` line, prove that both groups of the record are present and complete, and fail when a step drops it. A test running one chain twice with different thread counts proves that the content lines are identical and the run lines differ.

**Semantic remainder:** Decide which options can change a file’s content and so belong in the content lines, and how an option’s value is spelled in the record. Whether downstream tools such as `compute_signal` read the record, for example to refuse a file made with a hidden measurement setting, is a separate decision.

**Exceptions:** A tool’s own `@PG` lines keep what the tool writes, including paths and thread counts. Header comparisons across runs, such as determinism checks, therefore compare the content lines and the `@PG` program sequence, not the run lines or the tools’ command lines.

<br />

## Atomic file output (`OUTPUT.FILE.ATOMIC`)
**Classification:** `advisory` with a deterministic Python `src/` subset.

**Scope:** Every file that maintained code, in any language, writes as an output.

A file output is written to a temporary file in the output’s folder and renamed over the output only when the write succeeds; on failure the temporary file is deleted and an existing output is left as it was.

Python realizes this contract in `utilities/utils_io.atomic_path`, which yields the temporary path, and `utilities/utils_io.open_out` built on it, which every Python writer in `src/` calls. Before the rename, the temporary file is synced to disk, and after it the folder is, where the file system allows it. A symbolic link is followed, so the write lands on its target; a hard link is not, so the output’s other names keep the old bytes. The Python writers in `dev/`, and the Shell writers in `bin/`, `lib/bash/`, and `install/scripts/` that write straight to their final path by a redirect or a tool’s own output option, are deferred under a staged migration. Until they migrate, they keep their present writes. The migration’s responsible owner is this rule, `OUTPUT.FILE.ATOMIC`, as its exclusion record in `dev/config/rules.toml` states. The migration is tracked in [`protocol` #114](https://github.com/kalavattam/protocol_chipseq_signal_norm/issues/114). The migration is complete when each writes through its language’s shared realization of this contract, the source-policy facet below covers `dev/`, and this list is empty.

**Automation:** `dev/audit/python_source_policy.py` reports, under this rule ID, a call in `src/` outside `utilities/utils_io.py` that writes a file directly: `open` or a module’s or object’s `open` method (such as `gzip.open` or `Path.open`) with a mode holding `w`, `x`, or `+`, or a mode it cannot read; `os.open` with a creating or writing flag; and `write_text` or `write_bytes`. The Python source-policy gate blocks on it in `src/`. `tests/unit/utilities/test_io.py` tests `atomic_path` and `open_out`. Coverage is `subset`.

**Semantic remainder:** Whether a writer the facet cannot see, such as a library’s own save function, reaches its language’s shared realization.

**Exceptions:** Fixture recipes and test scratch files, and logs and job configurations that a run appends to as it goes. A mode of `a` alone is therefore left to review.
