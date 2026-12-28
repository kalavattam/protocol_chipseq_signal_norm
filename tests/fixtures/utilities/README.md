
# Utility-script test fixtures
These fixtures are inputs for the tests of the small utility scripts in `bin/`: `symlink_files.sh`, `compress_remove_files.sh`, and `find_files.sh`. The test of the file-group check `check_arr_files` reads two of them as well, and the unit tests of the Python table reader `load_tsv` read the tables. The tests of the shared line check read the headered tables in `data_lines/`, and the interface test of text that cannot be written reads the files in `stream/`. They need no managed environment.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/utilities/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

<br />

## Files
Readable provenance:
- `make.sh`

Inputs for dry runs, in `tests/contract/interfaces/test_dry_run_commands.sh`:
- `text/sample.txt`: one line, for `symlink_files.sh`
- `log/large.log`: 2,048 bytes, which `compress_remove_files.sh` would compress if its dry run acted
- `log/empty.log`: empty, which it would delete

The test copies `log/` before each run, since a dry run that acted would change it.

File-group inputs, in `tests/contract/interfaces/test_check_arr_files.sh`, read in place:
- `text/sample.txt`, a nonempty file, and `text/`, a nonempty directory
- `log/empty.log`, an empty file

FASTQ names, in `tests/integration/local/utilities/test_find_files_opt_applicability.sh`:
- `fastq/find/a_R1.fastq.gz` and `fastq/find/a_R2.fastq.gz`: one record each, since `find_files.sh` matches names only

Tables for `load_tsv` in `utils_io.py`, in `tests/unit/utilities/test_io.py`:
- `table/sample.tsv`: a header and two rows
- `table/sample.tsv.gz`: a gzip copy of `sample.tsv`, which must read the same
- `table/crlf.tsv`: `sample.tsv` with CRLF line endings, which must read the same
- `table/crlf.tsv.gz`: a gzip copy of `crlf.tsv`, which must read the same
- `table/trailing.tsv`: an empty last field and values with trailing spaces, each of which must be kept as it is
- `table/quote_unclosed.tsv`: a sample name that starts with a quote mark, which must be kept in the value
- `table/quote_hash_line.tsv`: a quoted name whose second half starts a line with `#`, so line 2 has 1 field and is refused
- `table/short_row.tsv` and `table/long_row.tsv`: a row with 1 field at line 2 and one with 3 at line 3, each refused
- `table/header_only.tsv` and `table/header_comment.tsv`: a header with no rows, alone or followed by a `#` line, each refused
- `table/short_row_after_comment.tsv`: a short row after a `#` line, refused at its physical line, 3

A table for `add_coeffs_namespaced`, in `tests/unit/utilities/test_add_coeffs_namespaced.py`:
- `table/coefficients.tsv`: two samples with eight different coefficients, so a value from the wrong row or column shows

Headered coefficient tables for the shared line check of `INPUT.LINES`, read by `load_tsv`, `load_table`, and `add_coeffs_namespaced` in `tests/unit/utilities/test_data_lines.py`:
- `data_lines/blank.tsv`, `data_lines/whitespace.tsv`, and `data_lines/indented_header.tsv`: a blank line, a whitespace-only line, and an indented `#` line at line 3, each refused
- `data_lines/clean.tsv`: a column-1 `#` line before the header, which is skipped

Tracks whose text an output encoding may be unable to hold, and a table with CRLF line endings, in `tests/contract/interfaces/test_cli_text_streams.sh`:
- `stream/bad_byte.bedGraph`: a chromosome name with byte 0xE9, which is not UTF-8
- `stream/non_ascii.bedGraph`: the same name in UTF-8, which ASCII cannot hold
- `stream/path_é.bedGraph`: an ASCII track whose file name ASCII cannot hold
- `stream/crlf_note.tsv`: a CRLF table whose last column is text, which keeps its carriage return on standard input

<br />

## Current and deferred test coverage
Current coverage:
- dry runs of `symlink_files.sh` and `compress_remove_files.sh` change no file;
- `find_files.sh` warns that `--shw_str` and `--fastqs` are ignored when it prints no one-line string;
- `check_arr_files` passes a nonempty regular file, refuses an empty file and a directory, and names every missing or empty file in one call;
- `load_tsv` reads a gzip table and a CRLF table, plain or gzipped, as their plain copy, keeps a quote mark, an empty last field, and trailing spaces in their values, and refuses a ragged table or one with no rows, naming the physical line;
- the three table readers refuse a blank line, a whitespace-only line, and an indented header, and skip a column-1 `#` line;
- a command whose output encoding cannot hold a name ends with one error line and status 2, whether it writes a file, a stream, or with `print`;
- a CRLF table on standard input ends with one error line and status 2.

Deferred:
- inputs that other utility-script tests still build inline, until they are converted.
