
# Source-text test fixtures
These fixtures are synthetic micro-fixtures for fast, deterministic tests of `dev/audit/source_text.py`, which checks [`SOURCE.COMPARISON.CONTEXT`](../../../docs/standards/source_layout.md) in maintained source files.

They are intentionally small and hand-checkable. Running `make.sh` regenerates the fixture set deterministically. The recipe writes the mathematical comparison symbols from their UTF-8 bytes, so the recipe itself holds none.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/source_text/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

Each directory names the verdict the checker must return for the file inside it. The recipe writes and does nothing else; which lines the checker must report is asserted in `tests/unit/dev_audit/test_source_text.py`.

<br />

## Files
Readable provenance:
- `make.sh`

Generated files the checker must accept:
- `accepted/comparison.py`: ASCII comparison operators in code, a comment, and a docstring

Generated files the checker must reject:
- `accepted/tabs.py`: a tab written as the escape `\t`
- `rejected/tabs.py`, `rejected/tabs.awk`, `rejected/tabs.R`, and `rejected/tabs.toml`: a literal tab on line 1, in a Python string, an AWK program, an R comment, and a TOML value, each blocking
- `rejected/tabs.sh`: a literal tab in a Shell string on line 3, which `source_text.py` leaves to `shell_source_form.py`
- `rejected/comparison.py`: a symbol in code on line 5, blocking; a symbol in a docstring on line 2 and two in a comment on line 6, advisory
- `rejected/comparison.sh`: a symbol in code on line 3, blocking; one each in a quoted string on line 4, a comment on line 5, and a heredoc body on line 7, advisory
- `rejected/comparison.awk`: a symbol in code on line 1, blocking, and one in a comment on line 2, advisory
- `rejected/comparison.toml`: a symbol in machine configuration on line 1, blocking

<br />

## Expected checker behavior
The accepted file produces no findings. Each rejected file produces a blocking `comparison_code` finding for each symbol in code or machine text and an advisory `comparison_prose` candidate for each symbol in a comment, string, docstring, or heredoc body, on the lines its description names.

Whether a symbol in prose is genuine mathematical exposition is deliberately outside what these fixtures decide.

<br />

## Current and deferred test coverage
Current coverage in `tests/unit/dev_audit/test_source_text.py`:
- the accepted file reports no finding; and
- each rejected file reports each facet on the named lines.

Deferred:
- R source, which has no maintained file yet.
