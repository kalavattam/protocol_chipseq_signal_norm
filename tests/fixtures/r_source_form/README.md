
# R source-form test fixtures
These fixtures are synthetic micro-fixtures for fast, deterministic tests of `dev/audit/r_source_form.py`, which checks the deterministic portions of [`R.NAMING.IDENTIFIERS`](../../../docs/standards/r.md), [`R.COMMENT.DOCUMENTATION`](../../../docs/standards/r.md), and [`R.SOURCE.LAYOUT`](../../../docs/standards/r.md). The repository has no maintained R source yet, so these fixtures are the checker's only evidence.

They are intentionally small and hand-checkable. Running `make.sh` regenerates the fixture set deterministically.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/r_source_form/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

Each directory names the verdict the checker must return for the file inside it. The recipe writes and does nothing else; which lines the checker must report is asserted in `tests/unit/dev_audit/test_r_source_form.py`.

<br />

## Files
Readable provenance:
- `make.sh`

Generated files the checker must accept:
- `accepted/canonical.R`: `snake_case` names, a constant, a class generator, a dotted S3 method that is only an advisory candidate, comment markers including roxygen2's, four-space indentation, a spaced control-flow block, and a multiline call in canonical form

Generated files the checker must reject:
- `rejected/naming.R`: `lowerCamelCase` names on lines 1 and 2, a dotted name on line 4, and an `UpperCamelCase` name that is no class generator on line 5
- `rejected/comments.R`: comment markers without their space on lines 1 and 3
- `rejected/layout.R`: two-space indentation on line 2, a control-flow block with no blank line before it on line 3 or after it on line 5, a call opened with an argument on line 6 whose `)` does not stand alone on line 7, two arguments on line 9, and a trailing comma on line 10

<br />

## Expected checker behavior
The accepted file produces only the advisory S3-method candidate on line 20. Each rejected file produces findings of its rule only, on the lines its description names.

Grammatical role, S3 dispatch intent, and readability are deliberately outside what these fixtures decide.

<br />

## Current and deferred test coverage
Current coverage in `tests/unit/dev_audit/test_r_source_form.py`:
- the accepted file reports only its advisory candidate; and
- each rejected file reports its facets on the named lines.

Deferred:
- maintained R source, which none of the repository's roots holds yet.
