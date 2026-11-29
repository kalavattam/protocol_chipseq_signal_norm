
# AWK source-form test fixtures
These fixtures are synthetic micro-fixtures for fast, deterministic tests of `dev/audit/awk_source_form.py`, which checks parts of [`AWK.FILE.FORM`](../../../docs/standards/awk.md) and [`AWK.HELP.FORM`](../../../docs/standards/awk.md) in maintained `.awk` files and in the Shell that calls them.

They are intentionally small and hand-checkable. Running `make.sh` regenerates the fixture set deterministically.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/awk_source_form/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

Each directory names the verdict the checker must return for the file inside it. The recipe writes and does nothing else; which lines the checker must report is asserted in `tests/unit/dev_audit/test_awk_source_form.py`.

Because the outputs are ignored, they are invisible to the checker’s own discovery, which asks Git for maintained paths, so a rejected file never reaches a repository-wide run.

<br />

## Files
Readable provenance:
- `make.sh`

Generated files the checker must accept:
- `accepted/canonical.awk`: the full source header with no shebang, a documentation block with every section in order, and a body
- `accepted/caller.sh`: calls that run an AWK file with `gawk -f`, an inline `awk` program, and `awk -f` only in a comment, also one after a `#` inside a string, and in a heredoc body

Generated files the checker must reject:
- `rejected/shebang.awk`: an otherwise canonical file that opens with a shebang, reported on line 1
- `rejected/header.awk`: a header whose `Script:` row names another basename and that lacks the email row, reported on line 1, and one blank line after it, reported on line 8
- `rejected/caller.sh`: five calls on lines 3 to 5, 7, and 8 that run an AWK file with `awk -f`, one after an arithmetic shift and one after a `#` inside a string
- `rejected/help_order.awk`: `Parameters` after `Returns`, reported on line 19, and a `Description` heading over an underline row, reported on line 24
- `rejected/help_underline.awk`: `Usage` with no underline row and `Returns` with too short a one, reported on lines 12 and 15
- `rejected/help_missing.awk`: a header and a body with no documentation block, reported on line 11
- `rejected/help_required.awk`: a block with only `Notes`, which lacks the required `Usage` and `Returns`, both reported on line 11
- `rejected/help_repeat.awk`: `Returns` repeated directly after itself, reported on line 19

<br />

## Expected checker behavior
The accepted files produce no findings. Each rejected file produces findings of its facet only, on the lines its description names.

Whether a `gawk --lint` warning marks a defect, comment wrapping, block indentation, and calls built from variables are deliberately outside what these fixtures decide.

<br />

## Current and deferred test coverage
Current coverage in `tests/unit/dev_audit/test_awk_source_form.py`:
- each accepted file reports no finding; and
- each rejected file reports its facet on the named lines.

Deferred:
- `awk -f` assembled from variables or command strings that span lines.
