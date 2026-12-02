
# Changed-block test fixtures
These fixtures let a test check the blocks that `_changed_blocks` (`dev/audit/generate_prompts.py`) reports for a relocated file, one diffed against the version at its old path. The pair is a 290-line Shell file of 24 small functions and its edited version. The file runs over 200 lines because at that size difflib treats its most frequent lines, such as blank lines and `fi`, as junk and stops using them as anchors. Diffed that way, the unchanged `fi` and blank line between two edits are reported as changed too.

The edit has the shape of the `check_arr_files` fix: function `f12` gains `local status=0`, its `return 1` becomes `status=1`, and its `return 0` becomes `return "${status}"`. The test reads both files in place.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/changed_blocks/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

<br />

## Files
Readable provenance:
- `make.sh`

Generated Shell files, written by two Bash functions in `make.sh` with no other prerequisite:
- `diff_pair/baseline.sh`: the file as it stood at its old path, 290 lines
- `diff_pair/current.sh`: the file as it stands at its new path, 291 lines, with `f12` edited

<br />

## Current and deferred test coverage
Current coverage in `tests/unit/dev_audit/test_dependency_closure.py`:
- `test_relocated_blocks_name_only_changed_lines` commits `baseline.sh` in a temporary repository, diffs `current.sh` against it as a relocated target, and checks the three exact blocks: one added line and two changed lines.

Deferred:
- none.
