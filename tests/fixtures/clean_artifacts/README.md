
# Scoped-cleanup fixtures
These fixtures are a synthetic checkout for fast, deterministic tests of `tests/support/clean_artifacts.sh`, which removes ignored generated files under [`TEST.CLEANUP.SCOPED`](../../../docs/standards/testing.md#scoped-cleanup-testcleanupscoped).

They are intentionally small and hand-checkable. Running `make.sh` regenerates the fixture set deterministically.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/clean_artifacts/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

`repo/` names the role its files play together: the checkout the cleanup script runs in. No file in it carries a verdict alone, because the cleanup’s verdict depends on which files Git tracks, and the test decides that in each copy. The recipe writes and does nothing else: it creates no Git repository, so the repository’s own cleanup never meets a nested one.

<br />

## Files
Readable provenance:
- `make.sh`

Generated checkout:
- `repo/.gitignore`: ignores `artifacts/tests/` and everything under a fixture root except its `README.md` and `make.sh`
- `repo/tests/fixtures/<root>/README.md` and `repo/tests/fixtures/<root>/make.sh`: six fixture roots, one per workflow
- `repo/tests/fixtures/align_fastqs/generated.dat`: an ignored generated fixture, which fixture cleanup removes
- `repo/artifacts/tests/logs/generated.log`: ignored test output, which output cleanup removes
- `repo/artifacts/tests/{package,pycache,pytest_cache,tmp}/`: empty output roots
- `repo/artifacts/tests/{checkpoint,transfer,legacy_migration,remaining_standards_migration}/retained.json`: retained evidence, which no cleanup selects
- `repo/tests/support/`: empty; the test copies the cleanup script here, since the script finds its checkout from its own path

Generated files a refusal case tracks, one per case:
- `repo/tests/fixtures/align_fastqs/unexpected.txt`: a stray file at a root’s top level
- `repo/tests/fixtures/align_fastqs/stub_notes.txt`: a stub name with an extension other than `.sh` or `.py`
- `repo/tests/fixtures/align_fastqs/stub_dir/x.sh`: a path below a root’s top level whose text still matches `stub_*.sh`
- `repo/artifacts/tests/logs/tracked.txt`: a file in an output root

<br />

## Expected cleanup behavior
With only the six READMEs and recipes tracked, a dry run needs a selector, a destructive run needs exactly `CONFIRM_TEST_CLEANUP=1`, output cleanup removes the log and keeps the generated fixture and retained evidence, and fixture cleanup removes the generated fixture and keeps each README and recipe. With any one of the four refusal files also tracked, the cleanup that selects its root refuses before it removes anything. A copy of the checkout inside another Git repository, whose root is therefore not the checkout, is refused too.

<br />

## Current and deferred test coverage
Current coverage in `tests/contract/repository/test_cleanup_contract.sh`:
- the selector, confirmation, output-cleanup, and fixture-cleanup cases on one copy, in order;
- each refusal case on its own fresh copy; and
- the mismatched repository root.

Deferred:
- acceptance of tracked generators `make_<name>.py` and stubs `stub_<name>.sh` or `stub_<name>.py` at a root’s top level, which `tests/integration/local/utilities/test_clean_test_outputs.sh` proves on the repository itself. `tests/contract/repository/test_fixture_paradigm.sh` reads every `make_<name>.py` that a recipe names as a generator the root must track, so this recipe cannot write one as data.
