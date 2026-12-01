
# Testing standard
This document owns repository test taxonomy, runner behavior, gates, fixtures, generated evidence, shared reporting, cleanup safety, and proportional proof. Python- and Shell-specific source obligations remain in their language standards; detailed wet Slurm operation remains in [`tests/integration/slurm/README.md`](../../tests/integration/slurm/README.md).

<br />

## Test layers (`TEST.LAYERS`)
**Classification:** `advisory` with deterministic placement evidence.

**Scope:** Maintained tests below `tests/unit/`, `tests/contract/`, and `tests/integration/`, plus shared test-only code and fixtures.

Classify a test by what it proves:
- `unit` isolates pure parsing, calculation, formatting, or state transitions without invoking a production workflow.
- `contract` proves repository structure, a command interface, or a policy-to-implementation connection.
- `integration/local` executes a bounded fixture-backed workflow on the local host.
- `integration/parallel` executes a bounded GNU Parallel path and remains optional.
- `integration/slurm` contains ordinary scheduler integration and the separately coordinated wet workflow.

Each layer subdivides on one axis, applied uniformly. `unit/` and `integration/` subdivide by the domain a test proves, reusing the vocabulary the repository already shares across layers — a workflow or domain name that means the same thing under `tests/unit/`, `tests/integration/`, and `tests/fixtures/`. Every test in those layers lives in a domain directory, including a domain holding exactly one test; only shared infrastructure such as a README, coordinator, or runner sits at a layer or gate root. `contract/` subdivides instead by the kind of contract, `interfaces/` and `repository/`, and stays flat within a kind, because a repository contract’s subject is the repository rather than any one domain.

Do not subdivide by the location of the source under test. That axis splits one domain across directories whenever the source tree moves, and it is how a layer acquires a bucket that grows without anyone choosing it. `tests/unit/dev_audit/` is the one accepted departure: repository audit tooling is itself the domain those tests prove, and no scientific or workflow domain describes them. The tests of the Git and agent hooks in `dev/hooks/` and `dev/agent_hooks/` belong there too, since those hooks only call the audits.

Where one sibling subdivides and another does not, the asymmetry is a recorded decision with its reason, not an accident of the order things were added.

Tests, assertions, fakes, coordinators, and harnesses are test-only dependencies. Production code must not import from `tests/`, depend on generated evidence, or require fixture roots at runtime. [`repository_layout.md`](repository_layout.md) owns directory placement and dependency direction.

**Automation:** Repository-layout contracts provide deterministic placement and dependency evidence with `subset` coverage. They do not decide whether a test’s assertions prove the claimed layer.

**Semantic remainder:** Review the behavior proved, external boundaries crossed, and whether a lower-cost layer would provide equivalent confidence.

**Exceptions:** A deliberately cross-layer contract must state why its combined boundary is necessary and keep external effects behind the applicable gate.

<br />

## Safe runner (`TEST.RUNNER.SAFE`)
**Classification:** `deterministic`.

**Scope:** Group selection and discovery performed by `tests/run_tests.sh`.

With no group, the canonical runner selects `all-safe`: unit, contract, local integration, and Parallel integration. Parallel tests remain selected but self-skip unless their gate is enabled. Explicit groups may narrow the run.

Resolve every selected test to one canonical path and execute it at most once, even when group arguments overlap or repeat. `--list` prints the deduplicated selection without creating artifacts, preparing fixtures, or executing tests. Validate every requested group before discovery, gate evaluation, fixture preparation, artifact creation, or test execution. Unknown groups fail without performing any of those actions.

The safe runner must never discover or execute `tests/integration/slurm/run_wet_tests.sh`. It may select the ordinary Slurm integration only through the explicit `integration-slurm` group; that test must still enforce its own gate before scheduler work.

**Automation:** A runner contract exercises default, explicit, repeated, overlapping, and invalid group selections; verifies unique paths; and proves categorical wet-runner exclusion. Coverage is `subset` because the contract does not prove every future discovery implementation or execution failure mode.

**Semantic remainder:** `None` for discovery and deduplication.

**Exceptions:** None permit the wet coordinator to enter safe-runner discovery.

<br />

## Optional gates (`TEST.GATES.OPTIONAL`)
**Classification:** `deterministic`.

**Scope:** Ordinary optional test gates, including `RUN_ATRIA`, `RUN_DOWNLOAD`, `RUN_PARALLEL`, `RUN_SLURM`, and ordinary non-wet `WAIT_SLURM` handling.

Ordinary Boolean gates accept `true`, `t`, `yes`, `y`, and `1` as enabled and `false`, `f`, `no`, `n`, and `0` as disabled, case-insensitively. Unset or empty values are disabled. Surrounding whitespace and every other nonempty value are invalid and fail before the gated action.

Do not prepare fixtures solely for a disabled optional group. Every gated test checks its own gate before workflow-specific dependency discovery, fixture preparation, network access, parallel execution, or scheduler submission. Shared harness bootstrap may resolve the maintained test interpreter and canonical Boolean normalizer before the test checks its gate; it must not probe or prepare the gated workflow.

**Automation:** `dev/audit/boolean_contracts.py` and focused positive and negative fixtures inventory ordinary gates and normalized semantics with `subset` coverage for recognized source forms.

**Semantic remainder:** `None` for normalized values; deciding whether an integration should be optional remains test design.

**Exceptions:** Wet Slurm confirmation follows `TEST.SLURM.WET`, not this normalization contract.

<br />

## Wet Slurm workflow (`TEST.SLURM.WET`)
**Classification:** `advisory` with deterministic confirmation and discovery evidence.

**Scope:** `tests/integration/slurm/run_wet_tests.sh`, its coordinator, and commands that can submit or wait for the checksummed two-job wet workflow.

Wet execution is separate from the safe runner and requires exact values for all three gates before any scheduler action:
```text
RUN_SLURM=1 WAIT_SLURM=1 CONFIRM_SLURM_WET=1
```
True-like variants are insufficient. The coordinator must verify the gates, inputs, destination, and run identity before submission. Detailed preparation, monitoring, collection, and recovery procedures remain in the operational README.

**Automation:** Slurm coordinator units and source contracts cover gate order, exact values, and safe-runner exclusion. They do not perform a wet submission in the safe suite.

**Semantic remainder:** Confirm scheduler availability, account and partition selection, input provenance, expected cost, and authorization for each wet run.

**Exceptions:** None bypass the three exact gates or permit safe-runner discovery.

<br />

## Fixtures (`TEST.FIXTURES`)
**Classification:** `advisory` with deterministic inventory and ignore-policy portions.

**Scope:** Tracked static fixtures, generated workflow fixtures, fixture recipes, provenance documentation, and fixture consumers.

Every fixture root contains a tracked `README.md` and `make.sh`, plus the generators (`make_<name>.py`) and stubs (`stub_<name>.sh` or `stub_<name>.py`) that `make.sh` names, and nothing else tracked. The source-derived fixture inventory, rather than a durable fixed count, owns the current set. The README records provenance, generation prerequisites, deterministic expectations, and ignored outputs. Generated data remains ignored; recipes and documentation remain tracked.

**Fixtures are never tracked, and this holds for every fixture root rather than only for workflow data.** A text-only checker input is the easiest case to generate, not an exception to generating it. Tracking a fixture also forfeits an isolation the ignore rule provides for free: checker discovery lists tracked and non-ignored files, so an ignored fixture is invisible to the checkers, and a fixture that deliberately violates a rule cannot be mistaken for a maintained source violating it.

**`make.sh` generates. Tests and checkers validate. The separation binds in both directions, and a violation either way is a defect rather than a permitted variant.** A recipe authors its inputs literally and derives everything else from them; it never asserts what a checker should report about its output, because that assertion belongs to the test that consumes the fixture. Equally, a test never builds a fixture corpus of its own. A test that writes a set of input files into a scratch directory has written a recipe inside an assertion, where it is invisible to the fixture inventory, unavailable to any other test, and regenerated on every run rather than authored once and reviewed.

When Bash cannot draw a recipe’s data reproducibly, `make.sh` may run a tracked generator script beside it, `python3 "${dir_scr}/make_<name>.py"`. A generator writes fixture data, and the recipe runs it. It is written in a language whose owner states how to make its output reproducible, which today is Python alone. The script is part of the recipe, not a fixture: it is maintained Python under [`python.md`](python.md) and [`source_headers.md`](source_headers.md), takes its output paths as arguments, imports only the standard library, and draws randomness only through calls whose output Python guarantees across versions, `random.Random(<int>).random()`; `choice`, `randint`, `randrange`, `shuffle`, and `sample` may change between versions. A recipe or generator that calls a checker, an audit tool, or the package remains the validation defect described above.

**Every input a test writes to disk comes from a recipe, however small.** A case built to fail one rule is a fixture like any other, in the role directory of its verdict. A test may write from a fixture in two cases only:
- a copy that the code under test needs because it rewrites or writes beside its input;
- a run-time value, such as a server port or URL, filled into a recipe-built template.

Each such write carries `# fixture-perturbation: <why>` on its line, with the reason. A step’s output may feed the next case when the next case reads it in place; a copy made only to rename it is not allowed.

A stub stands in for a tool or program that the code under test calls. It is a tracked `stub_<name>.sh` or `stub_<name>.py` beside `make.sh`. Like a generator, it is maintained source under its language owner and [`source_headers.md`](source_headers.md), and a Python stub imports only the standard library. The recipe never runs a stub; it copies the stub into place under the name the code calls, usually in `tool/`. A stub that tests of several roots share lives in `tests/support/` instead. Who runs a script decides its kind: the recipe runs a generator, the code under test runs a stub, and no script is both. A script that is itself the input under test, such as a checker fixture, is data rather than a stub. A script that a test runs itself to drive the code under test, such as `diagnostics/script/run.sh`, is data too: its name and contents are part of the input.

A recipe installs a stub by copying it, `cp "${dir_scr}/stub_<name>.sh" "<path>"`, once for each name the code calls, so one stub may serve several names. When the code runs the stub directly, the recipe then makes it executable with `chmod +x "<path>"`, naming the same path. A recipe runs `chmod` on no other path, so a file that a recipe makes executable without copying it from a stub is an inline stub, which `TEST.FIXTURES.INLINE_STUB` fails. `<name>` says what the stub stands in for and, when a root needs several behaviors, how it behaves, as in `stub_sbatch.sh` and `stub_wget_fail.sh`. A stub does only what its tests check: it prints or records what they assert and exits with the status they expect.

An input written as a multi-line string is an input whether the test writes it to disk or passes it in memory: at four lines or more it moves to a recipe. [`SOURCE.EMBED.PROGRAMS`](source_layout.md) and its language realizations own programs embedded in tests, and [`PY.EMBED.PROGRAMS`](python.md) owns the Python form of the string limit.

**This direction is an open migration.** Tests that construct their inputs on disk predate the rule and are being converted; the source-derived inventory owns the current count. Until a test is converted, its inline construction is recorded work rather than a new permission, and no new test may add to it.

**A fixture root subdivides by the role each file plays in the assertion, never by where the file came from.** Where a checker returns a verdict, the roles are the verdicts, and the directory names one of `accepted/`, `rejected/`, `boundary/`, or `nonapplicable/`. That vocabulary is already the repository’s: every fixture `cases.json` keys on exactly those four readings, so expressing them as directories only makes a taxonomy the tests already use visible in the tree. A verdict with no fixture is then an absent directory rather than a filename nobody happened to write.

Where a file plays some other role, the directory names that role instead: `format/` for the input and expected pairs of a rewrite, `expected/` for a golden output, `tool/` for an executable stub, `script/` for an input whose language is the subject. Workflow inputs name the kind of data they hold — `reference/`, `fastq/`, `bam/`, `sam/`, `bedgraph/` — because that is the role a workflow input plays. Do not name a directory `source/`: it records provenance rather than role, so it accepts anything and constrains nothing.

**A golden file is authored, never derived.** “Author text and derive everything else” stops at expected output. Regenerating a golden with the same producer the test runs leaves the test comparing a producer against itself, which passes for every output including an empty one.

Retries must not hide nondeterministic failures. Control time, randomness, ordering, and concurrency inputs where practical. An intentionally observational test records its instability boundary and preserves the first failure rather than converting a later retry into unconditional success.

Tests may generate a missing fixture only after the applicable layer and gate are enabled. Production commands must not depend on test fixtures. A fixture refresh is a separately reviewable change and must not silently replace generated outputs during standards validation.

**Automation:** `tests/contract/repository/test_fixture_paradigm.sh` asserts every deterministic obligation above for each fixture root: ignore stanzas, tracked-file boundaries, runner wiring, recipe shape, the generate-not-validate separation, an explicit stale sweep, README sections, and regeneration idempotence. Idempotence is proved rather than argued: every recipe runs twice and its outputs are compared by digest, including the recipes that need the managed environment. A recipe that stops on a missing prerequisite is a counted skip naming the prerequisite, never a silent pass. The contract derives the root population from the filesystem and from Git independently and asserts the inspected count, so a root it cannot see is a failure rather than a silent omission. Roots with no recipe are reported as a counted warning. `test_test_layout.sh` retains production independence, which is a claim about a different corpus. `dev/audit/embedded_programs.py` counts each write in a test that carries no `fixture-perturbation` marker, as an advisory count, and fails on a marker that gives no reason. It also fails `TEST.FIXTURES.INLINE_STUB` on a recipe `chmod` whose path no `cp` of a `stub_*` file in that recipe wrote.

**Semantic remainder:** Review provenance, biological or domain representativeness, deterministic sufficiency, and whether a fixture remains minimal. Decide whether a file that a recipe writes without `chmod` is a program the code runs through an interpreter, which makes it a stub that the check cannot see.

**Exceptions:** Upstream immutable inputs may use a documented checksum-based recipe when deterministic local generation is impossible.

<br />

## Generated evidence (`TEST.EVIDENCE`)
**Classification:** `advisory` with deterministic path and isolation portions.

**Scope:** Test logs, temporary products, reports, caches, bytecode, build products, and inventory output.

Generated test evidence is artifact-rooted. The exact validated `TEST_ARTIFACT_ROOT` is its owner: use the canonical ignored `artifacts/tests/` default or an approved absolute external scratch root that is nonempty, outside the repository, and not `/`. Arbitrary in-repository overrides are invalid. Derive `logs/`, `tmp/`, pytest cache, and Python bytecode beneath that exact root.

Evidence from the current run may support review, but production behavior must not read it as authority. Generated evidence is reproducible or explicitly labeled observational, ignored when repository-local, and disposable. Historical checkpoint evidence is immutable input to later assessment and must not be overwritten by validation.

**Automation:** The shared harness validates the canonical default or an approved external root before creating directories. Repository contracts check exact cache derivation, rejection of arbitrary repository roots, ignored paths, production independence, and the absence of caches in maintained roots with `subset` coverage.

**Semantic remainder:** Decide whether evidence is sufficient, reproducible, and appropriately retained for the decision it supports.

**Exceptions:** A maintained release artifact requires its own owner and is not test evidence merely because a test produced it.

<br />

## Shared harness reporting (`TEST.HARNESS.REPORTING`)
**Classification:** `deterministic`.

**Scope:** Maintained Shell tests that source `tests/support/test_helpers.sh`.

Set `TEST_NAME`, source the shared helper, and use `print_section`, `record_pass`, `record_fail`, `record_warn`, `record_skip`, and `finish` for repository-standard reporting. `record_fail` increments the failure count; warnings and skips remain visible but nonfatal. `finish` prints the complete summary and returns nonzero exactly when failures were recorded.

Tests must not replace shared counters or emit a second competing final summary. A test may exit early only through a shared skip or fatal-precondition path that records the disposition.

A Shell test finds the repository from its own file, as the drivers do, and never asks Git where it is. It sources the shared helper by a fixed path from its own directory, `source "$(dirname "${BASH_SOURCE[0]}")/../../support/test_helpers.sh"`, with one `../` for each directory between the test and `tests/`, and the helper sets `ROOT_REPO` from its own location. A test then runs the same from a checkout, a `git archive` copy, or a tree copied to another host. A fixture recipe finds its root from its own path the same way. A test may still call Git to judge a Git fact, such as whether a path is tracked, but not to orient (ruled 2026-12-01, [`protocol` #91](https://github.com/kalavattam/protocol_chipseq_signal_norm/issues/91)).

**Automation:** The harness unit and source-form contract exercise counter transitions, output, exit status, required calls, and applicable exclusions with `subset` coverage for recognized Shell tests. `tests/contract/repository/test_test_layout.sh` also fails a Shell test whose `source` line for the helper is not the fixed form above, and any Shell file below `tests/` that runs `git rev-parse --show-toplevel`, with or without `-C`; both checks block.

**Semantic remainder:** `None` for reporting mechanics. Whether a Git call in a test orients or judges a Git fact is review-owned beyond the `rev-parse --show-toplevel` form.

**Exceptions:** Pure Python unit tests use pytest reporting. The canonical aggregate runner owns its own group summary and is not an individual harness test. `tests/support/clean_artifacts.sh` keeps `git rev-parse --show-toplevel`, since its cleanup must confirm the exact checkout it cleans, as [`TEST.CLEANUP.SCOPED`](#scoped-cleanup-testcleanupscoped) requires; the exception is registered in `dev/config/rules.toml` under [`GOV.EXCEPTION.OWNED`](governance.md#exceptions-govexceptionowned) and is reviewed when #91’s later boxes decide which uses of Git stay.

<br />

## Scoped cleanup (`TEST.CLEANUP.SCOPED`)
**Classification:** `deterministic`.

**Scope:** `tests/support/clean_artifacts.sh` and any operation that deletes generated fixture or test-output paths.

Cleanup requires an explicit target class and supports a dry run. Before deletion, resolve the exact repository root, reject a mismatched checkout, verify that output roots contain no tracked paths, and verify that generated fixture roots track only the files [`TEST.FIXTURES`](#fixtures-testfixtures) permits there: `README.md`, `make.sh`, and generators `make_<name>.py` and stubs `stub_<name>.sh` or `stub_<name>.py` at the root. Delete ignored content only through explicitly enumerated roots.

Cleanup is destructive maintenance, not ordinary validation. Never infer authority to clean from a test request, a failed run, or the presence of ignored files.

**Automation:** Focused cleanup contracts use temporary repositories to prove target selection, dry-run behavior, tracked-file refusal, root verification, and ignored-only deletion with `subset` coverage. The contract does not authorize or exhaustively model every future cleanup implementation.

**Semantic remainder:** `None` after targets and authorization are explicit.

**Exceptions:** None permit broad `git clean`, an unresolved path, or deletion of tracked or historical evidence.

<br />

## Proportional proof (`TEST.PROOF.PROPORTIONAL`)
**Classification:** `advisory`.

**Scope:** Validation planning and handoff for repository changes.

Run focused checks for changed owners and implementations before broader suites. Run write-free checks before scratch-backed tests, safe local tests before optional external integrations, and source-form checks before behavior that depends on that source. Proof must cover the changed boundary and its likely regressions without enabling unrelated network, Parallel, scheduler, or wet work.

Record unavailable proof, skipped optional gates, warnings, generated-output locations, and residual semantic review. A clean checker does not replace the semantic remainder owned by a rule.

A registered checker reaches the required workflow through a repository contract, as [`governance.md`](governance.md) defines that term. Two obligations follow when such a contract is written. When a rule’s migration is partial, gate the migrated cohort and report the unmigrated remainder as a recorded warning naming its deferred record, so a green cohort never reads as repository-wide conformance. When a contract gates a cohort, it must also prove that the checker inspected that cohort: an argument the checker silently rejects yields a vacuous pass, so assert the inspected count rather than the finding count alone.

**Automation:** No checker can decide proportionality. Test selection inventories and coverage reports provide bounded evidence for review.

**Semantic remainder:** Decide whether the selected evidence is sufficient for the risk and scope of the change.

**Exceptions:** Emergency validation may be narrower only when the omitted proof, risk, owner, and required follow-up are recorded.
