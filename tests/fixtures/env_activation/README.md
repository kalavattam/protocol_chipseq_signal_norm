
# Environment-activation test fixtures
These fixtures let a test run a driver with no environment active and check that the driver activates `env_protocol` in its own shell. A stub Conda base stands in for the real one, so the test can start from no active environment on any machine, and its `tool/` directory stands in for the environment’s `bin/`. The test puts only the `conda` stub and the system directories on `PATH`, so a driver finds its tools only once it has activated the environment.

Each tool stub fails if it is ever called. A dry run only checks that its tools are on `PATH`, so a test using these stubs also proves that the dry run ran none of them.

A dry run also only checks that its input files exist, so the BAM and measurement-table inputs are one-line placeholders. The test’s only other input is `download_fastqs`’ dry-run metadata, `metadata/dry_pe.tsv`, which `tests/run_tests.sh` builds with the checker fixtures for every test group.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/env_activation/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

<br />

## Files
Readable provenance:
- `make.sh`
- `stub_conda.sh`: the `conda` stub, which `make.sh` copies to `conda/bin/conda`. It answers `conda info --base` with the stub base and `conda env list` with `env_protocol` alone.
- `stub_conda_hook.sh`: the Conda Shell hook stub, which `make.sh` copies to `conda/etc/profile.d/conda.sh`, where `handle_env` sources it. Its `conda activate` puts `tool/` first on `PATH` and sets `CONDA_DEFAULT_ENV`.
- `stub_tool_fail.sh`: the tool stub, which `make.sh` copies once for each tool the drivers check for in the environment

Generated placeholder inputs, each one line reading “placeholder: a dry run checks only that this file exists”:
- `bam/IP_placeholder.sc.bam` and `bam/in_placeholder.sc.bam`
- `metadata/measurements_placeholder.tsv`

Generated command stubs:
- `conda/bin/conda`
- `conda/etc/profile.d/conda.sh`, which is sourced, not run, so it is not executable
- `tool/calculate_scaling_factor_siqchip`, `tool/calculate_scaling_factor_spike`, `tool/compute_signal`, `tool/compute_signal_ratio`, `tool/parse_metadata_siqchip`, `tool/samtools`, and `tool/wget`, each printing an error and exiting 1 when called

<br />

## Current and deferred test coverage
Current coverage in `tests/contract/interfaces/test_env_activation.sh`:
- a dry run of `execute_calculate_scaling_factor.sh`, `execute_compute_signal.sh`, and `execute_download_fastqs.sh`, each without and with `--verbose`, exits 0 and finds every tool, and under `--verbose` `handle_env` reports activating `env_protocol`;
- the download driver’s case is a counted skip on a host with `wget` in `/usr/bin` or `/bin`, where its tool check would pass without activation.

Deferred:
- rows for the other `execute_*.sh` drivers, which already activate the environment in their own shell.
