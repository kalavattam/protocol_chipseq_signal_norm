
# Calculate-scaling-factor test fixtures
These fixtures are realistic micro-fixtures for fast, deterministic tests of the calculate-scaling-factor workflow.

They are intentionally small and hand-checkable. Running `make.sh` from `env_protocol` regenerates the fixture set deterministically.

Regenerate fixtures from the repository root with:
```bash
source activate env_protocol
bash tests/fixtures/calculate_scaling_factor/make.sh
```

Generated fixture outputs are ignored by Git. When required inputs are missing, `tests/run_tests.sh` regenerates this fixture set automatically.

The fixture rows are adapted from tracked example scaling-factor tables under `data/processed/compute_signal/`. They preserve realistic file naming, core table shapes, scaling values, and alignment depths. Synthetic role-specific SAM, BAM, and CRAM fixtures exercise fragment counting.

Alignment fixture basenames are biologically minded because siQ-ChIP tests exercise production filename parsing. PE fixtures use Hho1-like names, and SE fixtures use Brn1-like names.

Spike-in rows also record the canonical coefficient method used alongside the computed value. The default fixture examples use `chiprx_alpha_ratio`.

Minimal siQ-ChIP metadata tables exercise `parse_metadata_siqchip.py` with the deterministic production parsing YAML in `data/raw/docs/parse_metadata_siqchip.yml`. These tables are intentionally small and cover
- exact filename-token parsing,
- configured `matching.fields`,
- explicit `field_to_column` mapping,
- gzip-compressed metadata input,
- duplicate-match rejection,
- missing required calculator inputs,
- optional precomputed `dep_*` and `len_*` values,
- no `len_*` values, which leaves the lengths to the alignment files, and
- optional paired library-loading volume correction.

The parser fixture config `config/parse_metadata_siqchip_field_to_column.yml` proves that filename field names do not need to match metadata table column names when an explicit mapping is supplied.

The production reference config `data/raw/docs/parse_metadata_siqchip_PRJNA857063.yml` and table `data/raw/docs/measurements_siqchip_PRJNA857063.tsv` model factor-tagged logical input names from the human siQ-ChIP paper metadata for future reanalysis readiness without downloading reads.

<br />

## Files
Readable provenance:
- `make.sh`
- `stub_print_args.py`: the stand-in converter, which `make.sh` copies to `tool/print_args.py`

Role-specific SE alignment fixtures:
- `sam/se/IP_WT_log_Brn1_rep1.sc.sam`, `bam/se/IP_WT_log_Brn1_rep1.sc.bam`, `bam/se/IP_WT_log_Brn1_rep1.sc.bam.bai`
- `sam/se/IP_WT_log_Brn1_rep1.sp.sam`, `bam/se/IP_WT_log_Brn1_rep1.sp.bam`, `bam/se/IP_WT_log_Brn1_rep1.sp.bam.bai`
- `sam/se/in_WT_log_Brn1_rep1.sc.sam`, `bam/se/in_WT_log_Brn1_rep1.sc.bam`, `bam/se/in_WT_log_Brn1_rep1.sc.bam.bai`
- `sam/se/in_WT_log_Brn1_rep1.sp.sam`, `bam/se/in_WT_log_Brn1_rep1.sp.bam`, `bam/se/in_WT_log_Brn1_rep1.sp.bam.bai`
- `sam/se/IP_WT_log_Brn1_rep2.sc.sam`, `bam/se/IP_WT_log_Brn1_rep2.sc.bam`, `bam/se/IP_WT_log_Brn1_rep2.sc.bam.bai`
- `sam/se/IP_WT_log_Brn1_rep2.sp.sam`, `bam/se/IP_WT_log_Brn1_rep2.sp.bam`, `bam/se/IP_WT_log_Brn1_rep2.sp.bam.bai`
- `sam/se/in_WT_log_Brn1_rep2.sc.sam`, `bam/se/in_WT_log_Brn1_rep2.sc.bam`, `bam/se/in_WT_log_Brn1_rep2.sc.bam.bai`
- `sam/se/in_WT_log_Brn1_rep2.sp.sam`, `bam/se/in_WT_log_Brn1_rep2.sp.bam`, `bam/se/in_WT_log_Brn1_rep2.sp.bam.bai`

Role-specific PE alignment fixtures:
- `sam/pe/IP_WT_G1_Hho1_6336.sc.sam`, `bam/pe/IP_WT_G1_Hho1_6336.sc.bam`, `bam/pe/IP_WT_G1_Hho1_6336.sc.bam.bai`
- `sam/pe/IP_WT_G1_Hho1_6336.sp.sam`, `bam/pe/IP_WT_G1_Hho1_6336.sp.bam`, `bam/pe/IP_WT_G1_Hho1_6336.sp.bam.bai`
- `sam/pe/in_WT_G1_Hho1_6336.sc.sam`, `bam/pe/in_WT_G1_Hho1_6336.sc.bam`, `bam/pe/in_WT_G1_Hho1_6336.sc.bam.bai`
- `sam/pe/in_WT_G1_Hho1_6336.sp.sam`, `bam/pe/in_WT_G1_Hho1_6336.sp.bam`, `bam/pe/in_WT_G1_Hho1_6336.sp.bam.bai`
- `sam/pe/IP_WT_G1_Hho1_6337.sc.sam`, `bam/pe/IP_WT_G1_Hho1_6337.sc.bam`, `bam/pe/IP_WT_G1_Hho1_6337.sc.bam.bai`
- `sam/pe/IP_WT_G1_Hho1_6337.sp.sam`, `bam/pe/IP_WT_G1_Hho1_6337.sp.bam`, `bam/pe/IP_WT_G1_Hho1_6337.sp.bam.bai`
- `sam/pe/in_WT_G1_Hho1_6337.sc.sam`, `bam/pe/in_WT_G1_Hho1_6337.sc.bam`, `bam/pe/in_WT_G1_Hho1_6337.sc.bam.bai`
- `sam/pe/in_WT_G1_Hho1_6337.sp.sam`, `bam/pe/in_WT_G1_Hho1_6337.sp.bam`, `bam/pe/in_WT_G1_Hho1_6337.sp.bam.bai`

PE spike-in alignment fixtures with a chromosome of their own, `SP_I`, for a mask of two species, in `test_calculate_scaling_factor_mask.sh`:
- `sam/pe/IP_mask.sp.sam`, `bam/pe/IP_mask.sp.bam`, `bam/pe/IP_mask.sp.bam.bai`: 3 fragments
- `sam/pe/in_mask.sp.sam`, `bam/pe/in_mask.sp.bam`, `bam/pe/in_mask.sp.bam.bai`: 2 fragments

Masks and chromosome sizes, in `test_calculate_scaling_factor_mask.sh`:
- `mask/main.bed`: two rows on `I`, which leave out the first and third PE fragments and cut the second
- `mask/both.bed`: the same rows, and one on `SP_I` that leaves out its first fragment
- `mask/empty.bed`: a mask without rows
- `mask/first_read.bed`: one row, which covers the first SE read
- `mask/both.sizes`: the lengths of `I` and `SP_I`

Treatment-name PE alignment variants:
- `bam/pe/IP_WT_G1_HU_Hho1_6336.sc.bam`, `bam/pe/IP_WT_G1_HU_Hho1_6336.sc.bam.bai`
- `bam/pe/in_WT_G1_HU_Hho1_6336.sc.bam`, `bam/pe/in_WT_G1_HU_Hho1_6336.sc.bam.bai`
- `bam/pe/IP_WT_G1_HU_Hho1_6337.sc.bam`, `bam/pe/IP_WT_G1_HU_Hho1_6337.sc.bam.bai`
- `bam/pe/in_WT_G1_HU_Hho1_6337.sc.bam`, `bam/pe/in_WT_G1_HU_Hho1_6337.sc.bam.bai`

The treatment-name variants copy the generated PE main-alignment fixtures under filenames that include a treatment token. They remain available as alignment fixtures, but the deterministic parser tests now use the configured `matching.fields` contract rather than a treatment-specific parser mode.

Reference FASTA:
- `reference/tiny.fa`
- `reference/tiny.fa.fai`

Reference-backed CRAM fixtures:
- `cram/se/*.cram`, `cram/se/*.cram.crai`
- `cram/pe/*.cram`, `cram/pe/*.cram.crai`

Spike-in scaling-factor part files:
- `parts/example_scaling_factors.spike.tsv.part.000000`
- `parts/example_scaling_factors.spike.tsv.part.000002`

siQ-ChIP scaling-factor part files:
- `parts/example_scaling_factors.siq.tsv.part.000000`
- `parts/example_scaling_factors.siq.tsv.part.000002`

Spike-in malformed negative-test part file:
- `parts/malformed_scaling_factors.spike.tsv.part.000003`
- `parts/header_scaling_factors.spike.tsv.part.000004`
- `parts/duplicate_index_A.spike.tsv.part.000005`
- `parts/duplicate_index_B.spike.tsv.part.000005`

siQ-ChIP deterministic metadata parser fixtures:
- `metadata/measurements_siqchip.tsv`
- `metadata/measurements_siqchip.tsv.gz`
- `metadata/measurements_siqchip_lib_volume.tsv`
- `metadata/measurements_siqchip_lib_volume_one_sided.tsv`
- `metadata/measurements_siqchip_lib_volume_zero.tsv`
- `metadata/measurements_siqchip_missing_required.tsv`
- `metadata/measurements_siqchip_duplicate_match.tsv`
- `metadata/measurements_siqchip_precomputed.tsv`
- `metadata/measurements_siqchip_no_length.tsv`

siQ-ChIP metadata parser config fixtures:
- `config/parse_metadata_siqchip_field_to_column.yml`
- `config/parse_metadata_siqchip_malformed.yml`: an unclosed flow sequence, which the YAML loader must refuse

Scaling-factor tables for `relativize_scaling_factors.py`, in `test_relativize_scaling_factors.sh`:
- `table/relativize/spike.tsv`: two IP rows and one input row
- `table/relativize/siq.tsv`: siQ-ChIP values beside a spike-in column
- `table/relativize/missing_scaling.tsv` and `table/relativize/missing_sample.tsv`: each lacks a required column
- `table/relativize/spike.tsv.gz`: a gzip copy of `spike.tsv`, which the reader must accept
- `table/relativize/ragged.tsv`: a row with 2 fields at line 3 under a 3-field header, which the reader must refuse
- `table/relativize/input_only.tsv`: input samples alone, so there is no IP sample to scale by
- `table/relativize/quote_sample.tsv`: a sample name that starts with a quote mark, which the writer must leave bare
- `table/relativize/has_scaled.tsv`: a table that already has a `scaled` column, which the writer must refuse as a repeated column name

Rows for `write_header.sh`, in `test_write_header.sh`:
- `table/write_header/siq_row.tsv`: one siQ-ChIP data row
- `table/write_header/spike_row.tsv`: one spike-in data row
- `table/write_header/spike_headered.tsv`: the spike-in row under its header

Rows made under a mask, which end in the digest of the mask and its mode, in `test_mask_tables.sh`:
- `parts/masked.spike.tsv.part.000000` and `parts/masked.spike.tsv.part.000001`: two spike-in rows made under one mask
- `parts/masked_other.spike.tsv.part.000002`: a spike-in row made under another mask
- `parts/masked_short_digest.spike.tsv.part.000003`: a digest of 63 digits, so the row is not a masked one
- `parts/masked.siq.tsv.part.000000` and `parts/masked.siq.tsv.part.000001`: two siQ-ChIP rows made under one mask, without and with library volumes
- `parts/masked_no_volume.siq.tsv.part.000002`: a masked siQ-ChIP row without the two library-volume fields that it must have

Coefficient tables with the columns `mask_sha256` and `mode`, in `test_mask_columns.py`:
- `table/mask/masked.tsv`: two rows made under one mask
- `table/mask/two_masks.tsv`: two rows made under different masks
- `table/mask/masked_and_unmasked.tsv`: a row made under a mask beside one that names none
- `table/mask/no_mode.tsv`: a digest without a mode

Empty placeholder BAM files for the siQ-ChIP metadata parser, which matches metadata rows to files by name and never opens them, in `test_calculate_scaling_factor_siq_yaml.sh`:
- `bam/placeholder/IP_WT_G1_Hho1_6336.sc.bam`, which matches a metadata row
- `bam/placeholder/IP_WT_G1_Hho1_9999.sc.bam`, which matches none
- `bam/placeholder/IP_WT_G1_HU_Hho1_6336.sc.bam`, whose name holds an extra token
- `bam/placeholder/IP_HeLa_DMSO_H3K18ac_rep1.hs.bam`, for the PRJNA857063 configuration

A paired-end IP BAM with an earlier record, for `test_qsort_bam_record.sh`:
- `bam/prior_record.bam`: `bam/pe/IP_WT_G1_Hho1_6336.sc.bam` with one earlier record line, `@CO pipeline: chain=align_fastqs`, after its header lines. It stands for a file that `align_fastqs` wrote.
- `cram/prior_record.cram`: a CRAM copy of it

A stand-in converter, for `test_alignment_processing_opt_applicability.sh`:
- `tool/print_args.py`: writes the arguments it was given to its `--fil_out`, so the test can see what `submit_convert_bam_bed.sh` passed it

The siQ metadata fixtures cover
- the production deterministic parser config,
- explicit field-to-column mapping,
- gzip input,
- duplicate matches,
- optional library-loading volume correction,
- precomputed depth and fragment-length values, and
- malformed metadata tables.

Library-volume fixtures exercise
- the valid paired correction path and
- malformed one-sided, zero, and nonnumeric values.

The nonconsecutive numeric suffixes exercise deterministic numeric ordering when input paths are supplied in reverse order.

The malformed part contains too few fields and exercises combiner validation.

The header-looking part and duplicate-index pair exercise additional combiner validation without creating those static inputs inside tests.

siQ-ChIP part files may include optional `lib_vol_ip` and `lib_vol_in` fields. Output headers include those columns only when at least one combined part row supplies the paired library-loading volume correction.

<br />

## Alignment-backed spike-in expected behavior
| sample | main IP | spike IP | main input | spike input | `chiprx_alpha_ratio` |
| :---   | ---:    | ---:     | ---:       | ---:        | ---:                 |
| `A`    | 3       | 1        | 2          | 2           | `2`                  |
| `B`    | 2       | 2        | 3          | 1           | `0.5`                |

The serial execute-layer test uses these generated alignment files directly. Its baseline case does not provide depth overrides, so the workflow counts the fragments of each file and automatically detects the SE layout.

<br />

## Current and deferred test coverage
The test suite covers
- direct spike-in and siQ-ChIP part-file combination,
- numeric ordering,
- dry-run behavior,
- malformed input rejection,
- overwrite protection,
- explicit part-file cleanup,
- direct spike-in and siQ-ChIP Python calculator behavior,
- siQ-ChIP metadata parsing,
- serial submit/execute wrapper behavior for both scaling-factor branches, and
- gated local GNU Parallel wet execution.

Metadata parser coverage includes
- compressed tables,
- deterministic filename token parsing,
- configured matching fields,
- explicit field-to-column mapping,
- ambiguous-match rejection,
- zero-match rejection,
- missing required metadata rejection,
- precomputed `dep_*` and `len_*` values, and
- paired library-volume validation.

Wrapper coverage exercises
- expected failures,
- CRAM/reference behavior,
- mixed SE/PE layouts,
- mixed BAM/CRAM inputs,
- siQ equation validation,
- spike-in method validation,
- alignment-derived counts,
- automatic SE/PE detection,
- every canonical spike-in coefficient, and
- broadcast depth overrides.

The scaling-factor rows intentionally contain only core workflow values. Compute downstream denominator floors separately with `python -m protocol_chipseq_signal_norm.cli.compute_input_floor`.

`#TODO`: Add calculate-scaling-factor Slurm coverage.
