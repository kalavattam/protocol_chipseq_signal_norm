
# Compute-signal test fixtures
These fixtures are synthetic micro-fixtures for fast, deterministic tests of the compute-signal workflow.

They are intentionally small and hand-checkable. Running `make.sh` from `env_protocol` regenerates the fixture set deterministically.

Regenerate fixtures from the repository root with:
```bash
source activate env_protocol
bash tests/fixtures/compute_signal/make.sh
```

Generated fixture outputs are ignored by Git. When required inputs are missing, `tests/run_tests.sh` regenerates this fixture set automatically.

The fixture set covers ratio-mode tests with plain text bedGraph files and signal/coordinate-mode tests with tiny BAM and CRAM files. These fixtures are not derived from real sequencing data. They were written by hand so that expected behavior is easy to inspect and reason about.

<br />

## Files
Readable provenance:
- `make.sh`
- `reference/tiny.fa`
- `sam/se/tiny_se.sam`
- `sam/pe/tiny_pe.sam`
- `sam/pe/mask.sam`

Ratio bedGraph:
- `bedgraph/ratio_A.bedGraph`
- `bedgraph/ratio_B.bedGraph`
- `bedgraph/ratio_headers_A.bedGraph`
- `bedgraph/ratio_headers_B.bedGraph`
- `bedgraph/ratio_A.bedGraph.gz`
- `bedgraph/ratio_B.bedGraph.gz`
- `bedgraph/ratio_A_1.bedGraph`
- `bedgraph/ratio_A_2.bedGraph`

Space-delimited inputs for `merge_bins_bdg.py`, in `test_merge_bins_bdg.sh`:
- `bedgraph/merge_bins/exact.bedGraph`: a run of `1`, a track line, a run of `1.000`, and then `NaN` and `nan`
- `bedgraph/merge_bins/round.bedGraph`: values that merge only after rounding to three significant digits
- `bedgraph/merge_bins/malformed.bedGraph`: one row without a value
- `bedgraph/merge_bins/blank_line.bedGraph`: a track line, a run of `1`, and a blank line at line 4, which the script refuses without leaving an output file

Count bedGraph and per-sample counts:
- `bedgraph/count/tiny_se.bedGraph`
- `bedgraph/count/tiny_se.n_frg.txt`
- `bedgraph/count/tiny_se.n_ovlp.txt`
- `bedgraph/count/tiny_pe.bedGraph`
- `bedgraph/count/tiny_pe.n_frg.txt`
- `bedgraph/count/tiny_pe.n_ovlp.txt`

Count tracks without their counts for the runs where `--csv_pseudo edger` must name the report it lacks:
- `bedgraph/count_bare/bare_se.bedGraph` and `bedgraph/count_bare/bare_pe.bedGraph`: copies of `tiny_se` and `tiny_pe` with no `n_frg` or `n_ovlp` beside them

Alignment fixtures:
- `reference/tiny.fa`
- `reference/tiny.fa.fai`
- `sam/se/tiny_se.sam`
- `sam/pe/tiny_pe.sam`
- `bam/se/tiny_se.bam`
- `bam/se/tiny_se.bam.bai`
- `bam/pe/tiny_pe.bam`
- `bam/pe/tiny_pe.bam.bai`
- `bam/bad_byte/header.bam`: one read on a chromosome whose name has byte 0xE9, which is not UTF-8, so the header is refused when the name is read
- `cram/se/tiny_se.cram`
- `cram/se/tiny_se.cram.crai`
- `cram/pe/tiny_pe.cram`
- `cram/pe/tiny_pe.cram.crai`
- `bam/pe/mask.bam`
- `bam/pe/mask.bam.bai`

Clipping masks for `--fil_mask`, described under [“Clipping-mask fixtures”](#clipping-mask-fixtures):
- `mask/accepted/*.bed` and `mask/accepted/regions.bed.gz`: masks that must be read
- `mask/refused/*.bed` and `mask/refused/*.bed.gz`: masks that must be refused, each named for its fault
- `mask/status/malformed.bed` and `mask/status/malformed.bedGraph`: a mask and a track whose first line starts with `# mask` and is not a mask status

The `ratio_A.bedGraph` and `ratio_B.bedGraph` files are plain four-column bedGraph files with matching bins and no header lines.

The `ratio_headers_A.bedGraph` and `ratio_headers_B.bedGraph` files preserve the same data rows, but include header-like lines for `--skp_pfx` coverage. They include default skipped prefixes (`track`, `browser`, and `#`) plus the custom prefix `customHeader`. A second `customHeader` line sits between data rows, at column 1, since [`INPUT.LINES`](../../../docs/standards/input.md) refuses an indented header.

The `ratio_A.bedGraph.gz` and `ratio_B.bedGraph.gz` files are `gzip -n` copies of the plain pair, for gzip input coverage. `-n` omits the name and timestamp, so regeneration is byte-identical.

The `ratio_A_1.bedGraph` and `ratio_A_2.bedGraph` files are copies of `ratio_A.bedGraph` under two sample names, so that the GNU Parallel test runs two jobs.

The `count/` tracks are what `--method count --siz_bin 10` writes for `sam/se/tiny_se.sam` and `sam/pe/tiny_pe.sam`, written literally rather than by running the tool. Beside each are the two counts a signal run writes and `--csv_pseudo edger` reads back: `n_frg`, the fragment count `N`, and `n_ovlp`, the number of bins those fragments touch, `L`.

| Track     | Fragments              | Bins with value 1 | `N`  | `L`  |
| :---      | :---                   | :---              | :--- | :--- |
| `tiny_se` | `[0, 10)`, `[20, 30)`  | 0, 2              | 2    | 2    |
| `tiny_pe` | `[10, 40)`, `[40, 60)` | 1, 2, 3, 4, 5     | 2    | 5    |

The two tracks differ in `N` and `L`, so an A/B swap changes the derived pseudocount and the pairing test can see one.

<br />

## Row-level expected behavior
| Bin       | A    | B    | Purpose                                                                             |
| :---      | :--- | :--- | :---                                                                                |
| `I:0-10`  | 4    | 2    | Simple unadjusted ratio: `A / B = 2`.                                               |
| `I:10-20` | 0    | 2    | Zero numerator: unadjusted ratio is `0`; with pseudocounts `1:1`, ratio is `1 / 3`. |
| `I:20-30` | 5    | 0    | Zero denominator: test non-finite, stabilized, or filtered behavior.                |
| `I:30-40` | 0    | 0    | Zero-zero bin for `skip_00` behavior before or after scaling.                       |
| `I:40-50` | 2    | 0.5  | Scaling-sensitive finite bin: baseline ratio is `4`.                                |
| `I:50-60` | 1    | 0.04 | Denominator-floor case: with `dep_min = 0.1`, ratio is `10`.                        |
| `I:60-70` | 1    | 3    | Rounding case: with `dp = 3`, ratio is `0.333`.                                     |
| `I:70-80` | 1    | 1    | Stable finite row: ratio is `1`.                                                    |

<br />

## Alignment fixtures
`signal`-mode and `coord`-mode tests use tiny SAM/BAM/CRAM fixtures generated from synthetic SAM and FASTA provenance files.

The SAM and FASTA files serve as readable provenance. The FASTA index, BAM files, BAM indexes, CRAM files, and CRAM indexes are generated with `samtools` by `make.sh`.

<br />

## Clipping-mask fixtures
`mask.sam` holds two contigs, `I` of 1,005 bp and `II` of 200 bp, so that `I` ends in a bin of 5 bp when bins are 10 bp wide. Each read pair is named for what `mask/accepted/regions.bed` does to its fragment. The fragments below are 0-based and half-open.

| Fragment           | Interval     | Regions that touch it | What is left                       |
| :---               | :---         | :---                  | :---                               |
| `cut_in_bin`       | `I:50-150`   | `103-107`             | Two pieces that share bin 100      |
| `cut_same_start`   | `I:60-120`   | `103-107`             | Two pieces that share bin 100      |
| `cut_across_edge`  | `I:180-260`  | `208-212`             | Two pieces that share no bin       |
| `cut_three_in_bin` | `I:290-330`  | `303-305`, `306-308`  | Three pieces that share bin 300    |
| `cut_three_apart`  | `I:390-480`  | `400-420`, `440-460`  | Three pieces that share no bin     |
| `removed`          | `I:402-418`  | `400-420`             | Nothing                            |
| `clipped_left`     | `I:410-435`  | `400-420`             | One piece, clipped at its start    |
| `clear`            | `I:600-700`  | None                  | The whole fragment                 |
| `reverse_single`   | `I:800-810`  | `795-812`             | Nothing, or `750-795` at 60 bp     |
| `cut_last_bin`     | `I:960-1005` | `1001-1003`           | Two pieces that share the last bin |
| `clear_other`      | `II:20-90`   | None                  | The whole fragment                 |
| `clear_tie`        | `II:20-60`   | None                  | The whole fragment                 |

`reverse_single` is one reverse single-end read. With `--usr_frg 60`, its fragment is `I:750-810`, which starts left of the fetch window that holds the read. `clear_tie` starts where `clear_other` does and follows it in the file, although it is shorter, so the order of tied BED rows shows which sort wrote them. The region `II:150-160` touches no fragment.

The other accepted masks cover a file without rows (`empty`), rows out of order (`unsorted`), rows that overlap or abut (`overlapping`, `abutting`), header lines and extra columns (`comments`), and CRLF line endings (`crlf`). `regions.bed.gz` is a `gzip -n` copy of `regions.bed`, and `regions_split` holds the same regions in reverse order, one of them in two rows; all three have the same mask status. `other` holds one region that is not in `regions`. In `mask/refused/`, `many` holds one good row among four bad ones, and the refusal must name each bad one. `gzip_data.bed` is a copy of `regions.bed.gz` and `plain_text.bed.gz` one of `regions.bed`, so the content of neither fits its ending. `truncated.bed.gz` holds the first 40 bytes of `regions.bed.gz`, and `damaged.bed.gz` holds its 10-byte header followed by the plain text of `regions.bed`.

<br />

## Expected test behavior
Tests should use these fixtures to verify ratio outputs, BAM-backed signal output, CRAM-backed signal output with an explicit reference FASTA, and local GNU Parallel behavior where gated by `RUN_PARALLEL=1`.

<br />

## Current and deferred test coverage
The test suite covers submit- and execute-layer ratio mode, BAM-backed signal and coordinate output, and CRAM-backed signal and coordinate output with an explicit reference FASTA. It also covers local GNU Parallel ratio dispatch when gated by `RUN_PARALLEL=1`.

`#TODO`: Add Slurm coverage. Consider extending GNU Parallel coverage to BAM- and CRAM-backed signal paths where that broader matrix provides useful regression protection. Add direct Shell- and Python-script coverage where applicable.
