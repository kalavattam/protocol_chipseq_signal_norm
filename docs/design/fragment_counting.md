
# What counts as one fragment
Tracks, scaling factors, and input floors all count fragments, and they are right together only if they count the same ones. One module, `utils_frg.py`, reads the fragments of a BAM or CRAM file for all of them. This page says what it takes for a fragment, what it leaves out, and which numbers rest on it.

The start and end of a fragment are 0-based and half-open here, as in BED: a fragment from 100 to 200 has 100 bases. A chromosome’s name and length come from the header of the alignment file.

<br />

## Paired-end reads
A fragment is a pair of reads that meets each of these conditions:
- both reads are aligned to the same chromosome;
- the aligner called the pair proper, and `samtools fixmate` left it so;
- its length is above 0.

The length is the template length of the pair, column 9 of a SAM file (TLEN). In a file that this pipeline aligned, `samtools fixmate` set it: the distance from the start of the forward read to the end of the reverse read. One of the two reads has it above 0, and that read stands for the pair, so a pair counts once. The fragment starts where that read’s alignment starts, and ends its length further on. The bases between the two reads belong to it.

With `--usr_frg <int>`, the fragment starts at the same base and has the given length instead. Which pairs count does not change.

<br />

## Single-end reads
Each aligned read is one fragment. Its length is the number of bases of the read that are aligned. Inserted bases are included; clipped bases and deletions are not. With `--usr_frg <int>`, the length is the given one.

A forward read’s fragment starts where its alignment starts. A reverse read’s fragment ends where its alignment ends, and reaches from there to the left. A longer length therefore extends each read in the direction in which it was sequenced.

The siQ-ChIP scaling factor does not count the length of single-end fragments. It uses `--len_def`, unless a length is given.

<br />

## Pairs of length 0
Two reads can lie back to back and point away from each other: the reverse read ends exactly where the forward read starts. A fragment reaches from the start of its forward read to the end of its reverse read, so no DNA lies between the outer ends of this pair. Its length is 0.

These pairs were written by hand, each marked proper, and then went through `samtools fixmate`. Their reads have 50 bases, and the forward read starts at 500:

| Reverse read | Length of the pair | TLEN of the forward read | Still proper after `samtools fixmate` | Fragment   | Counts now | Counted before |
| :---         | :---               | ---:                     | :---                                  | :---       | :---       | :---           |
| 451 to 501   | 1 base             | 1                        | yes                                   | 500 to 501 | yes        | yes            |
| 450 to 500   | 0 bases            | 0                        | **yes**                               | none       | **no**     | **yes**        |
| 449 to 499   | 1 base past zero   | -1                       | no                                    | none       | no         | no             |

`samtools fixmate` takes the proper mark off a pair whose reads have passed each other, but it leaves the mark at exactly 0. The mark is then all that is left of the pair. It has no bases to put on a track, so a track never had it, and the mean length of the fragments never included it. The counts for the scaling factors and the input floor went by the mark alone and did include it. They now leave it out too, so that every number describes the same fragments.

Of the aligners that this pipeline runs, only BWA-MEM and bwa-mem2 were seen to call such a pair proper, on simulated reads. Bowtie 2 and `bwa aln` were not, and no count from their files changed.

<br />

## What is left out or kept
| Record                                         | `compute_signal` | Scaling factors, input floor |
| :---                                           | :---             | :---                         |
| Unaligned read                                 | left out         | left out                     |
| Pair that is not proper, or of length 0        | left out         | left out                     |
| Supplementary alignment                        | left out         | left out                     |
| **Secondary alignment**                        | **kept**         | **left out**                 |
| **Record that failed quality control** (0x200) | **kept**         | **left out**                 |
| Duplicate                                      | kept             | kept                         |
| Any mapping quality (MAPQ), 0 included         | kept             | kept                         |

The two rows in bold are the only ones where `compute_signal` differs from the two counts. In a file that has such records, `N` from `--report_n_frg` is higher than the count behind a scaling factor or a floor, and the track has fragments that they do not. Whether all should make one choice is open in [`protocol` #79](https://github.com/kalavattam/protocol_chipseq_signal_norm/issues/79).

Duplicates stay because many copies of a sequence can be biology, as in rDNA, and not only the work of PCR. Nothing here reads the mapping quality. Records are removed by it, and duplicates if need be, when a file is aligned or filtered, before anything is counted.

A read of a pair whose mate is missing from the file is still counted if it is marked proper and has a length above 0. This is [`protocol` #219](https://github.com/kalavattam/protocol_chipseq_signal_norm/issues/219).

<br />

## The end of a chromosome, and a mask
A fragment that runs past the end of its chromosome, or before its start, is cut there. It counts once, and its length stays that of the whole fragment.

A mask cuts a fragment in the same way. A fragment with any base outside the mask counts once, however many pieces it has, at its whole length. A fragment wholly inside the mask does not count. See [`compute_signal_mask.md`](./compute_signal_mask.md).

<br />

## Which numbers use this count
| Command                                                                              | Number                                                                           |
| :---                                                                                 | :---                                                                             |
| `compute_signal`, and `execute_compute_signal.sh` and `submit_compute_signal.sh`     | every track and BED output, `--report_n_frg` (`N`), and `--report_n_ovlp` (`L`)  |
| `submit_convert_bam_bed.sh`                                                          | its BED output, except with `--use_awk`                                          |
| `execute_calculate_scaling_factor.sh`, `submit_calculate_scaling_factor.sh`, `spike` | the four counts, unless they are given (`--csv_dep_mip` and the like)            |
| the same two, `siq`                                                                  | the depths, unless they are given; the mean length of pairs, unless one is given |
| `compute_input_floor --mode frag`, BAM or CRAM input                                 | the number of fragments                                                          |

These count something else:
- `compute_input_floor --mode frag` with `--flags_pe` or `--flags_se` counts records, not fragments: each record whose FLAG is in one of the two lists, whatever its length. A list that is not given keeps its default, `99,1123,163,1187` for paired-end records and `0,16,1024,1040` for single-end records. The defaults hold the FLAGs of one read of each proper pair, so on most files the result is the number of fragments and of pairs of length 0.
- `compute_input_floor --mode frag` with BED input counts rows.
- `submit_convert_bam_bed.sh --use_awk` finds fragments as the original siQ-ChIP workflow does. It counts positions from 1, takes lengths from the read sequence, and does not check for proper pairs or duplicates.
