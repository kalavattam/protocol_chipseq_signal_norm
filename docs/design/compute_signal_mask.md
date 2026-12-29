
# Clipping-mask reference and design
`compute_signal --fil_mask <bed>` excludes regions of the genome from a track, from BED output, and from the counts `N` and `L`. This page says what the mask does to each of them and why. `compute_signal --help` documents the options themselves.

The mask is an option of `compute_signal` alone. The workflow drivers do not pass it on, and the fragment counts behind the scaling factors and the input floor do not apply it, so a masked track should not yet be combined with either.

<br />

## Mask file
A mask is a BED file in 0-based, half-open coordinates, and it means the union of its rows: they are sorted, and those that overlap or abut are merged. Reading is strict, because a mask that is misread excludes the wrong bases without any other sign. `compute_signal` refuses each of the following before it writes anything, and one message names every bad row:
- a row with fewer than three tab-separated fields;
- a coordinate that is not a whole number of 0 or more in the digits 0-9;
- an empty or reversed interval;
- an interval that ends past its chromosome;
- a chromosome that the run does not use, with the matching name when only a `chr` prefix differs;
- a line that [`INPUT.LINES`](../standards/input.md) refuses, such as a blank one.

The mitochondrial chromosomes that `compute_signal` filters out count as chromosomes the run does not use. A file with no rows is an empty mask, which changes no value.

<br />

## Clipping
`--mode_mask clip` is the only mode and the default. A fragment that touches the mask keeps the pieces of it that lie outside, and each piece carries the length of the whole fragment. A fragment wholly inside the mask is removed.

Fragments are clipped where they are read from the BAM or CRAM file, in the two iterators that every track, BED file, and count draws from. All the pieces of a fragment come from the one task that owns the fragment, so the result does not depend on `--threads`, `--engine`, or `--siz_win`.

Each piece also carries the end of the piece before it. That is how a counter tells a second piece from a second fragment, and how it finds a bin that two pieces share.

<br />

## What the mask does to each output
| Output  | Under a mask                                                                                                         |
| :---    | :---                                                                                                                 |
| `N`     | Each fragment with any base outside the mask counts once, however many pieces it has.                                |
| `L`     | Each such fragment counts once in every bin that its pieces touch, even when two of them share the bin.              |
| `unadj` | Each bin takes the overlap of the pieces, in base pairs.                                                             |
| `frag`  | The overlap is divided by the length of the whole fragment, so a bin outside the mask keeps its unmasked value.      |
| `norm`  | The `frag` value is divided by `N` under the mask.                                                                   |
| `count` | A fragment adds 1 to each bin that its pieces touch, so the track sums to `L`.                                       |
| `cpm`   | The `count` track is scaled to sum to one million.                                                                   |
| BED     | Each piece is one row, and column 4 is the length of the whole fragment. Rows are ordered by start, end, and length. |

A `frag` track sums to `N` less the share of each kept fragment that is masked. A fragment that runs past the end of its chromosome is also cut there, with or without a mask, and loses that share too.

A BED file written under a mask has more rows than fragments, so its number of rows is not `N`. Take `N` from `--report_n_frg`.

A bin that the mask covers in part reports what its unmasked bases collected. The value is not rescaled, and the bin is listed in the affected zone. A ratio of two tracks in such a bin is the ratio over its unmasked bases, which can differ from the ratio over the whole bin when signal is uneven within it.

The affected zone lists local changes only. `norm` and `cpm` also change in every other bin, by one factor for the whole track, because the mask changes the `N` or `L` that they divide by.

<br />

## Records
A masked run writes three files beside its output, whose names replace the output’s extension and any `.gz`:

| File             | Contents                                                                                                                                                                                              |
| :---             | :---                                                                                                                                                                                                  |
| `.mask.tsv`      | The sidecar: the SHA-256 digest of the mask file and the mode, under the header `sha256`, `mode`.                                                                                                     |
| `.mask_zone.bed` | The affected zone: each merged region, named `masked`, and each bin that the mask covers in part, named `partial`. There are no `partial` rows when the run has no bins.                              |
| `.mask_frg.tsv`  | For each merged region, the fragments removed and clipped, then a `total` row. A fragment counts once in each region it touches and once in the total, so the rows can add up to more than the total. |

An empty mask writes them too. A report whose base name differs from the output’s gets a sidecar of its own, so every report made under a mask has one beside it. The count reports stay bare numbers, since other commands read them. The records are written after every alignment has been read and before any masked output, so a run that stops on an unreadable input leaves none.

<br />

## Refusals that protect existing files
`compute_signal` refuses to run when an output or a record would replace the mask itself, by whatever path or link, and when a named output has the path of a record.

It also refuses when an `.n_frg.txt` or `.n_ovlp.txt` report with the run’s base name exists and its sidecar does not hold the same digest and mode. Later steps find the reports of a track by name, and a masked track beside unmasked reports would be combined with them unnoticed. The refusal applies even when the run would write that report again; move the old report, or choose another output path.
