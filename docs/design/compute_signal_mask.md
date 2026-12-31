
# Clipping-mask reference and design
`--fil_mask <bed>` excludes regions of the genome from a track, from BED output, from the counts `N` and `L`, and from the scaling factors and input floors that go with them. This page says what the mask does to each of them and why. [`fragment_counting.md`](./fragment_counting.md) says what counts as one fragment. The help of each command documents the options themselves.

Three options belong to a mask: `--fil_mask` names the regions, `--mode_mask` says how they are excluded, and `--chr_siz` names the chromosomes of a second species. These commands take all three:

| Command                                                                     | What the mask reaches                                                                                              |
| :---                                                                        | :---                                                                                                               |
| `compute_signal`                                                            | Tracks, BED output, and both count reports.                                                                        |
| `execute_compute_signal.sh`, `submit_compute_signal.sh`                     | The same, through `compute_signal`. `--mode ratio` refuses `--fil_mask`: its tracks say what they are.             |
| `submit_convert_bam_bed.sh`                                                 | BED output, through `compute_signal`. `--use_awk` finds fragments in its own way, so the two are refused together. |
| `execute_calculate_scaling_factor.sh`, `submit_calculate_scaling_factor.sh` | The fragment counts and mean fragment lengths behind a scaling factor.                                             |
| `compute_input_floor`                                                       | The fragment count and the genome size. `--mode dist` refuses `--fil_mask`: its track says what it is.             |

Use one mask for all the files of an analysis: the tracks, the counts, the factors, and the floors.

<br />

## Mask file
A mask is a BED file in 0-based, half-open coordinates, and it means the union of its rows: they are sorted, and those that overlap or abut are merged. Reading is strict, because a mask that is misread excludes the wrong bases without any other sign. `compute_signal` refuses each of the following before it writes anything, and one message names every bad row:
- a row with fewer than three tab-separated fields;
- a coordinate that is not a whole number of 0 or more in the digits 0-9;
- an empty or reversed interval;
- an interval that ends past its chromosome;
- a chromosome that neither the BAM or CRAM file nor the `--chr_siz` table names, with the matching name when only a `chr` prefix differs;
- a line that [`INPUT.LINES`](../standards/input.md) refuses, such as a blank one.

`compute_signal` leaves out no chromosome of the BAM or CRAM file, so a mask may have rows on any of them, the mitochondrial one included. A file with no rows is no mask: every output has the bytes that it has without `--fil_mask`.

A file whose first line starts with `# mask` is refused as well. Such a file was itself made under a mask, and its rows are not the regions of one: a `.mask_zone.bed` also lists whole bins, and a masked BED output lists pieces of fragments. A comment on the first line of a mask, such as `# masked regions`, may therefore not start with `# mask`; reword it or move it down.

A mask that is a folder, a device, or a pipe, that is not UTF-8 text, or whose content does not fit its ending is refused, and the message names it. A name that ends in `.gz` must hold gzip data, and no other name may.

<br />

## One mask for two species
A mask may hold regions of a main genome and of a spike-in genome, while each species has a BAM or CRAM file of its own. Each file has only its own chromosomes, so every row of the other species names a chromosome that the file does not have. Such a row could also be a misspelled name, and `--chr_siz` tells the two apart. It takes a table with the name of a chromosome in column 1 and its length in column 2, such as a `chrom.sizes` file or a `.fai` index. A table for a mask of two species lists the chromosomes of both, so one table serves every file of a run:

| Chromosome of the mask row    | What happens to the row                                              |
| :---                          | :---                                                                 |
| In the BAM or CRAM file       | It is used.                                                          |
| In the `--chr_siz` table only | Its end is checked against the length there, and then it is skipped. |
| In neither                    | The run is refused, and the message names `--chr_siz`.               |

For BAM and CRAM input, the header decides which chromosomes a run has and how long they are. `--chr_siz` only checks: it never adds a chromosome, and never changes a track, a count, or a factor. If the table and the header give one chromosome different lengths, they are of different genomes, and the run is refused.

A row that would be skipped is refused in one case: its name differs only by a `chr` prefix from that of a chromosome of the BAM or CRAM file, and both have the same length. That is the same chromosome under another name, and skipping the row would leave its region unmasked without a word.

The status line below is that of the whole mask, skipped rows included, so the files of both species say that they were made under the same mask. A run whose mask has rows on the other species alone is a masked run too: its values are those of a run without a mask, and its files have the line.

The two genomes need different chromosome names, such as `I` and `SP_I`. If both have an `I`, a row on `I` applies to both files, since a mask row says nothing else about its genome. `--chr_siz` refuses such a pair only when the two lengths differ.

<br />

## Clipping
`--mode_mask clip` is the only mode and the default. A fragment that touches the mask keeps the pieces of it that lie outside, and each piece carries the length of the whole fragment. A fragment wholly inside the mask is removed.

Fragments are clipped where they are read from the BAM or CRAM file, in the two iterators that every track, BED file, and count draws from. All the pieces of a fragment come from the one task that owns the fragment, so a fragment is clipped once, whatever `--threads`, `--engine`, and `--siz_win` are. Tracks made with `count`, `cpm`, or `unadj`, masked BED output, and the counts have the same bytes under all of them. Tracks made with `frag` or `norm` have the same bytes under every thread count, but differ in their last digits between engines and between window sizes, which add the same fractions in another order. The hidden `--mode_exec as_completed` adds them in the order in which the tasks end, so its last digits can vary from run to run. The last digits differ in the same way without a mask.

Each piece also carries the end of the piece before it. That is how a counter tells a second piece from a second fragment, and how it finds a bin that two pieces share.

`N`, `L`, and the fragments that the mask removes or clips are counted while the output is made, in the same pass and from the same pieces. Each task counts its own fragments, and the counts are added up at the end. Only a run that writes no output reads the alignments for the counts alone. This is so with and without a mask.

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

## How a file says which mask it was made under
Two files can be combined only if both were made under the same mask, or both without one. A masked track beside an unmasked count gives a wrong number and no error, so each file says what it was made under. Every file that `compute_signal` writes under a mask starts with this line:
```txt
# mask sha256=<digest> mode=<mode>
```

The digest is the SHA-256 of the merged regions, written as tab-separated `chrom`, `start`, and `end` rows. A compressed mask, or one with the same regions in another order, is therefore the same mask. The line is in the bedGraph track, the BED output, both count reports, and `.mask_zone.bed`. `.mask_frg.tsv` is a table, which [`OUTPUT.TABLE.CELLS`](../standards/output.md) keeps free of `#` lines, so it has the columns `mask_sha256` and `mode` in every row instead. A file made without a mask has no such line.

One function, `read_status` in `utils_mask.py`, reads the line. A file whose first line does not start with `# mask` is unmasked. A first line that starts with `# mask` and does not have the form above is refused.

| Command                                                                 | What it does with the line                                                                                                                                                                                           |
| :---                                                                    | :---                                                                                                                                                                                                                 |
| `compute_signal_ratio`                                                  | Refuses two tracks that differ and names both. Writes the line first in its output and in its `.track` file. With `--dep_min` or `--scl_fct`, it prints a note that the number may be for another mask, and goes on. |
| `compute_pseudo`, `compute_pseudo_deeptools`                            | Refuse two tracks that differ, even when a count is given in place of one of them. Refuse a masked track beside a count that is given without its track.                                                             |
| `submit_compute_signal.sh`, method `edger`                              | Refuses when the two tracks and their four count reports do not all have the same status.                                                                                                                            |
| `merge_bins_bdg`                                                        | Copies the line to its output.                                                                                                                                                                                       |
| `compute_input_floor --mode frag`                                       | Refuses a BED file that has the line, since its rows are pieces and not fragments.                                                                                                                                   |
| `submit_compute_signal.sh`, `execute_compute_signal.sh`, `--mode ratio` | Pass both tracks to `compute_signal_ratio`, which refuses two that differ.                                                                                                                                           |
| `compute_input_floor --mode dist`, `sum_bdg`                            | Read each track on its own, so they compare nothing and skip the line.                                                                                                                                               |

<br />

## A masked count report has two lines
Under a mask, `.n_frg.txt` and `.n_ovlp.txt` hold the mask line and then the number. Without a mask they hold the number alone. In this repository, one function reads them: `resolve_pseudo_edger` in `bin/submit_compute_signal.sh`, which leaves the line out. Code elsewhere that takes the whole file as a number must do the same, for example with `grep -v '^#'`.

<br />

## What loses the line
A file without the line reads as unmasked, and no command can tell that it was not. The line is lost in these cases:
- a bigWig, which has no place for it;
- a file that `bedtools` or another program wrote without its header;
- a line put above it, such as a `track` line, since only the first line is read;
- a bare number that is passed on, such as a count typed after `--n_ovlp_A`.

Keep the masked bedGraph, and name such files so that a reader can tell they are masked.

These programs were run on small synthetic files that start with the line:

| Program                                | Version | With the line                                                                                                  |
| :---                                   | :---    | :---                                                                                                           |
| `bedGraphToBigWig` from bigtools       | 0.5.8   | Stops with an error, and leaves a file that is not a bigWig. This is the version that `env_protocol` installs. |
| `bedGraphToBigWig` from UCSC           | 2.10    | Works, with the same values as without the line.                                                               |
| `bedtools intersect`, `bedtools merge` | 2.31.1  | Work, and drop the line. `bedtools intersect -header` keeps it.                                                |
| `bgzip`, then `tabix -p bed`           | 1.25    | Work, and keep the line.                                                                                       |
| `sort -k1,1 -k2,2n`                    | macOS   | Keeps the line first.                                                                                          |
| IGV: bedGraph, `.bedGraph.gz`, and BED | 2.19.9  | Shows the same picture as without the line.                                                                    |

To make a bigWig with the `bedGraphToBigWig` of `env_protocol`, take the line off on the way:
```bash
grep -v '^#' masked.bedGraph | bedGraphToBigWig - chrom.sizes masked.bw
```

<br />

## Scaling factors and input floors
**Counts.** Under a mask, the scaling-factor drivers count fragments, and find their mean length, as `compute_signal` does: a fragment with any base outside the mask counts once, at its whole length. Counts given by hand, with `--csv_dep_mip` and its three siblings or in the metadata table, are refused, since a bare number does not say whether the mask was applied.

**Lengths, masses, and volumes.** A mean fragment length from the metadata table or the command line is used as given. It describes all the DNA, masked regions included, as do the masses and volumes, and a note says so.

**The table.** Each row of a scaling-factor table that was made under a mask ends in the columns `mask_sha256` and `mode`. The commands that read such tables check both columns, and they refuse to join rows that were made under different masks. A table made without a mask has neither column.

**A factor used with a track.** `--scl_fct` takes a bare number, and nothing in it says which mask it is for. The factor must come from counts under the mask of the track that it multiplies. `compute_signal` with a mask, and `compute_signal_ratio` with masked tracks, use the factor as given and print a note with the digest and the mode of the mask. Compare them with `mask_sha256` and `mode` in the table that the factor came from.

**The floor.** [`compute_input_floor.md`](./compute_input_floor.md#under-a-mask) says what a mask changes in it. A floor is a bare number too, so `compute_input_floor` prints the digest and the mode of the mask that it is for.

<br />

## By-products
A masked run writes two more files beside its output. Their names are the full name of the output, extension and `.gz` included, with these endings:

| Ending           | Contents                                                                                                                                                                                              |
| :---             | :---                                                                                                                                                                                                  |
| `.mask_zone.bed` | The affected zone: each merged region, named `masked`, and each bin that the mask covers in part, named `partial`. There are no `partial` rows when the run has no bins.                              |
| `.mask_frg.tsv`  | For each merged region, the fragments removed and clipped, then a `total` row. A fragment counts once in each region it touches and once in the total, so the rows can add up to more than the total. |

The output is written first, then the count reports, and then these two files, so a run whose output fails leaves every old file as it was. Each file is replaced on its own, so a run that fails after its output, for example on a full disk, can leave a new output beside older reports or by-products. The run ends with an error, and running it again puts them right.

A run that writes only reports has no track to name them after, so they take the name of the first report that it writes: that of `--report_n_frg`, or else that of `--report_n_ovlp`.

A later run removes the old by-products of each output that it replaces, with or without a mask, so that none is left to describe a file that is gone. It keeps the files that it has just written. It removes only what `compute_signal` wrote: a `.mask_zone.bed` that starts with the mask line, and a `.mask_frg.tsv` with the expected header. It leaves any other file of that name and prints a note.

<br />

## Refusals that protect files
`compute_signal` refuses to run when an output or a by-product would replace the mask, by whatever path or link. With or without a mask, it refuses two outputs of one run that have the same path, since the second would overwrite the first. Two names in one folder that differ only by letter case are refused as well, on every system, since a disk that ignores case, as on most Macs, holds only one of them.

It does not refuse to write because of what is beside the output. Files are checked where they are combined, and a check at write time would miss a file that is moved or copied later.

<br />

## Two ways not taken
- **Records beside the output.** A small file beside each output held the digest, and a run was refused when a count report of the same base name had no matching record. A record stays behind when its file is copied, moved, or renamed, and nothing then says that the file is masked. The refusal also went by names, so it stopped runs that were safe.
- **A full record of each run.** A file could list every output of a run with its checksum, and locks could keep two runs apart. That would also find a file that was changed later. It is much more to build and to keep, and each command would have to find the record before it could read a track.
