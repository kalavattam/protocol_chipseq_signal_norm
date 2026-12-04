
# Downloading, processing, and concatenating *S. cerevisiae* and *S. pombe* genome files
**Supporting code and documentation for the [manuscript](../../docs/protocol_chipseq_signal_norm.pdf) “ChIP-seq Data Processing and Relative and Quantitative Signal Normalization for *Saccharomyces cerevisiae*,” published 2025-05-05 in [*Bio-protocol* (volume 15, issue 9)](https://bio-protocol.org/en/archive?vol=15&issid=1370)**.

**Author:** *Kris Alavattam*

This notebook provides a step-by-step workflow for downloading, processing, and concatenating *Saccharomyces cerevisiae* and *Schizosaccharomyces pombe* FASTA and GFF3 genome files. The processed genome files are used for read alignment in the ChIP-seq data processing workflow described in the manuscript, while the GFF3 file supports annotation and interpretation of ChIP-seq signal visualizations.

***Note:** Each code block is designed to be executed sequentially, as some variables and processed files generated in earlier steps are required for later steps.*

***Note:** If using a high-performance computing cluster (HPCC), request an interactive node to ensure adequate resources for running code in the below chunks. The specific command (e.g., `grabnode` at Fred Hutch Cancer Center) will depend on the job scheduler setup. (This step is unnecessary if running the code on a local machine.)*

<br />

## Table of contents
<details>
<summary><i>Table of contents</i></summary>
<br />
<!-- MarkdownTOC -->

1. [1. Establish directory structure for genome files](#1-establish-directory-structure-for-genome-files)
1. [2. Download, extract, and organize *S. cerevisiae* genome files](#2-download-extract-and-organize-s-cerevisiae-genome-files)
1. [3. Download, extract, and organize *S. pombe* files](#3-download-extract-and-organize-s-pombe-files)
1. [4. Prepare *S. cerevisiae* FASTA file for concatenation](#4-prepare-s-cerevisiae-fasta-file-for-concatenation)
1. [5. Prepare *S. cerevisiae* GFF3 file for concatenation](#5-prepare-s-cerevisiae-gff3-file-for-concatenation)
1. [6. Make readable subsets of the *S. cerevisiae* GFF3 file](#6-make-readable-subsets-of-the-s-cerevisiae-gff3-file)
1. [7. Prepare *S. pombe* FASTA file for concatenation](#7-prepare-s-pombe-fasta-file-for-concatenation)
1. [8. Prepare *S. pombe* GFF3 file for concatenation](#8-prepare-s-pombe-gff3-file-for-concatenation)
1. [9. Concatenate the processed FASTA and GFF3 files](#9-concatenate-the-processed-fasta-and-gff3-files)

<!-- /MarkdownTOC -->
</details>
<br />

<a id="1-establish-directory-structure-for-genome-files"></a>
## 1. Establish directory structure for genome files
<details>
<summary><i>Text: Establish directory structure for genome files.</i></summary>
<br />

This step sets up the directory structure for organizing *S. cerevisiae* and *S. pombe* genome files. Separate subdirectories are created for `raw` and processed (`proc`) FASTA and GFF3 files, along with a directory for concatenated genome files (`concat`). A temporary directory (`tmp`) is also included for intermediate processing steps.
</details>
<br />

<details>
<summary><i>Bash code: Establish directory structure for genome files.</i></summary>

```bash
#!/usr/bin/env bash

# Optional: Request an interactive node. For 1 core, 20 GB memory, 1 day, and
# no GPU, run 'grabnode'.

# Define path variables: the repository, its genome directory, the directory of
# the AWK programs that later steps run, and the directories of each organism
# and of the concatenated files. Warning: change 'dir_rep' as needed.
dir_rep="${HOME}/repos/protocol_chipseq_signal_norm"
dir_gen="${dir_rep}/data/genomes"
dir_awk="${dir_rep}/lib/awk"
dir_sc="${dir_gen}/cerevisiae"
dir_sp="${dir_gen}/pombe"
dir_cc="${dir_gen}/concat"

# Create subdirectories for storing FASTA and GFF3 files.
mkdir -p "${dir_sc}"/{fasta,gff3}/{raw,proc}
mkdir -p "${dir_sp}"/{fasta,gff3}/{raw,proc}
mkdir -p "${dir_cc}"/{fasta,gff3}/proc

# Create a temporary directory for intermediate files.
mkdir -p "${dir_sc}/tmp"
```
</details>
<br />

<a id="2-download-extract-and-organize-s-cerevisiae-genome-files"></a>
## 2. Download, extract, and organize *S. cerevisiae* genome files
<details>
<summary><i>Text: Download, extract, and organize </i>S. cerevisiae<i> genome files.</i></summary>
<br />

This step downloads the *S. cerevisiae* genome and annotation files from the [Saccharomyces Genome Database (SGD)](https://www.yeastgenome.org/). The genome files are provided as a compressed tarball&mdash;a compressed archive (`.tgz`) containing multiple related files (more information [here](https://en.wikipedia.org/wiki/Tar_(computing))). After downloading, the tarball is extracted in the temporary directory, `tmp`. The FASTA and GFF3 files are then moved to their respective `raw` data directories for further processing. To conserve space, `tmp` is removed after extraction.
</details>
<br />

<details>
<summary><i>Bash code: Download, extract, and organize </i>S. cerevisiae<i> genome files.</i></summary>

```bash
# Define S. cerevisiae URL, tarball, and file names.
lnk_sc_fa_1="http://sgd-archive.yeastgenome.org/sequence"
lnk_sc_fa_2="S288C_reference/genome_releases"
tarball="S288C_reference_genome_R64-5-1_20240529.tgz"
fil_sc_fa="S288C_reference_sequence_R64-5-1_20240529"
unpack="${fil_sc_fa/sequence/genome}"
fil_sc_g3="saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz"

# Download the tarball to the S. cerevisiae directory.
curl \
    -o "${dir_sc}/${tarball}" \
    "${lnk_sc_fa_1}/${lnk_sc_fa_2}/${tarball}"

# Unpack the tarball in the temporary directory.
tar \
    -xzf "${dir_sc}/${tarball}" \
    -C "${dir_sc}/tmp"

# Move the FASTA and GFF3 files to corresponding raw directories.
mv \
    "${dir_sc}/tmp/${unpack}/${fil_sc_fa}.fsa.gz" \
    "${dir_sc}/fasta/raw/"

mv \
    "${dir_sc}/tmp/${unpack}/${fil_sc_g3}" \
    "${dir_sc}/gff3/raw/"

# Clean up the temporary directory (but retain the original tarball).
rm -rf "${dir_sc}/tmp"
```
</details>
<br />

<a id="3-download-extract-and-organize-s-pombe-files"></a>
## 3. Download, extract, and organize *S. pombe* files
<details>
<summary><i>Text: Download, extract, and organize </i>S. pombe<i> files</i></summary>
<br />

This step downloads the *S. pombe* genome and annotation files from [Pombase](https://www.pombase.org/). Unlike *S. cerevisiae*, these files are available individually, so they are downloaded directly as compressed FASTA and GFF3 files. The downloaded files are stored in their respective `raw` data directories for further processing.
</details>
<br />

<details>
<summary><i>Bash code: Download, extract, and organize </i>S. pombe<i> files</i></summary>

```bash
# Define the S. pombe URL and file names.
lnk_sp_1="https://www.pombase.org/data"
lnk_sp_2="releases/pombase-2024-11-01"
fil_sp_fa="Schizosaccharomyces_pombe_all_chromosomes.fa.gz"
fil_sp_g3="Schizosaccharomyces_pombe_all_chromosomes.gff3.gz"

# Download and store the S. pombe FASTA file.
curl \
    -o "${dir_sp}/fasta/raw/${fil_sp_fa}" \
    "${lnk_sp_1}/${lnk_sp_2}/fasta/chromosomes/${fil_sp_fa}"

# Download and store the S. pombe GFF3 file.
curl "${lnk_sp_1}/${lnk_sp_2}/gff/${fil_sp_g3%.gz}" \
    | gzip \
        > "${dir_sp}/gff3/raw/${fil_sp_g3}"
```
</details>
<br />

<a id="4-prepare-s-cerevisiae-fasta-file-for-concatenation"></a>
## 4. Prepare *S. cerevisiae* FASTA file for concatenation
<details>
<summary><i>Text: Prepare </i>S. cerevisiae<i> FASTA file for concatenation</i></summary>
<br />

This step processes the *S. cerevisiae* FASTA file to standardize chromosome names and simplify headers for downstream analysis. The script removes unnecessary prefixes (e.g., “chr”), renames the mitochondrial chromosome to “Mito,” and retains only relevant sequence information. The processed FASTA file is then compressed and stored in the designated directory for further use in genome concatenation.
</details>
<br />

<details>
<summary><i>Bash code: Prepare </i>S. cerevisiae<i> FASTA file for concatenation</i></summary>

```bash
# Define directories and file names for raw and processed FASTA files.
dir_sc_fa="${dir_sc}/fasta"
dir_sc_fa_un="${dir_sc_fa}/raw"
dir_sc_fa_pr="${dir_sc_fa}/proc"
fil_sc_fa_un="S288C_reference_sequence_R64-5-1_20240529.fsa.gz"
fil_sc_fa_pr="S288C_R64-5-1_proc.fasta.gz"

# Process raw S. cerevisiae FASTA file.
gzip -cd "${dir_sc_fa_un}/${fil_sc_fa_un}" \
    | gawk -f "${dir_awk}/rename_cerevisiae_fasta_headers.awk" \
    | gzip \
        > "${dir_sc_fa_pr}/${fil_sc_fa_pr}"
```
</details>
<br />

<a id="5-prepare-s-cerevisiae-gff3-file-for-concatenation"></a>
## 5. Prepare *S. cerevisiae* GFF3 file for concatenation
<details>
<summary><i>Text: Prepare </i>S. cerevisiae<i> GFF3 file for concatenation</i></summary>
<br />

This step processes the *S. cerevisiae* GFF3 file to standardize chromosome names and convert systematic gene names to standard names to improve readability. The [AWK](https://en.wikipedia.org/wiki/AWK) scripting removes unnecessary prefixes (e.g., “chr”), renames “mt” to “Mito,” and decodes URL-encoded characters and HTML entities. Additionally, it ensures that gene and ARS names follow standard conventions for increased legibility in downstream analysis and visualization. Until 2026-12-04, this step left the systematic names of snoRNA genes, the telomerase RNA gene, pseudogenes, and blocked reading frames in place, so the concatenated readable GFF3 file deposited in GEO differs from the one made now only in the names of those 86 features. The processed GFF3 file is then compressed and stored for later use in genome concatenation.
</details>
<br />

<details>
<summary><i>Bash code: Prepare </i>S. cerevisiae<i> GFF3 file for concatenation</i></summary>

```bash
# Define directories and file names for raw and processed S. cerevisiae GFF3
# files.
dir_sc_g3="${dir_sc}/gff3"
dir_sc_g3_un="${dir_sc_g3}/raw"
dir_sc_g3_pr="${dir_sc_g3}/proc"
fil_sc_g3_un="saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz"
fil_sc_g3_pr="S288C_R64-5-1_proc.gff3.gz"
fil_sc_g3_re="S288C_R64-5-1_proc_readable.gff3.gz"

# Process raw S. cerevisiae GFF3 file.
gzip -cd "${dir_sc_g3_un}/${fil_sc_g3_un}" \
    | gawk -f "${dir_awk}/standardize_cerevisiae_gff3.awk" \
    | gzip \
        > "${dir_sc_g3_pr}/${fil_sc_g3_pr}"

# Process GFF3 file for readability by modifying gene and ARS names.
gzip -cd "${dir_sc_g3_pr}/${fil_sc_g3_pr}" \
    | gawk -f "${dir_awk}/rename_cerevisiae_gff3_features.awk" \
    | gzip \
        > "${dir_sc_g3_pr}/${fil_sc_g3_re}"
```
</details>
<br />

<a id="6-make-readable-subsets-of-the-s-cerevisiae-gff3-file"></a>
## 6. Make readable subsets of the *S. cerevisiae* GFF3 file
<details>
<summary><i>Text: Make readable subsets of the </i>S. cerevisiae<i> GFF3 file</i></summary>
<br />

This step writes eight subsets of the readable *S. cerevisiae* GFF3 file from section 5, each named for its class, as in `S288C_R64-5-1_proc_readable.genes.gff3.gz`. A smaller annotation track is easier to read in IGV than the full file. Every subset follows one rule: it keeps the header lines and the features whose type (column 3) is in its list, each unchanged and in order.
- `genes`: `gene`.
- `exclude_cds_mrna`: every type except `CDS` and `mRNA`.
- `exclude_cds_mrna_intron_chromosome`: every type except `CDS`, `mRNA`, `intron`, and `chromosome`.
- `trna`: `tRNA_gene` and `tRNA`.
- `ars`: `ARS` and `ARS_consensus_sequence`.
- `centromere_telomere`: `centromere`, `centromere_DNA_Element_I`, `centromere_DNA_Element_II`, `centromere_DNA_Element_III`, `telomere`, `telomeric_repeat`, `X_element`, `X_element_combinatorial_repeat`, and `Y_prime_element`.
- `ncrna`: `ncRNA_gene`, `ncRNA`, `rRNA_gene`, `rRNA`, `snRNA_gene`, `snRNA`, `snoRNA_gene`, `snoRNA`, `telomerase_RNA_gene`, `telomerase_RNA`, `external_transcribed_spacer_region`, and `internal_transcribed_spacer_region`.
- `transposons`: `LTR_retrotransposon`, `long_terminal_repeat`, and `transposable_element_gene`.

No type is in two of the last five lists. The types in none of them are `gene`, `mRNA`, `CDS`, `intron`, `noncoding_exon`, `five_prime_UTR_intron`, `uORF`, `plus_1_translational_frameshift`, `pseudogene`, `blocked_reading_frame`, `intein_encoding_region`, `chromosome`, `region`, `origin_of_replication`, `matrix_attachment_site`, `non_transcribed_region`, `recombination_enhancer`, `mating_type_region`, `silent_mating_type_cassette_array`, `W_region`, `X_region`, `Y_region`, `Z1_region`, and `Z2_region`. Types such as `intron`, `noncoding_exon`, and `CDS` belong to features of several classes, and column 3 alone cannot tell them apart. All 31 `telomeric_repeat` features are in `centromere_telomere`, including the five whose parent in the SGD file is the mRNA of an ORF rather than a telomere.

Once uncompressed, `genes` equals byte for byte the subset made by hand on 2025-03-15. The two `exclude_` subsets differ from theirs only in the names of the 86 features that section 5 has renamed since 2026-12-04.
</details>
<br />

<details>
<summary><i>Bash code: Make readable subsets of the </i>S. cerevisiae<i> GFF3 file</i></summary>

```bash
# Define the path prefix of the subset files, from the readable GFF3 file of
# section 5.
pfx_sub="${dir_sc_g3_pr}/${fil_sc_g3_re%.gff3.gz}"

# Map each class to the types it keeps, as a regular expression of
# alternatives, and to whether it keeps them or every other type.
declare -A map_cls_typ
map_cls_typ[genes]="gene"
map_cls_typ[exclude_cds_mrna]="CDS|mRNA"
map_cls_typ[exclude_cds_mrna_intron_chromosome]="CDS|mRNA|intron|chromosome"
map_cls_typ[trna]="tRNA_gene|tRNA"
map_cls_typ[ars]="ARS|ARS_consensus_sequence"
map_cls_typ[centromere_telomere]="centromere|centromere_DNA_Element_I|"
map_cls_typ[centromere_telomere]+="centromere_DNA_Element_II|"
map_cls_typ[centromere_telomere]+="centromere_DNA_Element_III|telomere|"
map_cls_typ[centromere_telomere]+="telomeric_repeat|X_element|"
map_cls_typ[centromere_telomere]+="X_element_combinatorial_repeat|"
map_cls_typ[centromere_telomere]+="Y_prime_element"
map_cls_typ[ncrna]="ncRNA_gene|ncRNA|rRNA_gene|rRNA|snRNA_gene|snRNA|"
map_cls_typ[ncrna]+="snoRNA_gene|snoRNA|telomerase_RNA_gene|telomerase_RNA|"
map_cls_typ[ncrna]+="external_transcribed_spacer_region|"
map_cls_typ[ncrna]+="internal_transcribed_spacer_region"
map_cls_typ[transposons]="LTR_retrotransposon|long_terminal_repeat|"
map_cls_typ[transposons]+="transposable_element_gene"

# Write each subset: the header lines, and the features whose type is in the
# class's list, or for an 'exclude_' class is not.
for cls in \
    genes \
    exclude_cds_mrna \
    exclude_cds_mrna_intron_chromosome \
    trna \
    ars \
    centromere_telomere \
    ncrna \
    transposons
do
    neg=0
    [[ "${cls}" == exclude_* ]] && neg=1

    gzip -cd "${dir_sc_g3_pr}/${fil_sc_g3_re}" \
        | gawk -F '\t' -v typ="${map_cls_typ[${cls}]}" -v neg="${neg}" \
            '/^#/ || ($3 ~ ("^(" typ ")$")) != neg' \
        | gzip \
            > "${pfx_sub}.${cls}.gff3.gz"
done
```
</details>
<br />

<a id="7-prepare-s-pombe-fasta-file-for-concatenation"></a>
## 7. Prepare *S. pombe* FASTA file for concatenation
<details>
<summary><i>Text: Prepare </i>S. pombe<i> FASTA file for concatenation</i></summary>
<br />

This step standardizes *S. pombe* chromosome names by prefixing them with “SP_” and simplifying longer names. These modifications ensure that *S. pombe* alignments are distinguishable from *S. cerevisiae* alignments after Bowtie 2 alignment&mdash;which is essential for computing spike-in scaling factors.
</details>
<br />

<details>
<summary><i>Bash code: Prepare </i>S. pombe<i> FASTA file for concatenation</i></summary>

```bash
# Define directories and file names for raw and processed S. pombe FASTA files.
dir_sp_fa="${dir_sp}/fasta"
dir_sp_fa_un="${dir_sp_fa}/raw"
dir_sp_fa_pr="${dir_sp_fa}/proc"
fil_sp_fa_un="Schizosaccharomyces_pombe_all_chromosomes.fa.gz"
fil_sp_fa_pr="972h-_2024-11-01_proc.fasta.gz"

# Prepend substring "SP_" to chromosome names and simplify long chromosome/DNA
# names.
gzip -cd "${dir_sp_fa_un}/${fil_sp_fa_un}" \
    | gawk -f "${dir_awk}/rename_pombe_fasta_headers.awk" \
    | gzip \
        > "${dir_sp_fa_pr}/${fil_sp_fa_pr}"
```
</details>
<br />

<a id="8-prepare-s-pombe-gff3-file-for-concatenation"></a>
## 8. Prepare *S. pombe* GFF3 file for concatenation
<details>
<summary><i>Text: Prepare </i>S. pombe<i> GFF3 file for concatenation</i></summary>
<br />

This step processes the *S. pombe* GFF3 file by standardizing chromosome names, prefixing them with “SP_” to distinguish them from *S. cerevisiae* chromosomes, and simplifying chromosome and DNA region names. These modifications ensure consistency with the processed FASTA file and facilitate downstream parsing and annotation.
</details>
<br />

<details>
<summary><i>Bash code: Prepare </i>S. pombe<i> GFF3 file for concatenation</i></summary>

```bash
# Define directories and file names for raw and processed S. pombe GFF3 files.
dir_sp_g3="${dir_sp}/gff3"
dir_sp_g3_un="${dir_sp_g3}/raw"
dir_sp_g3_pr="${dir_sp_g3}/proc"
fil_sp_g3_un="Schizosaccharomyces_pombe_all_chromosomes.gff3.gz"
fil_sp_g3_pr="972h-_2024-11-01_proc.gff3.gz"

# Prepend substring "SP_" to chromosome names and simplify long chromosome/DNA
# names.
gzip -cd "${dir_sp_g3_un}/${fil_sp_g3_un}" \
    | gawk -f "${dir_awk}/rename_pombe_gff3_seqids.awk" \
    | gzip \
        > "${dir_sp_g3_pr}/${fil_sp_g3_pr}"
```
</details>
<br />

<a id="9-concatenate-the-processed-fasta-and-gff3-files"></a>
## 9. Concatenate the processed FASTA and GFF3 files
<details>
<summary><i>Text: Concatenate the processed FASTA and GFF3 files</i></summary>
<br />

This final step concatenates the processed *S. cerevisiae* and *S. pombe* FASTA and GFF3 files into unified files for downstream data processing and analyses. The concatenated FASTA file supports Bowtie 2 index generation, alignment, and IGV visualization, while the combined GFF3 file provides consistent, interpretable genome annotations for IGV.
</details>
<br />

<details>
<summary><i>Bash code: Concatenate the processed FASTA and GFF3 files</i></summary>

```bash
# Define variables for processed input and output FASTA and GFF3 files, and for
# the output directories.
sc="S288C_R64-5-1_proc"
sc_fa="${sc}.fasta.gz"
sc_g3="${sc}.gff3.gz"
sc_re="${sc}_readable.gff3.gz"

sp="972h-_2024-11-01_proc"
sp_fa="${sp}.fasta.gz"
sp_g3="${sp}.gff3.gz"
sp_re="${sp_g3}"

cc="sc_sp_proc"
cc_fa="${cc}.fasta.gz"
cc_g3="${cc}.gff3.gz"
cc_re="${cc}_readable.gff3.gz"

dir_cc_fa_pr="${dir_cc}/fasta/proc"
dir_cc_g3_pr="${dir_cc}/gff3/proc"

# Concatenate processed FASTA files for S. cerevisiae and S. pombe.
cat \
    "${dir_sc_fa_pr}/${sc_fa}" \
    "${dir_sp_fa_pr}/${sp_fa}" \
        > "${dir_cc_fa_pr}/${cc_fa}"

# Create uncompressed version of concatenated FASTA file for use in Bowtie 2
# index generation.
gzip -cd "${dir_cc_fa_pr}/${cc_fa}" \
    > "${dir_cc_fa_pr}/${cc_fa%.gz}"

# Concatenate processed GFF3 files for S. cerevisiae and S. pombe.
cat \
    "${dir_sc_g3_pr}/${sc_g3}" \
    "${dir_sp_g3_pr}/${sp_g3}" \
        > "${dir_cc_g3_pr}/${cc_g3}"

# Concatenate processed, easier-to-read GFF3 files.
cat \
    "${dir_sc_g3_pr}/${sc_re}" \
    "${dir_sp_g3_pr}/${sp_re}" \
        > "${dir_cc_g3_pr}/${cc_re}"
```
</details>
<br />
