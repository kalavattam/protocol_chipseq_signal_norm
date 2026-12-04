# -*- coding: utf-8 -*-
#
# Script: rename_cerevisiae_gff3_features.awk
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in development and documentation,
# with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


# Usage
# -----
#   gawk -f rename_cerevisiae_gff3_features.awk
#
#   Give gene and ARS features of a standardized S. cerevisiae GFF3 file their
#   standard names, for legibility in a genome browser. Read the uncompressed
#   GFF3 text from stdin.
#
# Returns
# -------
#   Exits 0.
#
# Output
# ------
#   To stdout, every line in input order. In column 9, the value of 'Name='
#   becomes the value of 'gene=' for a feature of type 'gene', 'ncRNA_gene',
#   'rRNA_gene', 'snRNA_gene', or 'tRNA_gene', and the value of 'Alias=' for
#   a feature of type 'ARS', when that attribute is present. Lines that start
#   with '#' are unchanged.
#
# Notes
# -----
#   Features of type 'blocked_reading_frame', 'pseudogene', 'snoRNA_gene', and
#   'telomerase_RNA_gene' keep their systematic names, as in the processed
#   files made so far.
#
#   Section 5 of 'notebooks/workflows/download_process_fasta_gff3.md' runs this
#   program on the output of 'standardize_cerevisiae_gff3.awk'.
#
#   Runtime requirements:
#     - gawk
#
# Examples
# --------
#   1. Write the readable version of the processed R64-5-1 GFF3 file.
#     '''bash
#     gzip -cd S288C_R64-5-1_proc.gff3.gz \
#         | gawk -f lib/awk/rename_cerevisiae_gff3_features.awk \
#         | gzip \
#             > S288C_R64-5-1_proc_readable.gff3.gz
#     '''


BEGIN {
    FS = "\t"
    OFS = "\t"
}


# Skip lines starting with a hash, as these are headers or comments.
$1 ~ /^#/ { print; next }


# Process lines where column 3 ($3) matches gene-related features.
$3 ~ /^(gene|ncRNA_gene|rRNA_gene|snRNA_gene|tRNA_gene)$/ {
    # If a "gene=" field exists in $9, extract the gene name.
    if (match($9, /gene=[^;]+/)) {
        nam_gen = substr($9, RSTART + 5, RLENGTH - 5)

        # Replace the "Name=" field in $9 with the extracted gene name.
        sub(/Name=[^;]+/, "Name=" nam_gen, $9)
    }
}


# Process lines where $3 is "ARS".
$3 == "ARS" {
    # If an "Alias=" field exists in $9, extract the alias name.
    if (match($9, /Alias=[^;]+/)) {
        nam_als = substr($9, RSTART + 6, RLENGTH - 6)

        # Replace the "Name=" field in $9 with the extracted alias name.
        sub(/Name=[^;]+/, "Name=" nam_als, $9)
    }
}


# Print all lines; modified lines are printed after processing.
{ print }
