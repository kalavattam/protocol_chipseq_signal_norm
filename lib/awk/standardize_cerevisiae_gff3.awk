# -*- coding: utf-8 -*-
#
# Script: standardize_cerevisiae_gff3.awk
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
#   gawk -f standardize_cerevisiae_gff3.awk
#
#   Standardize the SGD S. cerevisiae GFF3 file: drop the '###' line and the
#   FASTA section after it, shorten the chromosome names in column 1, decode
#   the URL-encoded characters and HTML entities of column 9, and write a
#   phase of '0' in column 7 as '.'. Read the uncompressed GFF3 text from
#   stdin.
#
# Returns
# -------
#   Exits 0.
#
# Output
# ------
#   To stdout, every tab-separated line before the first line that starts with
#   '###', with these changes:
#     - column 1 loses a leading 'chr', and a leading 'mt' becomes 'Mito';
#     - in column 9, '%20' becomes a space, '%2C' and '%3B' become ',', '%28'
#       becomes '(', '%29' becomes ')', '&#946' becomes 'beta', '&#8242'
#       becomes ' prime', and any '%' left becomes ' percent';
#     - a column 7 of exactly '0' becomes '.'.
#
# Notes
# -----
#   The substitutions run in the order listed, so '%' is replaced only after
#   the encoded characters that contain it.
#
#   Section 5 of 'notebooks/workflows/download_process_fasta_gff3.md' runs this
#   program on 'saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz'.
#
#   Runtime requirements:
#     - gawk
#
# Examples
# --------
#   1. Standardize the R64-5-1 GFF3 file.
#     '''bash
#     gzip -cd saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz \
#         | gawk -f lib/awk/standardize_cerevisiae_gff3.awk \
#         | gzip \
#             > S288C_R64-5-1_proc.gff3.gz
#     '''


BEGIN {
    # Set in- and output field separators to tabs ("\t").
    FS = "\t"
    OFS = FS
    skip = 0
}


{
    # Skip "###" line and all lines after it.
    if ($0 ~ /^###/) { skip = 1 }
    if (skip == 1) { next }

    # In column 1 ($1), remove "chr" prefix and rename "mt" to "Mito".
    gsub(/^chr/, "", $1)
    gsub(/^mt/, "Mito", $1)

    # Convert URL-encoded characters in $9.
    gsub(/%20/, " ", $9)
    gsub(/%2C/, ",", $9)
    gsub(/%3B/, ",", $9)
    gsub(/%28/, "(", $9)
    gsub(/%29/, ")", $9)

    # Convert HTML entities in $9.
    gsub(/&#946/, "beta", $9)
    gsub(/&#8242/, " prime", $9)

    # Convert literal percent symbol to word "percent".
    gsub(/%/, " percent", $9)

    # In $7, convert "0" to ".".
    if ($7 == "0") { $7 = "." }

    print $0
}
