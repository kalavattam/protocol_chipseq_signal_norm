# -*- coding: utf-8 -*-
#
# Script: rename_pombe_fasta_headers.awk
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
#   gawk -f rename_pombe_fasta_headers.awk
#
#   Prefix each chromosome name of the PomBase S. pombe FASTA file with 'SP_',
#   shortening the longer names, so that S. pombe alignments can be told from
#   S. cerevisiae alignments. Read the uncompressed FASTA text from stdin.
#
# Returns
# -------
#   Exits 0.
#
# Output
# ------
#   To stdout, every line in input order. A header whose first word, followed
#   by a space, is one of these names becomes the new name alone:
#     - 'chr_II_telomeric_gap' becomes '>SP_II_TG';
#     - 'I', 'II', and 'III' become '>SP_I', '>SP_II', and '>SP_III';
#     - 'mating_type_region' becomes '>SP_MTR';
#     - 'mitochondrial' becomes '>SP_Mito'.
#
# Notes
# -----
#   Section 7 of 'notebooks/workflows/download_process_fasta_gff3.md' runs this
#   program on 'Schizosaccharomyces_pombe_all_chromosomes.fa.gz'.
#
#   Runtime requirements:
#     - gawk
#
# Examples
# --------
#   1. Rename the headers of the PomBase 2024-11-01 FASTA file.
#     '''bash
#     gzip -cd Schizosaccharomyces_pombe_all_chromosomes.fa.gz \
#         | gawk -f lib/awk/rename_pombe_fasta_headers.awk \
#         | gzip \
#             > 972h-_2024-11-01_proc.fasta.gz
#     '''


# Each rule replaces the whole header, so a renamed header has no space and no
# later rule matches it.
/^>/ {
    sub(/^>chr_II_telomeric_gap .*$/, ">SP_II_TG")
    sub(/^>I .*$/, ">SP_I")
    sub(/^>II .*$/, ">SP_II")
    sub(/^>III .*$/, ">SP_III")
    sub(/^>mating_type_region .*$/, ">SP_MTR")
    sub(/^>mitochondrial .*$/, ">SP_Mito")
}


{ print }
