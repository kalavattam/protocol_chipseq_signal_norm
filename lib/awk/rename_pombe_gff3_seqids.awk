# -*- coding: utf-8 -*-
#
# Script: rename_pombe_gff3_seqids.awk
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
#   gawk -f rename_pombe_gff3_seqids.awk
#
#   Prefix the chromosome names that begin the lines of the PomBase S. pombe
#   GFF3 file with 'SP_', shortening the longer names, to match the processed
#   S. pombe FASTA file. Read the uncompressed GFF3 text from stdin.
#
# Returns
# -------
#   Exits 0.
#
# Output
# ------
#   To stdout, every line in input order, with its leading text renamed:
#     - 'chr_II_telomeric_gap' becomes 'SP_II_TG';
#     - a leading 'I' becomes 'SP_I', so 'II' and 'III' become 'SP_II' and
#       'SP_III';
#     - 'mating_type_region' becomes 'SP_MTR';
#     - 'mitochondrial' becomes 'SP_Mito'.
#
# Notes
# -----
#   The rules run in order, each on the line as the rules before it left it.
#   The '^I' rule renames every line that begins with 'I', so the '^II' and
#   '^III' rules after it never match, and a renamed line begins with 'SP_',
#   which no later rule matches.
#
#   Section 7 of 'notebooks/workflows/download_process_fasta_gff3.md' runs this
#   program on 'Schizosaccharomyces_pombe_all_chromosomes.gff3.gz'.
#
#   Runtime requirements:
#     - gawk
#
# Examples
# --------
#   1. Rename the chromosomes of the PomBase 2024-11-01 GFF3 file.
#     '''bash
#     gzip -cd Schizosaccharomyces_pombe_all_chromosomes.gff3.gz \
#         | gawk -f lib/awk/rename_pombe_gff3_seqids.awk \
#         | gzip \
#             > 972h-_2024-11-01_proc.gff3.gz
#     '''


{
    sub(/^chr_II_telomeric_gap/, "SP_II_TG")
    sub(/^I/, "SP_I")
    sub(/^II/, "SP_II")
    sub(/^III/, "SP_III")
    sub(/^mating_type_region/, "SP_MTR")
    sub(/^mitochondrial/, "SP_Mito")
    print
}
