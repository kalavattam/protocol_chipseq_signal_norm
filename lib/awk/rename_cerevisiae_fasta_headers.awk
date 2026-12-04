# -*- coding: utf-8 -*-
#
# Script: rename_cerevisiae_fasta_headers.awk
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
#   gawk -f rename_cerevisiae_fasta_headers.awk
#
#   Shorten each header of the SGD S. cerevisiae reference FASTA file to its
#   chromosome name, writing '>Mito' for the mitochondrial chromosome. Read the
#   uncompressed FASTA text from stdin.
#
# Returns
# -------
#   Exits 0.
#
# Output
# ------
#   To stdout, each header as '>' and the value of its 'chromosome=' tag, up to
#   the closing ']', or as '>Mito' when the text after its first 'chromosome='
#   or 'location=' tag holds 'mitochondrion', and every other line unchanged.
#
# Notes
# -----
#   Section 4 of 'notebooks/workflows/download_process_fasta_gff3.md' runs this
#   program on 'S288C_reference_sequence_R64-5-1_20240529.fsa.gz'.
#
#   Runtime requirements:
#     - gawk
#
# Examples
# --------
#   1. Rename the headers of the R64-5-1 reference FASTA file.
#     '''bash
#     gzip -cd S288C_reference_sequence_R64-5-1_20240529.fsa.gz \
#         | gawk -f lib/awk/rename_cerevisiae_fasta_headers.awk \
#         | gzip \
#             > S288C_R64-5-1_proc.fasta.gz
#     '''


BEGIN {
    # Split each line on either tag, so that '$2' holds the text after it.
    FS = "chromosome=|location="
}


{
    if ($0 ~ /^>/) {
        if ($2 ~ /mitochondrion/) {
            print ">Mito"
        } else {
            # Keep the chromosome name, the text before the tag's ']'.
            split($2, arr_nam, "]")
            print ">" arr_nam[1]
        }
    } else {
        # Print sequence lines as they are.
        print $0
    }
}
