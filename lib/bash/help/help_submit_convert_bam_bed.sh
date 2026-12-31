#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: help_submit_convert_bam_bed.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.5, GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


# TODO: do we need '--dir_scr' in the examples? Only if using 'sbatch'.
# TODO: '[(--pth_scr_py <file> | --use_awk)]': redundant bracketing?
function help_submit_convert_bam_bed() {
    # The submit owner initializes interpolated defaults before invocation.
    # shellcheck disable=SC2154
    cat >&2 << EOM
Usage
-----
  submit_convert_bam_bed.sh
    [--help]
    [--env_nam <str>] [--dir_scr <dir>] [--threads <int>]
    --csv_fil_in <csv> [--ref_fa <file>]
    [--fil_mask <file>] [--mode_mask <mode>] [--chr_siz <file>]
    [(--pth_scr_py <file> | --use_awk)]
    --dir_out <dir> --dir_eo <dir> [--nam_job <str>]

  Convert BAM or CRAM input files to BED output files.

  This wrapper is intended primarily to generate BED inputs for the following:
    - the original siQ-ChIP implementation by Brad Dickson (https://github.com/BradleyDickson/siQ-ChIP) and
    - the 'protocol' branch of a fork adapted to S. cerevisiae samples (https://github.com/kalavattam/siQ-ChIP/tree/protocol).

  When run inside a Slurm array task, this script processes the single input file selected by 'SLURM_ARRAY_TASK_ID'. Otherwise, it processes all input files serially in the current shell.

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  -en, --env, --env_nam : str
    Conda environment to activate (default: '${env_nam}').

  -ds, --dir_scr : dir
    Directory containing scripts and functions. Passed by the 'execute_*.sh' wrappers, and needed when this script is run from a copy, as 'sbatch <script>' does, rather than from its real path.

  -t, --thr, --threads : int
    Number of threads to use per task (default: ${threads}).

  -ci, --csv_fil_in : list of file
    Comma-separated list of input file paths for BAM or CRAM files.

  -rf, --ref_fa : file
    Reference FASTA file. Required when any input file is CRAM; otherwise, ignored with a warning.

  -fm, --fil_mask : file
    BED file of regions to exclude. '--mode_mask' says how fragments lose them. Refused with '--use_awk', which does not apply a mask.

    Coordinates are 0-based and half-open, in the first three tab-separated columns; later columns are not read. Each row must name a chromosome of the BAM or CRAM file, or one that '--chr_siz' names, and must end within it. Otherwise, the file is refused before anything is written.

    The BED output then starts with the line '# mask sha256=<digest> mode=<mode>' and has one row per piece, not per fragment; column 4 of each row is the length of the whole fragment. A program that counts rows, or takes every line as a row, needs a file made without a mask. Two by-products go beside the output; see 'compute_signal --help'. A mask without rows is no mask.

  -mm, --mode_mask : {'clip'}
    How '--fil_mask' excludes its regions (default: 'clip'). Refused without '--fil_mask'.

    The only mode, 'clip', cuts each fragment to the pieces outside the regions. A fragment wholly inside the regions is removed.

  -cs, --chr_siz : file
    Chromosome sizes file, for a '--fil_mask' that names the chromosomes of more than one species. Without '--fil_mask', it is ignored with a warning.

    Column 1 is the name of a chromosome and column 2 its length, with whitespace between them; later columns are not read, so a '.fai' file works as it is. A mask row on a chromosome that only this file names must end within the length given here, and is then skipped.

    For BAM and CRAM input, the header decides which chromosomes a run has and how long they are. '--chr_siz' only checks: it never adds a chromosome, and never changes a track, a count, or a factor.

  -pp, --pth_scr_py : file
    Custom Python converter script run with 'python' (default: the installed 'compute_signal' command). Mutually exclusive with '--use_awk'.

  -awk, --use_awk : flag
    Run AWK processing code rather than the Python script. Mutually exclusive with explicit '--pth_scr_py'. Do not use with single-end data.

  -do, --dir_out : dir
    Output directory for BED files.

  -deo, --dir_eo : dir
    Directory for stderr and stdout log files.

  -nj, --nam_job : str
    Job name (default: '${nam_job}').

Notes
-----
  Runtime requirements:
    - A compatible Conda environment providing the listed tools
    - awk (when '--use_awk' is specified)
    - bash >= 4.4
    - conda (when the requested environment is not active)
    - gzip
    - python >= 3.11 (when '--use_awk' is not specified)
    - Reference FASTA and required index (when processing CRAM)
    - samtools
    - sort (when '--use_awk' is specified)

  - The AWK and Python branches are not equivalent:
    + The AWK branch assumes QNAME-sorted paired-end records in adjacent pairs and writes paired-fragment intervals.
    + The Python branch uses 'compute_signal', which does not require QNAME sorting, handles single-end data, and emits fragments according to its own 'parse_bam()' policy.
  - Python conversion is the default. Use '--pth_scr_py' only to supply a custom converter, or use '--use_awk' to select the AWK branch.
  - The Python converter is called with '--fil_in', '--fil_out', and '--threads', with '--ref_fa' for CRAM input, and with '--fil_mask', '--mode_mask', and '--chr_siz' under a mask; a custom '--pth_scr_py' must accept them.
  - CRAM inputs require '--ref_fa' in both AWK and Python branches.
  - This is a submit-wrapper script: it supports serial/local iteration and Slurm-array task execution, but it does not submit Slurm jobs itself.

Examples
--------
  1. Convert coordinate-sorted BAM and CRAM files with the Python converter.
    '''bash
    bash "\${dir_scr}/submit_convert_bam_bed.sh" \\
        --env_nam "env_protocol" \\
        --dir_scr "\${dir_scr}" \\
        --threads 4 \\
        --csv_fil_in "\${dir_aln}/sample.bam,\${dir_aln}/sample.cram" \\
        --ref_fa "\${dir_ref}/genome.fa" \\
        --dir_out "\${dir_bed}" \\
        --dir_eo "\${dir_eo}" \\
        --nam_job "convert_python"
    '''

  2. Convert a queryname-sorted paired-end BAM with the AWK branch.
    '''bash
    bash "\${dir_scr}/submit_convert_bam_bed.sh" \\
        --env_nam "env_protocol" \\
        --dir_scr "\${dir_scr}" \\
        --threads 4 \\
        --csv_fil_in "\${dir_aln}/sample.qnam.bam" \\
        --use_awk \\
        --dir_out "\${dir_bed}" \\
        --dir_eo "\${dir_eo}" \\
        --nam_job "convert_awk"
    '''
EOM
}
