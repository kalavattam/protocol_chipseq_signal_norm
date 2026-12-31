#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: help_submit_calculate_scaling_factor.sh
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


# TODO: add more direct-submit examples for siQ-ChIP and spike-in modes.
# TODO: do we need '--dir_scr' in the examples? Only if using 'sbatch'.
function help_submit_calculate_scaling_factor() {
    # The submit owner initializes interpolated defaults before invocation.
    # shellcheck disable=SC2154
    cat >&2 << EOM
Usage
-----
  submit_calculate_scaling_factor.sh
    [--help]
    [--env_nam <str>] [--dir_scr <dir>] [--threads <int>]
    [--mode <mode>] [--method <method>]
    [--aln_typ <layout>] [--ref_fa <file>]
    [--fil_mask <file>] [--mode_mask <mode>] [--chr_siz <file>]
    --csv_mip <csv> --csv_min <csv> [--csv_sip <csv>] [--csv_sin <csv>]
    --fil_out <file> [--idx_out <int>]
    [--tbl_met <file>] [--cfg_met <file>] [--eqn <equation>]
    [--len_def <int>] [--csv_len_mip <csv>] [--csv_len_min <csv>] [--csv_dep_mip <csv>] [--csv_dep_min <csv>] [--csv_dep_sip <csv>] [--csv_dep_sin <csv>]
    [--dp <int>] --dir_eo <dir> [--nam_job <str>]


  Compute one per-sample siQ-ChIP or spike-in scaling-factor row from comma-separated BAM/CRAM lists and write it to a deterministic part file.

Parameters
----------
  -h, --help : flag
    Print this help message and exit.

  -en, --env, --env_nam : str
    Conda environment to activate (default: '${env_nam}').

  -ds, --dir_scr : dir
    Directory containing scripts and functions. Passed by the 'execute_*.sh' wrappers, and needed when this script is run from a copy, as 'sbatch <script>' does, rather than from its real path.

  -t, --thr, --threads : int
    Number of threads to use for alignment-processing steps (default: ${threads}).

    Ignored with a warning when every count is supplied (all four '--csv_dep_*' lists with '--mode spike'; both '--csv_dep_*' and both '--csv_len_*' lists with '--mode siq'), since no file is read.

  -md, --mode : {'siq', 'spike'}
    Scaling-factor mode to run: 'siq' or 'spike' (default: '${mode}').

    Used with '--mode spike': '--method', '--csv_sip', '--csv_sin', '--csv_dep_sip', and '--csv_dep_sin', which are refused with '--mode siq'.

    Used with '--mode siq': '--tbl_met', '--cfg_met', '--eqn', '--len_def', '--csv_len_mip', and '--csv_len_min', which are refused with '--mode spike'.

  -me, --method : {'fractional', 'main_per_spike', 'chiprx_alpha_ratio', 'chiprx_alpha_ip', 'chiprx_alpha_in', 'rxinput_alpha'}
    Spike-in scaling method to compute when '--mode spike' is active (default: 'chiprx_alpha_ratio'); refused with '--mode siq'.

    All four alignment files are counted and the counts are reported in the output table, including counts the method does not use.

  -at, --aln_typ, --align_typ : {'pe', 'se', 'auto'}
    Alignment layout type for input alignment files: 'pe', 'se', or 'auto' (default: '${aln_typ}').

    Ignored with a warning when every count is supplied (all four '--csv_dep_*' lists with '--mode spike'; both '--csv_dep_*' and both '--csv_len_*' lists with '--mode siq'), since no file is read.

  -rf, --ref_fa : file
    Reference FASTA required when any input alignment file is CRAM, unless every count is supplied (all four '--csv_dep_*' lists with '--mode spike'; both '--csv_dep_*' and both '--csv_len_*' lists with '--mode siq'), which reads no file; otherwise, ignored with a warning.

  -fm, --fil_mask : file
    BED file of regions to exclude from every count. '--mode_mask' says how fragments lose them.

    Coordinates are 0-based and half-open, in the first three tab-separated columns; later columns are not read. Each row must name a chromosome of every alignment file, or one that '--chr_siz' names, and must end within it. Otherwise, a job is refused before it counts anything.

    Every count then comes from the alignment files, as does a mean fragment length that is not given, so the four '--csv_dep_*' lists and depths in the metadata table are refused. A cut fragment counts once and with its whole length.

    Each row of the table then ends in two more columns, 'mask_sha256' and 'mode'. With '--mode siq', the two library-volume columns before them are always there, with 'NA' for a missing value. A mask without rows is no mask, and leaves the table as it is without one.

  -mm, --mode_mask : {'clip'}
    How '--fil_mask' excludes its regions (default: 'clip'). Refused without '--fil_mask'.

    The only mode, 'clip', cuts each fragment to the pieces outside the regions. A fragment wholly inside the regions is not counted.

  -cs, --chr_siz : file
    Chromosome sizes file, for a '--fil_mask' that names chromosomes which an alignment file of the run does not have. Without '--fil_mask', it is ignored with a warning.

    With '--mode spike', a mask needs it, since the main and the spike-in files hold different chromosomes.

    Column 1 is the name of a chromosome and column 2 its length, with whitespace between them; later columns are not read, so a '.fai' file works as it is.

    For each alignment file, a mask row on one of its chromosomes is used. A row on a chromosome that only this file names must end within the length given here, and is then skipped. A row on any other chromosome is refused. A job is also refused if this file and the header give one chromosome different lengths.

    For BAM and CRAM input, the header decides which chromosomes a run has and how long they are. '--chr_siz' only checks: it never adds a chromosome, and never changes a track, a count, or a factor.

  -cmip, --csv_mip : list of file
    Comma-separated list of main IP alignment files (BAM or CRAM).

  -cmin, --csv_min : list of file
    Comma-separated list of main input alignment files (BAM or CRAM).

  -csip, --csv_sip : list of file
    Comma-separated list of spike-in IP alignment files (BAM or CRAM; '--mode spike').

    Required with '--mode spike'; refused otherwise.

  -csin, --csv_sin : list of file
    Comma-separated list of spike-in input alignment files (BAM or CRAM; '--mode spike').

    Required with '--mode spike'; refused otherwise.

  -fo, --fil_out : file
    Output file path. Base output TSV path used to derive '<fil_out>.part.<idx>'.

  -io, --idx_out : int
    Optional output-part index override for execute-layer local dispatch.

  -tb, --tbl_met : file
    siQ-ChIP metadata table.

    Required with '--mode siq'; refused otherwise.

  -cm, --cfg_met : file
    YAML configuration file for metadata parsing.

    Required with '--mode siq'; refused otherwise.

  -eq, --eqn : {'5', '5nd', '6', '6nd'}
    siQ-ChIP alpha equation to compute when '--mode siq' is active: '5', '5nd', '6', or '6nd' (default: '${eqn}').

    Refused with '--mode spike'.

  -ld, --len_def : int
    Default fragment length for single-end libraries when no per-sample override is provided.

    Used with '--mode siq'; refused otherwise.

    Ignored with a warning with '--aln_typ pe' or when both '--csv_len_mip' and '--csv_len_min' are given.

  -clmp, --csv_len_mip : list of int
    Fragment length value(s) for main IP alignment files.

    Used with '--mode siq'; refused otherwise.

  -clmn, --csv_len_min : list of int
    Fragment length value(s) for main input alignment files.

    Used with '--mode siq'; refused otherwise.

  -cdmp, --csv_dep_mip : list of int
    Sequencing/alignment depth value(s) for main IP alignment files.

    Refused with '--fil_mask'.

  -cdmn, --csv_dep_min : list of int
    Sequencing/alignment depth value(s) for main input alignment files; here 'min' abbreviates main input.

    Refused with '--fil_mask'.

  -cdsp, --csv_dep_sip : list of int
    Sequencing/alignment depth value(s) for spike-in IP alignment files.

    Used with '--mode spike'; refused otherwise.

    Refused with '--fil_mask'.

  -cdsn, --csv_dep_sin : list of int
    Sequencing/alignment depth value(s) for spike-in input alignment files.

    Used with '--mode spike'; refused otherwise.

    Refused with '--fil_mask'.

  -dp, --dp : int
    Number of significant digits kept in each written value; unset, or 17 or more, writes each value in full (the shortest digits that read back exactly).

  -deo, --dir_eo : dir
    Directory for stderr and stdout log files.

  -nj, --nam_job : str
    Job-name prefix (default depends on resolved mode/method).

Notes
-----
  Runtime requirements:
    - A compatible Conda environment providing the listed tools
    - bash >= 4.4
    - bc
    - conda (when the requested environment is not active)
    - gawk
    - python >= 3.11
    - Reference FASTA and required index (when processing CRAM)
    - samtools

  - Input alignment paths supplied to this wrapper should not contain spaces, commas, or semicolons.
  - This wrapper expects coordinate-sorted BAM or CRAM files.
  - A fragment is an aligned single-end read, or a proper pair with a length above 0. Duplicates are counted; secondary, supplementary, and QC-fail records are not. A pair whose forward read starts exactly where its reverse read ends has a length of 0 and is not counted, although BWA-MEM and bwa-mem2 can call it proper ('docs/design/fragment_counting.md').
  - CRAM inputs require '--ref_fa'.
  - With '--mode siq' and '--fil_mask', a fragment length from the metadata table, '--csv_len_mip', '--csv_len_min', or '--len_def' is used as it is, and so are the masses and volumes. They describe all the DNA, masked regions included, and each job says so in its log when it uses such a length.
  - Optional override vectors may be omitted, may contain a single broadcast value, or may contain one value per sample.
  - For '--mode siq' with SE data, '--len_def' or both '--csv_len_mip' and '--csv_len_min' must be supplied.
  - This worker writes one '<fil_out>.part.<idx>' row. The execute-layer wrapper combines successful part files into the final TSV.
  - '--idx_out' is an internal execute-layer coordination option. Omit it for direct multi-sample submit calls and Slurm array tasks.
  - Compute downstream denominator floors separately with 'compute_input_floor'.
  - To run in "debug mode", set hardcoded variable 'debug=true'                   [debug=${debug:-UNSET}]
  - To run in "parse-only mode", set hardcoded variable 'p_only=true'             [p_only=${p_only:-UNSET}]
  - To run in "parse-and-check-only mode", set hardcoded variable 'pc_only=true'  [pc_only=${pc_only:-UNSET}]

Examples
--------
  1. Compute a spike-in ChIP-Rx alpha ratio from paired-end BAM files.
    '''bash
    bash \${HOME}/repos/protocol_chipseq_signal_norm/bin/submit_calculate_scaling_factor.sh \\
        --dir_scr \${HOME}/repos/protocol_chipseq_signal_norm/scripts \\
        --env_nam env_protocol \\
        --threads 4 \\
        --mode spike \\
        --method chiprx_alpha_ratio \\
        --csv_mip \${HOME}/repos/protocol_chipseq_signal_norm/data/processed/align_reads/bowtie2_global_flag-2_mapq-1/sc/IP_WT_Q_Hmo1_7751.sc.bam \\
        --csv_min \${HOME}/repos/protocol_chipseq_signal_norm/data/processed/align_reads/bowtie2_global_flag-2_mapq-1/sc/in_WT_Q_Hmo1_7751.sc.bam \\
        --csv_sip \${HOME}/repos/protocol_chipseq_signal_norm/data/processed/align_reads/bowtie2_global_flag-2_mapq-1/sp/IP_WT_Q_Hmo1_7751.sp.bam \\
        --csv_sin \${HOME}/repos/protocol_chipseq_signal_norm/data/processed/align_reads/bowtie2_global_flag-2_mapq-1/sp/in_WT_Q_Hmo1_7751.sp.bam \\
        --fil_out \${HOME}/repos/protocol_chipseq_signal_norm/data/processed/compute_signal/bowtie2_global_flag-2_mapq-1/tables/test_spike.tsv \\
        --dp 24 \\
        --dir_eo \${HOME}/repos/protocol_chipseq_signal_norm/data/processed/compute_signal/bowtie2_global_flag-2_mapq-1/tables/logs \\
        --nam_job calc_sf_spike
    '''

  2. Compute an Equation 5 siQ-ChIP scaling factor from paired-end BAM files.
    '''bash
    bash \${HOME}/repos/protocol_chipseq_signal_norm/bin/submit_calculate_scaling_factor.sh \\
        --dir_scr \${HOME}/repos/protocol_chipseq_signal_norm/scripts \\
        --env_nam env_protocol \\
        --threads 4 \\
        --mode siq \\
        --aln_typ pe \\
        --csv_mip \${HOME}/project/alignments/IP_sample.sc.bam \\
        --csv_min \${HOME}/project/alignments/in_sample.sc.bam \\
        --fil_out \${HOME}/project/tables/siq_scaling.tsv \\
        --tbl_met \${HOME}/project/metadata/measurements.tsv \\
        --cfg_met \${HOME}/repos/protocol_chipseq_signal_norm/data/raw/docs/parse_metadata_siqchip.yml \\
        --eqn 5 \\
        --dir_eo \${HOME}/project/tables/logs \\
        --nam_job calc_sf_siq
    '''

EOM
}
