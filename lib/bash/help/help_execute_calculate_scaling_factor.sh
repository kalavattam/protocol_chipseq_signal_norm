#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: help_execute_calculate_scaling_factor.sh
#
# Copyright 2024-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-4- and GPT-5-series models; most recent:
#   GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


# TODO: add examples that use optional arguments, including value overrides.
# TODO: '[--eqn <equation>]' or '[--eqn <spec>]'?
# shellcheck disable=SC2154
function help_execute_calculate_scaling_factor() {
    cat >&2 << EOM
Usage
-----
  execute_calculate_scaling_factor.sh
    [--help] [--verbose] [--dry_run]
    [--env_nam <str>] [--threads <int>]
    [--mode <mode>] [--method <method>]
    [--aln_typ <layout>] [--ref_fa <file>]
    [--fil_mask <file>] [--mode_mask <mode>] [--chr_siz <file>]
    --csv_mip <csv> --csv_min <csv> [--csv_sip <csv>] [--csv_sin <csv>]
    --fil_out <file> [--force] [--no_parts] [--no_header]
    [--tbl_met <file>] [--cfg_met <file>] [--eqn <equation>]
    [--len_def <int>] [--csv_len_mip <csv>] [--csv_len_min <csv>] [--csv_dep_mip <csv>] [--csv_dep_min <csv>] [--csv_dep_sip <csv>] [--csv_dep_sin <csv>]
    [--dp <int>]
    [--dir_eo <dir>] [--nam_job <str>]
    [--max_job <int>] [--slurm] [--time <time>]

  Coordinate the calculation of siQ-ChIP or spike-in scaling factors for ChIP-seq data for one or more samples in a cohort†.

  In 'siq' mode, the script uses main-organism IP and input alignment files, together with a metadata table and YAML configuration file, to calculate siQ-ChIP alpha scaling factors via the downstream 'submit_calculate_scaling_factor.sh' wrapper and the Python helper scripts 'calculate_scaling_factor_siqchip.py' and 'parse_metadata_siqchip.py'. This workflow uses 'parse_metadata_siqchip.yml', which must be configured appropriately if input filenames do not follow the filename conventions described in the Tsukiyama Lab Bio-protocol manuscript (PMID: 40364978).

  In 'spike' mode, the script uses main-organism and spike-in-organism IP and input alignment files to calculate spike-in scaling factors via the downstream 'submit_calculate_scaling_factor.sh' wrapper and the associated Python/helper-script workflow, including 'calculate_scaling_factor_spike.py' and supporting Shell/Python utilities for obtaining fragment-length and alignment-depth values when needed.

  Jobs may be run through Slurm, GNU Parallel, or serial execution, depending on user arguments and the resolved number of jobs. After successful worker completion, the script combines deterministic per-sample part files into the requested final TSV, then writes the mode-specific header (unless '--no_header' is supplied).

Parameters
----------
  -h, --help : flag
    Display this help message and exit.

  -v, --verbose : flag
    Run script in verbose mode.

  -dr, --dry_run : flag
    Run script in dry-run mode. Print commands that would be executed without running them.

  -en, --env, --env_nam : str
    Conda environment to activate (default: '${env_nam}').

  -t, --thr, --threads : int
    Number of threads to use (default: ${threads}).

    Ignored with a warning in a serial local run ('--max_job 1' without '--slurm') when every count is supplied (all four '--csv_dep_*' lists with '--mode spike'; both '--csv_dep_*' and both '--csv_len_*' lists with '--mode siq'), since no file is read.

  -md, --mode : {'siq', 'spike'}
    Scaling-factor mode to run: 'siq' or 'spike' (default: '${mode}').

    Used with '--mode spike': '--method', '--csv_sip', '--csv_sin', '--csv_dep_sip', and '--csv_dep_sin', which are refused with '--mode siq'.

    Used with '--mode siq': '--tbl_met', '--cfg_met', '--eqn', '--len_def', '--csv_len_mip', and '--csv_len_min', which are refused with '--mode spike'.

  -me, --method : {'fractional', 'main_per_spike', 'chiprx_alpha_ratio', 'chiprx_alpha_ip', 'chiprx_alpha_in', 'rxinput_alpha'}
    Spike-in scaling method to compute when '--mode spike' is active (default: 'chiprx_alpha_ratio'); refused with '--mode siq'.

    List of accepted canonical method names (first), aliases (subsequent), and calculations:
      - fractional | bioprotocol | bio_protocol
        (N_s^{in} / T^{in}) / (N_s^{IP} / T^{IP})
      - main_per_spike | main_spike_ratio | mps
        (N_m^{IP} / N_s^{IP}) / (N_m^{in} / N_s^{in})
      - chiprx_alpha_ratio | alpha_chiprx_ratio | chiprx_ratio
        N_s^{in} / N_s^{IP}
      - chiprx_alpha_ip | alpha_chiprx_ip | chiprx_ip
        10^6 / N_s^{IP}
      - chiprx_alpha_in | alpha_chiprx_in | chiprx_in
        10^6 / N_s^{in}
      - rxinput_alpha | alpha_rxinput | rxi_alpha | alpha_rxi | rxinput | rxi
        (10^6 * N_s^{in}) / (N_s^{IP} * T^{in})

      where, for a matched IP-input pair (superscript: sample; subscript: genome):

        | terms              | description                                             |
        | :---               | :---                                                    |
        | N_m^{IP}, N_m^{in} | processed fragments‡ assigned to the main genome        |
        | N_s^{IP}, N_s^{in} | processed fragments‡ assigned to the spike-in genome    |
        | T^{IP}, T^{in}     | total processed fragments‡ (main plus spike-in genomes) |

    Supported aliases are normalized internally.

    All four alignment files are counted and the counts are reported in the output table, including counts the method does not use.

  -at, --align_typ, --aln_typ : {'pe', 'paired', 'se', 'single', 'auto'}
    Alignment layout type for input alignment files: 'pe', 'paired', 'se', 'single', or 'auto' (default: '${aln_typ}').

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
    Comma-separated list of main IP alignment files.

  -cmin, --csv_min : list of file
    Comma-separated list of main input alignment files.

  -csip, --csv_sip : list of file
    Comma-separated list of spike-in IP alignment files.

    Required if '--mode spike'; refused otherwise.

  -csin, --csv_sin : list of file
    Comma-separated list of spike-in input alignment files.

    Required if '--mode spike'; refused otherwise.

  -fo, --fil_out : file
    Output file path. Tab-delimited output file to which scaling factors and related values are written.

  -f, --force : flag
    Replace an existing final TSV after successful part-file assembly.

  -np, --no_parts : flag
    Remove per-sample part files after successful final-table assembly.

  -nh, --no_header : flag
    Leave the final TSV data-only instead of prepending the mode-specific header.

  -tb, --tbl_met : file
    siQ-ChIP metadata table.

    Required if '--mode siq'; refused otherwise.

  -cm, --cfg_met : file
    YAML configuration file for metadata parsing.

    Required if '--mode siq'; refused otherwise.

  -eq, --eqn : {'5', '5nd', '6', '6nd'}
    siQ-ChIP alpha equation to compute when '--mode siq' is active: '5', '5nd', '6', or '6nd' (default: '${eqn}'); refused with '--mode spike'.

    For descriptions of these equations, see Dickson et al., Sci Rep 2023 (PMID: 37160995). '5' corresponds to Equation 5 in the paper, and '6' corresponds to Equation 6.

    The 'nd' suffix denotes versions of those equations without depth terms (i.e., 'no depth'), meaning forms that omit terms containing \hat{R} and/or \hat{R}_\mathrm{in}. Use the 'nd' versions when applying them to ratios of normalized coverage ('norm'), and use non-'nd' versions when applying them to ratios of fragment length-adjusted signal ('frag').

  -ld, --len_def : int
    Default fragment length for single-end libraries when a per-file fragment length is not otherwise available.

    Used with '--mode siq'; refused otherwise.

    Ignored with a warning with '--aln_typ pe' or when both '--csv_len_mip' and '--csv_len_min' are given.

  -clmp, --csv_len_mip : list of number
    Fragment length value(s) for main IP alignment files.

    May be a comma-separated list aligned to samples or a single broadcast value.

    Used with '--mode siq'; refused otherwise.

  -clmn, --csv_len_min : list of number
    Fragment length value(s) for main input alignment files.

    May be a comma-separated list aligned to samples or a single broadcast value.

    Used with '--mode siq'; refused otherwise.

  -cdmp, --csv_dep_mip : list of int
    Sequencing/alignment depth value(s) for main IP alignment files.

    May be a comma-separated list aligned to samples or a single broadcast value.

    Refused with '--fil_mask'.

  -cdmn, --csv_dep_min : list of int
    Override sequencing/alignment depth value(s) for main-organism input files; here 'min' abbreviates main input.

    May be a comma-separated list aligned to samples or a single broadcast value.

    Refused with '--fil_mask'.

  -cdsp, --csv_dep_sip : list of int
    Sequencing/alignment depth value(s) for spike-in IP alignment files.

    May be a comma-separated list aligned to samples or a single broadcast value. Used with '--mode spike'; refused otherwise.

    Refused with '--fil_mask'.

  -cdsn, --csv_dep_sin : list of int
    Sequencing/alignment depth value(s) for spike-in input alignment files.

    May be a comma-separated list aligned to samples or a single broadcast value. Used with '--mode spike'; refused otherwise.

    Refused with '--fil_mask'.

  -dp, --dp : int
    Number of significant digits kept in each written value; unset, or 17 or more, writes each value in full (the shortest digits that read back exactly).

  -deo, --dir_eo : dir
    Directory for stderr and stdout log files written for local GNU Parallel or serial execution (default: '\$(dirname "\${fil_out}")/logs').

  -nj, --nam_job : str
    Job name prefix. If omitted, a mode-specific default is constructed:
      - 'calc_sf_siq_\${eqn}' for 'siq' mode.
      - 'calc_sf_spike_\${method}' for 'spike' mode.

  -mj, --max_job : int
    Maximum number of jobs to run concurrently (default: ${max_job}).

  -sl, --slurm : flag
    Submit jobs to the Slurm scheduler.

  -tm, --time : time
    Slurm wall-clock time in 'h:mm:ss' format (default: '${time}'); used only if '--slurm' is active, ignored with a warning otherwise.

Notes
-----
  Runtime requirements:
    - A compatible Conda environment providing the listed tools
    - awk
    - basename
    - bash >= 4.4
    - conda (when the requested environment is not active)
    - dirname
    - parallel (when '--slurm' is not specified and multiple jobs are run)
    - python >= 3.11
    - rm (when '--slurm' is not specified and multiple jobs are run)
    - samtools
    - sbatch (when '--slurm' is specified)

  - In 'spike' mode, '--method' is normalized internally to one of the supported spike-in calculation modes.
  - In 'siq' mode, '--method' is refused.
  - A fragment is an aligned single-end read, or a proper pair with a length above 0. Duplicates are counted; secondary, supplementary, and QC-fail records are not. A pair whose forward read starts exactly where its reverse read ends has a length of 0 and is not counted, although BWA-MEM and bwa-mem2 can call it proper ('docs/design/fragment_counting.md').
  - CRAM inputs require '--ref_fa'.
  - With '--mode siq' and '--fil_mask', a fragment length from the metadata table, '--csv_len_mip', '--csv_len_min', or '--len_def' is used as it is, and so are the masses and volumes. They describe all the DNA, masked regions included, and each job says so in its log when it uses such a length.
  - For required per-sample input vectors, reconstructed arrays must be non-empty and of matching length.
  - Optional override vectors such as '--csv_len_mip' or '--csv_dep_min' may contain either:
    1. no value,
    2. one broadcast value, or
    3. one value per sample.
  - When '--slurm' is used, execution is parallelized via Slurm array tasks.
    + A dependent combiner job is submitted with 'afterok:<array_job_id>'.
    + Unless '--no_header' is supplied, a dependent header job is submitted with 'afterok:<combiner_job_id>'.
  - When '--slurm' is not used:
    + if the resolved local job count is greater than 1, execution uses GNU Parallel;
    + otherwise, execution is serial.
  - The final TSV is assembled automatically after all workers finish.
  - The final TSV receives a mode-specific header unless '--no_header' is supplied.
  - Existing final TSVs are replaced only when '--force' is supplied.
  - Per-sample part files are retained unless '--no_parts' is supplied.
  - Compute downstream denominator floors separately with 'compute_input_floor'.
  - If '--dry_run' is enabled, commands are printed but not executed.

  Footnotes:
    - † A cohort is a set of ChIP-seq samples intended to be analyzed on a common scale, calibrated to exogenous chromatin, as in spike-in frameworks, or to benchwork measurements, as in siQ-ChIP. Cohort samples are typically for one immunoprecipitated factor, prepared under the same protocol by the same person, and processed together in a batch or controlled set of batches. In siQ-ChIP, careful, validated benchwork permits multiple factors in one cohort.
    - ‡ Aligned reads are only partial observations of fragments, so counting is best done at the fragment level rather than the level of read alignments. Whatever counting rules are used, they must be applied consistently within each IP-input pair, across all compared samples, and to both the main and spike-in genomes; the results are then "processed fragments."

Examples
--------
  1. Compute spike-in scaling factors locally.
    '''bash
    execute_calculate_scaling_factor.sh \\
        --mode spike \\
        --method fractional \\
        --csv_mip IP1.sc.bam,IP2.sc.bam \\
        --csv_min in1.sc.bam,in2.sc.bam \\
        --csv_sip IP1.sp.bam,IP2.sp.bam \\
        --csv_sin in1.sp.bam,in2.sp.bam \\
        --fil_out scaling_factors.spike.tsv
    '''

  2. Compute siQ-ChIP alpha scaling factors.
    '''bash
    execute_calculate_scaling_factor.sh \\
        --mode siq \\
        --csv_mip IP1.sc.bam,IP2.sc.bam \\
        --csv_min in1.sc.bam,in2.sc.bam \\
        --tbl_met metadata.tsv \\
        --cfg_met parse_metadata_siqchip.yml \\
        --eqn 6nd \\
        --fil_out scaling_factors.siq.tsv
    '''
EOM
}
