#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: help_submit_compute_signal.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.5, GPT-5.6);
# - Anthropic Claude Code (Opus 5, Fable 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


# TODO: do we need '--dir_scr' in the examples? Only if using 'sbatch'.
# TODO: check the ordering and semantic paragraphs, particularly around
# '... [--csv_pseudo <csv>] [--typ_sig <str>] ...'.
function help_submit_compute_signal() {
    # The submit owner initializes interpolated defaults before invocation.
    # shellcheck disable=SC2154
    cat >&2 << EOM
Usage
-----
  submit_compute_signal.sh
    [--help]
    [--env_nam <str>] [--dir_scr <dir>] [--threads <int>]
    [--mode <mode>] [--method <method>]
    (--csv_fil_in <csv> [--ref_fa <file>] [--fil_mask <file>] [--mode_mask <mode>] [--chr_siz <file>] | --csv_fil_A <csv> --csv_fil_B <csv> [--chr_siz <file>])
    --csv_fil_out <csv>
    [--siz_bin <int>] [--engine <engine>] [--siz_win <int>] [--csv_scl_fct <csv>] [--csv_usr_frg <csv>]
    [--csv_dep_min <csv>] [--csv_pseudo <csv>] [--typ_sig <str>] [--prior_count <flt>] [--eps <flt>] [--skip_00 <choice>] [--strict_bins] [--drp_nan] [--skp_pfx <csv>]
    [--csv_report_n_frg <csv>] [--csv_report_n_ovlp <csv>] [--no_report]
    [--track] [--dp <int>]
    --dir_eo <dir> [--nam_job <str>]

  Submit per-sample signal, ratio, or fragment-coordinate jobs from comma-separated file lists to 'compute_signal.py' or 'compute_signal_ratio.py'.

Parameters
----------
  -h, --help : flag
    Print this help message and exit.

  -en, --env, --env_nam : str
    Conda environment to activate (default: '${env_nam}').

  -ds, --dir_scr : dir
    Directory containing scripts and functions. Passed by the 'execute_*.sh' wrappers, and needed when this script is run from a copy, as 'sbatch <script>' does, rather than from its real path.

  -t, --thr, --threads : int
    Number of threads to use per job (default: ${threads}).

  -md, --mode : {'signal', 'ratio', 'coord'}
    Workflow mode: 'signal', 'ratio', or 'coord' (default: '${mode}').

  -me, --method : {'unadj', 'frag', 'norm', 'count', 'cpm', 'linear', 'log2', 'linear_r', 'log2_r'}
    Signal or ratio computation subtype.

    With '--mode signal':
      - 'unadj' gives base-pair overlap with no adjustment;
      - 'frag' gives base-pair overlap divided by fragment length;
      - 'norm' (alias 'nc') gives base-pair overlap divided by fragment length and total fragments, so genome-wide coverage sums to 1;
      - 'count' deposits one whole count per bin a fragment touches, so the track sums to the overlap count 'L' / 'n_ovlp'; and
      - 'cpm' rescales those whole counts to sum to one million.

    With '--mode ratio':
      - 'linear' gives 'fil_A / fil_B' (e.g., IP/input) and 'log2' (alias 'l2') gives its log2, which is symmetric about zero.
      - The 'linear_r' and 'log2_r' (alias 'l2_r') variants invert the comparison to 'fil_B / fil_A' ("r" stands for "reciprocal").

    If '--mode signal', defaults to 'norm'. If '--mode ratio', defaults to 'linear'. If '--mode coord', this argument is refused.

  -ci, --csv_fil_in : list of file
    Comma-separated list of input file paths for BAM or CRAM files.

    Used with '--mode signal' or '--mode coord'.

  -rf, --ref_fa : file
    Reference FASTA file for CRAM input files.

    Required when '--csv_fil_in' contains CRAM input.

    Used with '--mode signal' or '--mode coord'.

  -fm, --fil_mask : file
    BED file of regions to exclude. '--mode_mask' says how fragments lose them.

    Used with '--mode signal' or '--mode coord'. Refused with '--mode ratio', which reads tracks that were made under the mask, and refuses two that were not made under the same one.

    Coordinates are 0-based and half-open, in the first three tab-separated columns; later columns are not read. Each row must name a chromosome of the BAM or CRAM file, or one that '--chr_siz' names, and must end within it. Otherwise, a job is refused before it writes anything.

    A cut fragment still counts once. The track, the BED output, and the count reports then start with the line '# mask sha256=<digest> mode=<mode>', and each output gets two by-products, '<output>.mask_zone.bed' and '<output>.mask_frg.tsv'; see 'compute_signal --help'. A mask without rows is no mask.

  -mm, --mode_mask : {'clip'}
    How '--fil_mask' excludes its regions (default: 'clip'). Refused without '--fil_mask'.

    The only mode, 'clip', cuts each fragment to the pieces outside the regions. '--method frag' and 'norm' still divide by the length of the whole fragment. A fragment wholly inside the regions is removed.

  -cs, --chr_siz : file
    Chromosome sizes file in UCSC-style TSV format, with chromosome names in the first column and positive integer sizes in the second; a '.fai' file works as it is.

    In '--mode ratio', it validates that every bedGraph interval falls within its chromosome's bounds.

    In '--mode signal' and '--mode coord', it serves a '--fil_mask' that names the chromosomes of more than one species, and is ignored with a warning without one. A mask row on a chromosome that only this file names must end within the length given here, and is then skipped. A job is refused if this file and the BAM or CRAM header give one chromosome different lengths.

    For BAM and CRAM input, the header decides which chromosomes a run has and how long they are. '--chr_siz' only checks: it never adds a chromosome, and never changes a track, a count, or a factor.

  -cA, --csv_fil_A : list of file
    Comma-separated list of file A paths for numerator bedGraph files.

    Used with '--mode ratio'.

  -cB, --csv_fil_B : list of file
    Comma-separated list of file B paths for denominator bedGraph files.

    Used with '--mode ratio'.

  -co, --csv_fil_out : list of file
    Comma-separated list of output file paths.

    In '--mode signal', it may be omitted when a report list is given to write only the reports given, with no track; '--method' and '--csv_scl_fct' are then refused, as is '--siz_bin' without '--csv_report_n_ovlp', and '--engine', '--siz_win', and '--dp' are ignored with a warning.

  -sb, --siz_bin : int
    Bin size in base pairs for signal computation (default: ${siz_bin}).

    Used with '--mode signal'.

  -eg, --engine : {'chrom', 'window'}
    Processing engine for signal computation (default: '${engine}').

    Used with '--mode signal'.

    Both engines dispatch indexed fetch tasks and produce the same signal; they differ only in how fetch work is divided among threads.
      - 'chrom': one fetch task per chromosome. Task size tracks chromosome size, so the longest chromosomes dominate wall time.
      - 'window': each chromosome is split into fixed-size coordinate windows, with one fetch task per window. Task sizes are uniform, giving finer load balance across threads, but at the cost of more fetch calls. Window size is set by '--siz_win'.

    Recommended: keep 'chrom' as the general choice and the current best choice for CRAM input; try 'window' for large BAM inputs.

  -sw, --siz_win : int
    Window size in base pairs for the 'window' engine's indexed fetch tasks (default: ${siz_win}). Ignored, with a warning, by the 'chrom' engine.

    Used with '--mode signal'.

  -csf, --csv_scl_fct : list of structured string
    Comma-separated list of scaling factors or sentinels.

    A single value applies to every input.

    Used with '--mode signal' or '--mode ratio'.

    A factor multiplies the finished track verbatim, whatever '--method' produced it.

    A siQ-ChIP alpha is derived against a ratio of signal types: equations 5 and 6 for 'frag', 5nd and 6nd for 'norm'.

    A spike-in alpha is likewise derived against a ratio of signal types: either 'count' or 'unadj', since the per-bin deposition difference largely cancels in the division. Earlier spike-in work used 'count', so prefer it where continuity with those results matters.

    With '--fil_mask', or with tracks made under a mask, the factors must come from counts under the same mask. They are used as given, and a note in the log of each job names the digest of the mask to compare with that of the scaling-factor table.

  -cuf, --csv_usr_frg : list of int
    Comma-separated list of fixed fragment-length values or sentinels.

    A single value applies to every input.

    Used with '--mode signal' or '--mode coord'.

  -cdm, --csv_dep_min : list of number
    Comma-separated list of minimum-depth values or sentinels; here 'min' abbreviates minimum.

    A single value applies to every pair.

    Used with '--mode ratio'.

  -cps, --csv_pseudo : list of structured string
    Comma-separated list of per-sample pseudocount specs 'A:B', or the element 'edger' to derive one from the counts beside each track. Deriving needs '--typ_sig' and the reports a signal run writes; a run given '--no_report' writes neither.

    A single 'edger' or 'NA' applies to every pair; a single literal 'A:B' does not, so provide one per pair.

    Values should be in unscaled track units, as the ratio tool adds each pseudocount to its own track ('A' to file A, 'B' to file B) before applying that track's '--csv_scl_fct' value, if one is specified.

    Used with '--mode ratio'.

  -ts, --typ_sig : str
    Signal type the input tracks carry, required by '--csv_pseudo edger'.

    Used with '--mode ratio' and at least one 'edger' element; rejected otherwise.

    '--mode ratio --typ_sig <value>' is the '--mode signal --method <value>' that produced the track ('--method' chooses what to do; '--typ_sig' declares what an existing input is).

  -pc, --prior_count : float
    edgeR 'prior.count' from which '--csv_pseudo edger' elements derive their pseudocounts (default: 2, from 'compute_pseudo'). It is given in counts and converted to the units of the '--typ_sig' track.

    Used with '--mode ratio' and at least one 'edger' element; rejected otherwise.

  -e, --eps : float
    Zero tolerance epsilon or sentinel used for ratio-mode zero checks.

    Ignored with a warning when every '--csv_dep_min' is above it and '--skip_00' is not given.

  -s0, --skip_00 : {'pre_scale', 'post_scale'}
    Skip rows where both compared values are zero. Shared zero-zero skip mode or sentinel for ratio computation.

    Accepted zero-zero skip modes are 'pre_scale' and 'post_scale'.

  -stn, --strict_bins : flag
    Require strict bin compatibility: both input bedGraphs must have the same ordered '(chrom, start, end)' grid across all data rows.

    Used with '--mode ratio'.

  -dn, --drp_nan : flag
    Drop non-finite values from main output.

    Used with '--mode ratio'.

  -sp, --skp_pfx : list of str
    Comma-separated list of header prefixes to skip, shared by all bedGraph inputs, or a sentinel.

    Used with '--mode ratio'.

  -crf, --csv_report_n_frg : list of file
    Comma-separated list of paths for per-sample fragment-count reports, 'N' / 'n_frg' ('docs/design/fragment_counting.md'). Supply one path per '--csv_fil_in' element. Optional: without it, each report is written beside its own output track as '<track>.n_frg.txt', or not at all when there is no track.

    Used with '--mode signal'. Given without '--csv_fil_out', only the reports given are written: '--method' and '--csv_scl_fct' are then refused, as is '--siz_bin' unless '--csv_report_n_ovlp' is also given, and '--engine', '--siz_win', and '--dp' are ignored with a warning.

  -cro, --csv_report_n_ovlp : list of file
    Comma-separated list of paths for per-sample overlap-count reports, 'L' / 'n_ovlp'. It depends on '--siz_bin' and, if supplied, '--csv_usr_frg'. Optional: without it, each report is written beside its own output track as '<track>.n_ovlp.txt', or not at all when there is no track.

    Used with '--mode signal'. Given without '--csv_fil_out', only the reports given are written: '--method' and '--csv_scl_fct' are then refused, and '--engine', '--siz_win', and '--dp' are ignored with a warning.

  -nr, --no_report : flag
    Suppress both per-sample counts, which are written by default. They are the inputs 'compute_pseudo --method edger' consumes, so suppressing them leaves a later ratio run without the numbers it needs for pseudocount regularization per (or adapted from) edgeR.

    Used with '--mode signal'. Refused together with '--csv_report_n_frg' or '--csv_report_n_ovlp', which would write the counts anyway.

  -tr, --track : flag
    Write a companion track file without non-finite rows.

    Needed only without a positive pseudocount on both tracks, such as '--csv_pseudo edger', which keeps every ratio finite.

    Used with '--mode ratio'.

  -dp, --dp : int
    Number of significant digits kept in each written value; unset, or 17 or more, writes each value in full (the shortest digits that read back exactly).

    Used with '--mode signal' or '--mode ratio'.

  -deo, --dir_eo : dir
    Directory for stderr and stdout log files.

  -nj, --nam_job : str
    Job-name prefix (default: 'compute_\${mode}_\${method}' for '--mode signal' and '--mode ratio'; 'compute_\${mode}' for '--mode coord').

Notes
-----
  Runtime requirements:
    - A compatible Conda environment providing the listed tools
    - bash >= 4.4
    - conda (when the requested environment is not active)
    - python >= 3.11
    - Reference FASTA and required index (when processing CRAM)

  - BAM/CRAM and bedGraph input files must be coordinate-sorted.
  - CRAM inputs in '--mode signal' or '--mode coord' require '--ref_fa'.
  - An option given in a mode it does not apply to is refused if it would change the result; otherwise, it's ignored with a warning.
  - Input and output paths supplied to this wrapper interface must not contain spaces, commas, or semicolons.
  - Dash input/output ('-') is not supported by this wrapper or the underlying Python scripts.
  - Use consistent file ordering in input and output lists.
  - For ratio mode, keep numerator and denominator files in corresponding order.
  - To run in debug mode, set hardcoded variable 'debug=true'.
  - To run in dry-run mode, set hardcoded variable 'dry_run=true'.
  - To run in parse-only mode, set hardcoded variable 'p_only=true'.
  - To run in parse-and-check-only mode, set hardcoded variable 'pc_only=true'.

Examples
--------
  1. Compute normalized signal from two coordinate-sorted BAM files.
    '''bash
    bash "\${dir_scr}/submit_compute_signal.sh" \\
        --env_nam "env_protocol" \\
        --dir_scr "\${dir_scr}" \\
        --threads 4 \\
        --mode "signal" \\
        --method "norm" \\
        --csv_fil_in "\${dir_bam}/sample_1.bam,\${dir_bam}/sample_2.bam" \\
        --csv_fil_out "\${dir_out}/sample_1.bedGraph.gz,\${dir_out}/sample_2.bedGraph.gz" \\
        --siz_bin 10 \\
        --engine "chrom" \\
        --csv_scl_fct "0.8734,1.1290" \\
        --csv_usr_frg "150,150" \\
        --dir_eo "\${dir_eo}" \\
        --nam_job "compute_signal_norm"
    '''

  2. Compute log2 ratios from paired numerator and denominator bedGraphs.
    '''bash
    bash "\${dir_scr}/submit_compute_signal.sh" \\
        --env_nam "env_protocol" \\
        --dir_scr "\${dir_scr}" \\
        --threads 1 \\
        --mode "ratio" \\
        --method "log2" \\
        --csv_fil_A "\${dir_bdg}/IP_1.bedGraph.gz,\${dir_bdg}/IP_2.bedGraph.gz" \\
        --csv_fil_B "\${dir_bdg}/in_1.bedGraph.gz,\${dir_bdg}/in_2.bedGraph.gz" \\
        --csv_fil_out "\${dir_out}/ratio_1.bedGraph.gz,\${dir_out}/ratio_2.bedGraph.gz" \\
        --csv_scl_fct "0.8734,1.1290" \\
        --csv_pseudo "0.5:0.5,0.4:0.4" \\
        --eps 0 \\
        --skip_00 "pre_scale" \\
        --track \\
        --dp 6 \\
        --dir_eo "\${dir_eo}" \\
        --nam_job "compute_ratio_log2"
    '''

  3. Write per-sample counts beside each signal track.
    '''bash
    bash "\${dir_scr}/submit_compute_signal.sh" \\
        --env_nam "env_protocol" \\
        --dir_scr "\${dir_scr}" \\
        --threads 4 \\
        --mode "signal" \\
        --method "norm" \\
        --csv_fil_in "\${dir_bam}/sample_1.bam,\${dir_bam}/sample_2.bam" \\
        --csv_fil_out "\${dir_out}/sample_1.bedGraph.gz,\${dir_out}/sample_2.bedGraph.gz" \\
        --csv_report_n_frg "\${dir_out}/sample_1.n_frg.txt,\${dir_out}/sample_2.n_frg.txt" \\
        --csv_report_n_ovlp "\${dir_out}/sample_1.n_ovlp.txt,\${dir_out}/sample_2.n_ovlp.txt" \\
        --siz_bin 10 \\
        --dir_eo "\${dir_eo}" \\
        --nam_job "compute_signal_norm"
    '''

    Supply one path per '--csv_fil_in' element. Counting happens before the output branch, so the values match those of a run that writes no track.

  4. Count fragments and fragment-bin overlaps without writing a track.
    '''bash
    bash "\${dir_scr}/submit_compute_signal.sh" \\
        --env_nam "env_protocol" \\
        --dir_scr "\${dir_scr}" \\
        --threads 4 \\
        --mode "signal" \\
        --csv_fil_in "\${dir_bam}/sample_1.bam,\${dir_bam}/sample_2.bam" \\
        --csv_report_n_frg "\${dir_out}/sample_1.n_frg.txt,\${dir_out}/sample_2.n_frg.txt" \\
        --csv_report_n_ovlp "\${dir_out}/sample_1.n_ovlp.txt,\${dir_out}/sample_2.n_ovlp.txt" \\
        --siz_bin 10 \\
        --dir_eo "\${dir_eo}" \\
        --nam_job "compute_signal_counts"
    '''

    Omitting '--csv_fil_out' is permitted only because a report list is given; 'L' / 'n_ovlp' counts fragment-bin overlaps, so it still depends on '--siz_bin'.

  5. Compute counts-per-million signal from whole-count deposition.
    '''bash
    bash "\${dir_scr}/submit_compute_signal.sh" \\
        --env_nam "env_protocol" \\
        --dir_scr "\${dir_scr}" \\
        --threads 4 \\
        --mode "signal" \\
        --method "cpm" \\
        --csv_fil_in "\${dir_bam}/sample_1.bam,\${dir_bam}/sample_2.bam" \\
        --csv_fil_out "\${dir_out}/sample_1.bedGraph.gz,\${dir_out}/sample_2.bedGraph.gz" \\
        --csv_report_n_ovlp "\${dir_out}/sample_1.n_ovlp.txt,\${dir_out}/sample_2.n_ovlp.txt" \\
        --siz_bin 10 \\
        --dir_eo "\${dir_eo}" \\
        --nam_job "compute_signal_cpm"
    '''

    Each fragment deposits one whole count per touched bin, and the track is rescaled to sum to one million. '--csv_report_n_ovlp' writes the divisor 'L' / 'n_ovlp' beside each track.
EOM
}
