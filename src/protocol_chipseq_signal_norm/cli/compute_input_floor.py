#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: compute_input_floor.py
#
# Copyright 2025-2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-4- and GPT-5-series models; most recent:
#   GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


"""
Compute denominator floors for ratio-based ChIP-seq signal workflows.

The CLI accepts input, mode, genome-size, bin-size, distribution-filtering, and
formatting options. It prints one rounded floating-point floor recommendation
to stdout.

Examples
--------
python -m protocol_chipseq_signal_norm.cli.compute_input_floor \\
    [--mode <mode>] [options]
"""

from __future__ import annotations

import argparse
import math

# Import pysam and utils_frg lazily in `_count_alignment_records()`.
import signal
import sys
import warnings
from contextlib import redirect_stdout, suppress

from protocol_chipseq_signal_norm.utilities.utils_check import (
    FORMATS,
    InputError,
    canonicalize_format,
    check_exists,
    format_from_path,
    validate_comparison,
)
from protocol_chipseq_signal_norm.utilities.utils_cli import (
    CapArgumentParser,
    _HelpExample,
    _SectionedHelpConfig,
    add_help_cap,
    check_opts_apply,
    find_supplied,
    run_cli,
)
from protocol_chipseq_signal_norm.utilities.utils_format import format_value
from protocol_chipseq_signal_norm.utilities.utils_io import (
    DEF_SKP_PFX,
    check_data_line,
    open_in,
    parse_skp_pfx,
)
from protocol_chipseq_signal_norm.utilities.utils_mask import (
    MODE_MASK_CHOICES,
    Mask,
    check_mask_paths,
    describe_status,
    parse_status,
    read_status,
    skip_status,
)
from protocol_chipseq_signal_norm.utilities.utils_stabilizer import (
    determine_coef_eff,
    iter_vals_bdg,
    pick_stabilizer,
)

with suppress(AttributeError, ValueError):
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)

assert sys.version_info >= (3, 11), "Python >= 3.11 required."

# These default SAM allowlists select paired-end and single-end alignments.
PAIRED_FLAGS = {99, 1123, 163, 1187}
SINGLE_FLAGS = {0, 16, 1024, 1040}

_FORMAT_LABELS = {
    "bam": "BAM",
    "cram": "CRAM",
    "bed": "BED",
    "bedGraph": "bedGraph",
    "other": "unrecognized",
}

# Options that act only in one mode, by destination and spelling.
_OPTS_DIST = {
    "method": "--method",
    "qntl_nz": "--qntl_nz",
    "coef": "--coef",
    "eps": "--eps",
    "mode_nz": "--mode_nz",
    "floor": "--floor",
}
_OPTS_DIMS = {"siz_bin": "--siz_bin", "siz_gen": "--siz_gen"}
_OPTS_FLAGS = {"flags_pe": "--flags_pe", "flags_se": "--flags_se"}
_OPTS_THREADS = {"threads": "--threads"}
_OPTS_MASK = {"fil_mask": "--fil_mask", "mode_mask": "--mode_mask"}
_OPTS_INPUT = {
    "fmt_in": "--fmt_in",
    "ref_fa": "--ref_fa",
    "skp_pfx": "--skp_pfx",
}


class InputFloorError(InputError):
    """
    Represent an anticipated input-floor failure.

    It is an 'InputError', so '@run_cli' reports it as one error line.
    """


class FlagParseError(InputFloorError):
    """
    Represent an invalid SAM FLAG list.
    """


class AlignmentReadError(InputFloorError):
    """
    Represent an unreadable alignment input.
    """


class InputFloorValidationError(InputFloorError):
    """
    Represent an invalid input-floor computation request.
    """


def parse_flag_csv(csv_text: str, label: str) -> set[int]:
    """
    Parse a comma-separated string of SAM FLAGs into a set of ints.

    Decimal values and hexadecimal values with a '0x' prefix are accepted.

    Parameters
    ----------
    csv_text : str
        Comma-separated FLAG values. Whitespace around commas is ignored, and
        empty tokens are skipped.
    label : str
        Short option name used in error messages.

    Returns
    -------
    flags : set[int]
        Non-empty set of integer FLAG values.

    Raises
    ------
    FlagParseError
        If a token is invalid, outside the unsigned 16-bit range, or no FLAG
        values are present.
    """

    flags: set[int] = set()

    for token in csv_text.split(","):
        stripped = token.strip()

        if not stripped:
            continue

        integer_base = 16 if stripped.lower().startswith("0x") else 10

        # 'FlagParseError' is a 'ValueError', so the range check stays outside
        # the 'try' that translates a failed 'int()'.
        try:
            flag = int(stripped, integer_base)
        except ValueError as error:
            raise FlagParseError(
                f"Error: Invalid FLAG '{stripped}' in '{label}'. Use decimal "
                "(e.g., 99) or hex (e.g., 0x63).",
            ) from error

        if not (0 <= flag <= 0xFFFF):
            raise FlagParseError(
                f"Error: FLAG out of range (0..65535): {stripped}",
            )

        flags.add(flag)

    if not flags:
        raise FlagParseError(
            f"Error: No valid FLAGs parsed for '{label}'.",
        )

    return flags


def _count_alignment_records(
    fil_aln: str,
    paired_flags: set[int] | None = None,
    single_flags: set[int] | None = None,
    *,
    alignment_format: str,
    ref_fa: str | None = None,
    threads: int = 1,
    mask: Mask | None = None,
) -> int:
    """
    Count the fragments of a BAM or CRAM file, or the records of given FLAGs.

    Without an allowlist, 'sum_frgs' counts the fragments, as it does for the
    scaling factors. With either allowlist, each record whose FLAG is in one of
    the two is counted, and the paired-end records serve as fragment proxies.

    Duplicate-flagged reads remain eligible because rDNA copy number and
    high-coverage repeats can represent biological signal rather than only PCR
    or optical artifacts.

    Parameters
    ----------
    fil_aln : str
        Alignment path, or '-' for standard input. Streaming does not require
        an index.
    paired_flags : set[int] | None
        Paired-end FLAG allowlist. It is 'PAIRED_FLAGS' if only the other
        allowlist is given.
    single_flags : set[int] | None
        Single-end FLAG allowlist. It is 'SINGLE_FLAGS' if only the other
        allowlist is given.
    alignment_format : str
        Resolved alignment format, either 'bam' or 'cram'.
    ref_fa : str | None
        Reference FASTA used for CRAM decoding.
    threads : int
        Maximum number of worker processes that count fragments. An allowlist
        is counted by one.
    mask : Mask | None
        Regions to exclude. A fragment wholly inside them is not counted. It
        does not act on an allowlist, which 'compute_input_floor' refuses.

    Returns
    -------
    count : int
        Number of fragments, or of records whose FLAG is in an allowlist.

    Raises
    ------
    AlignmentReadError
        If the input cannot be opened or read.
    ValueError
        If the format is neither 'bam' nor 'cram', or CRAM has no reference.
    """

    import pysam

    from protocol_chipseq_signal_norm.utilities.utils_frg import sum_frgs

    if alignment_format not in {"bam", "cram"}:
        raise ValueError(
            "Error: Alignment format must be 'bam' or 'cram' "
            f"(got '{alignment_format}').",
        )

    if alignment_format == "cram" and not ref_fa:
        raise ValueError(
            "Error: CRAM input requires a reference FASTA.",
        )

    count_frgs = paired_flags is None and single_flags is None

    if paired_flags is None:
        paired_flags = PAIRED_FLAGS

    if single_flags is None:
        single_flags = SINGLE_FLAGS

    n_in = 0
    read_mode = "rc" if alignment_format == "cram" else "rb"
    alignment_source = sys.stdin.buffer if fil_aln == "-" else fil_aln
    alignment_options = {}

    if alignment_format == "cram":
        alignment_options["reference_filename"] = ref_fa

    try:
        if count_frgs:
            return sum_frgs(fil_aln, ref_fa, threads=threads, mask=mask)[0]

        alignment_handle = pysam.AlignmentFile(
            alignment_source,
            read_mode,
            **alignment_options,
        )

        with alignment_handle as alignment_stream:
            for read in alignment_stream.fetch(until_eof=True):
                if read.flag in paired_flags or read.flag in single_flags:
                    n_in += 1
    except (FileNotFoundError, OSError, ValueError) as error:
        raise AlignmentReadError(
            f"Error: Cannot process {alignment_format} alignment "
            f"'{fil_aln}': {error}",
        ) from error

    return n_in


def _count_bed_records(bed_path: str, skp_pfx: tuple[str, ...]) -> int:
    """
    Count data records in a BED input.

    Rows go through 'check_data_line': a column-1 header row is skipped, and a
    blank row or an indented header is refused. So is a file made under a mask,
    whose rows are pieces of fragments.

    Parameters
    ----------
    bed_path : str
        BED path, which may be gzip-compressed.
    skp_pfx : tuple[str, ...]
        Header and metadata prefixes to skip.

    Returns
    -------
    count : int
        Number of data records.

    Raises
    ------
    AlignmentReadError
        If the input cannot be opened or read, was made under a mask, or holds
        a blank row or an indented header, with the message 'check_data_line'
        gives.
    """

    try:
        n = 0

        with open_in(bed_path) as f:
            for number, line in enumerate(f, start=1):
                status = parse_status(line, bed_path) if number == 1 else None

                if status is not None:
                    raise InputError(
                        f"'{bed_path}' was made under a mask "
                        f"({describe_status(status)}), so its rows are pieces "
                        "of fragments and cannot be counted as fragments; "
                        "give the alignment file, or a BED file made without "
                        "a mask.",
                    )

                if check_data_line(line, number, bed_path, skp_pfx):
                    n += 1

        return n
    except (FileNotFoundError, PermissionError) as error:
        raise AlignmentReadError(
            f"Error: Cannot open bed file '{bed_path}': {error}",
        ) from error
    except InputError as error:
        raise AlignmentReadError(str(error)) from error
    except Exception as error:
        raise AlignmentReadError(
            f"Error: Unexpected error with '{bed_path}': {error}",
        ) from error


def _format_hint(value: str) -> str:
    """
    Resolve a '--fmt_in' value for argparse, in any letter case.

    Parameters
    ----------
    value : str
        Format name as supplied.

    Returns
    -------
    fmt : str
        Canonical 'bam', 'cram', 'bed', or 'bedGraph'.

    Raises
    ------
    argparse.ArgumentTypeError
        If the name is a short bedGraph spelling or names no format.
    """

    try:
        return canonicalize_format(value)
    except InputError as error:
        raise argparse.ArgumentTypeError(str(error)) from None


def infer_input_format(path: str, hint: str | None = None) -> str:
    """
    Infer file format label from the path suffix.

    Parameters
    ----------
    path : str
        Input file path, or '-' for standard input.
    hint : str | None
        Optional format hint in any letter case, used only when 'path == "-"'
        is true: 'bam', 'cram', 'bed', or 'bedGraph'.

    Returns
    -------
    fmt_nam : str
        Canonical 'bam', 'cram', 'bed', or 'bedGraph' for recognized input;
        otherwise, 'other'.

    Raises
    ------
    InputError
        If the hint or the path's suffix is a short bedGraph spelling, or the
        hint names no format.
    """

    if path == "-":
        return "other" if hint is None else canonicalize_format(hint)

    return format_from_path(path) or "other"


def _validate_positive_mode_dimensions(
    mode: str,
    siz_bin: int,
    siz_gen: int,
) -> None:
    """
    Validate positive dimensions for fragment and normalized calculations.

    Parameters
    ----------
    mode : str
        Floor-computation mode.
    siz_bin : int
        Target signal-bin width in base pairs.
    siz_gen : int
        Effective genome size in base pairs.

    Raises
    ------
    InputFloorValidationError
        If a dimension used by 'frag' or 'norm' is nonpositive.
    """

    if mode not in {"frag", "norm"}:
        return

    if siz_bin <= 0:
        raise InputFloorValidationError(
            f"Error: 'siz_bin' must be positive (got siz_bin={siz_bin}).",
        )

    if siz_gen <= 0:
        raise InputFloorValidationError(
            f"Error: 'siz_gen' must be positive (got siz_gen={siz_gen}).",
        )


def _validate_mode_dimensions(
    mode: str,
    siz_bin: int,
    siz_gen: int,
) -> None:
    """
    Validate dimensions used by fragment and normalized floor calculations.

    Parameters
    ----------
    mode : str
        Floor-computation mode.
    siz_bin : int
        Target signal-bin width in base pairs.
    siz_gen : int
        Effective genome size in base pairs.

    Raises
    ------
    InputFloorValidationError
        If a dimension used by 'frag' or 'norm' is nonpositive, equal, or
        reversed.
    """

    if mode not in {"frag", "norm"}:
        return

    _validate_positive_mode_dimensions(mode, siz_bin, siz_gen)

    if siz_bin >= siz_gen:
        raise InputFloorValidationError(
            "Error: 'siz_bin' must be smaller than 'siz_gen' (got "
            f"siz_bin={siz_bin}, siz_gen={siz_gen}).",
        )


def _validate_cram_reference(
    fmt_nam: str,
    ref_fa: str | None,
) -> None:
    """
    Require one existing reference FASTA for resolved CRAM input.

    Parameters
    ----------
    fmt_nam : str
        Canonical input format.
    ref_fa : str | None
        Reference FASTA path supplied for CRAM decoding.

    Raises
    ------
    InputFloorValidationError
        If CRAM input has no readable reference FASTA.
    """

    if fmt_nam != "cram":
        return

    if not ref_fa:
        raise InputFloorValidationError(
            "Error: CRAM input requires '--ref_fa' for reference-backed "
            "decoding.",
        )

    try:
        check_exists(ref_fa, kind="file", label="Reference FASTA")
    except FileNotFoundError as error:
        raise InputFloorValidationError(f"Error: {error}") from None


def _check_params_mask(
    fil_in: str,
    mode: str,
    paired_flags: set[int] | None,
    single_flags: set[int] | None,
    fmt_nam: str,
) -> None:
    """
    Refuse what cannot be used with a mask.

    Parameters
    ----------
    fil_in : str
        Input path, or '-' for standard input.
    mode : str
        Floor-computation mode.
    paired_flags, single_flags : set[int] | None
        Paired- and single-end FLAG allowlists.
    fmt_nam : str
        Canonical input format.

    Raises
    ------
    ValueError
        If the mode is 'dist', if the input is not a named BAM or CRAM file, or
        if a FLAG allowlist is given.
    """

    if mode == "dist":
        raise ValueError(
            "'fil_mask' is for modes 'frag' and 'norm'; for 'dist', make the "
            "track under the mask instead.",
        )

    if fil_in == "-" or fmt_nam not in {"bam", "cram"}:
        raise ValueError(
            "'fil_mask' needs a named BAM or CRAM file: its header says which "
            "chromosomes are masked, and BED rows can be pieces of fragments.",
        )

    if paired_flags is not None or single_flags is not None:
        raise ValueError(
            "FLAG allowlists cannot be used with 'fil_mask', which acts on "
            "fragments and not on records; see issue #79.",
        )


def _apply_mask(
    fil_in: str,
    siz_bin: int,
    siz_gen: int,
    ref_fa: str | None,
    fil_mask: str,
    mode_mask: str,
    chr_siz: str | None,
) -> tuple[Mask | None, int]:
    """
    Read the mask of one alignment file and take its bases off the genome size.

    A note on stderr names the mask and the genome size used, since the floor
    itself is a bare number.

    Parameters
    ----------
    fil_in : str
        BAM or CRAM path, whose header names the chromosomes.
    siz_bin : int
        Bin width in base pairs.
    siz_gen : int
        Effective genome size in base pairs, before the masked bases come off.
    ref_fa : str | None
        Reference FASTA for CRAM input.
    fil_mask : str
        BED path of the regions to exclude.
    mode_mask : str
        How the mask is applied.
    chr_siz : str | None
        Chromosome sizes path for a mask of more than one species.

    Returns
    -------
    mask, size : tuple[Mask | None, int]
        The mask on the file's own chromosomes and the genome size without its
        bases, or None and 'siz_gen' for a mask without rows.

    Raises
    ------
    InputError
        If the mask cannot be read or does not fit the alignment file.
    InputFloorValidationError
        If the mask leaves no more bases than one bin holds.
    """

    from protocol_chipseq_signal_norm.utilities.utils_frg import load_mask_aln

    mask, status = load_mask_aln(
        fil_in,
        ref_fa or "",
        fil_mask,
        mode_mask,
        chr_siz or "",
    )

    if mask is None:
        return None, siz_gen

    masked = sum(end - start for _, start, end in mask.iter_intervals())
    size = siz_gen - masked

    if siz_bin >= size:
        raise InputFloorValidationError(
            f"Error: 'siz_gen' is {siz_gen}, and the mask excludes {masked} "
            f"bases of '{fil_in}'. What is left must be more than 'siz_bin' "
            f"({siz_bin}).",
        )

    print(
        f"Note: the floor is for tracks made under {describe_status(status)}. "
        f"The genome size used is {size}: 'siz_gen' ({siz_gen}) without the "
        f"{masked} masked bases.",
        file=sys.stderr,
    )

    return mask, size


def _check_params_mode(
    fil_in: str,
    mode: str,
    method: str,
    coef: float | None,
    paired_flags: set[int] | None,
    single_flags: set[int] | None,
    fmt_in: str | None,
    ref_fa: str | None,
    fil_mask: str | None,
    chr_siz: str | None,
) -> None:
    """
    Refuse or warn about given parameters that cannot act.

    Parameters
    ----------
    fil_in : str
        Input path, or '-' for standard input.
    mode : str
        Floor-computation mode.
    method : str
        Distribution method.
    coef : float | None
        Coefficient for the coefficient-based distribution methods.
    paired_flags, single_flags : set[int] | None
        Paired- and single-end FLAG allowlists.
    fmt_in : str | None
        Input-format hint.
    ref_fa : str | None
        Reference FASTA path.
    fil_mask : str | None
        Mask path, with which 'norm' reads the header of its input.
    chr_siz : str | None
        Chromosome sizes path, which only a mask uses.

    Raises
    ------
    ValueError
        If 'coef' is given outside 'dist' or with 'qntl_nz', or a FLAG
        allowlist is given outside 'frag'.

    Notes
    -----
    This realizes 'HELP.PARAMETER.APPLICABILITY' for the parameters whose
    'None' default shows whether they were given. A format hint for a named
    path, a format hint or reference in 'norm' without a mask, which reads no
    input, and a chromosome sizes path without a mask are ignored with a
    warning.
    """

    if coef is not None:
        if mode != "dist":
            raise ValueError(
                f"'coef' is for mode 'dist'; it has no effect with {mode!r}.",
            )

        if method == "qntl_nz":
            raise ValueError(
                "'coef' is for methods 'frc_mdn_nz', 'frc_avg_nz', and "
                "'min_nz'; it has no effect with 'qntl_nz'.",
            )

    if mode != "frag" and (
        paired_flags is not None or single_flags is not None
    ):
        raise ValueError(
            "'paired_flags' and 'single_flags' are for mode 'frag'; they have "
            f"no effect with {mode!r}.",
        )

    if chr_siz is not None and fil_mask is None:
        warnings.warn(
            "'chr_siz' has no effect without 'fil_mask' and is ignored.",
            stacklevel=3,
        )

    if mode == "norm" and fil_mask is None:
        for name, value in (("fmt_in", fmt_in), ("ref_fa", ref_fa)):
            if value is not None:
                warnings.warn(
                    f"{name!r} has no effect with 'norm' and is ignored.",
                    stacklevel=3,
                )
    elif fmt_in is not None and fil_in != "-":
        warnings.warn(
            "'fmt_in' has no effect with a named input path and is ignored.",
            stacklevel=3,
        )


def _warn_ref_fa(fmt_nam: str, ref_fa: str | None) -> None:
    """
    Warn that a reference FASTA does nothing for input other than CRAM.

    Parameters
    ----------
    fmt_nam : str
        Canonical input format.
    ref_fa : str | None
        Reference FASTA path.
    """

    if ref_fa is not None and fmt_nam != "cram":
        warnings.warn(
            f"'ref_fa' has no effect with {_FORMAT_LABELS[fmt_nam]} input and "
            "is ignored.",
            stacklevel=3,
        )


def compute_input_floor(
    fil_in: str,
    siz_bin: int,
    siz_gen: int,
    mode: str = "dist",
    method: str = "qntl_nz",
    qntl_nz: float = 1.0,
    coef: float | None = None,
    floor: float = 0.0,
    eps: float = 0.0,
    mode_nz: str = "closed",
    paired_flags: set[int] | None = None,
    single_flags: set[int] | None = None,
    skp_pfx: tuple[str, ...] = DEF_SKP_PFX,
    fmt_in: str | None = None,
    ref_fa: str | None = None,
    threads: int = 1,
    fil_mask: str | None = None,
    mode_mask: str = MODE_MASK_CHOICES[0],
    chr_siz: str | None = None,
) -> float:
    """
    Compute a denominator floor for input normalization.

    The 'mode' parameter selects 'dist', 'frag', or 'norm'. 'frag' and 'norm'
    compute the fragment-normalization and normalized-coverage floors of the
    Dickson/siQ-ChIP and *Bio-protocol* workflows, which suit large, sparse
    genomes but not small, dense ones; 'dist' takes the floor from the input
    distribution and suits both.

    Parameters
    ----------
    fil_in : str
        Input path. 'dist' accepts '.bedGraph', optionally with '.gz'; 'frag'
        accepts 'bam', 'cram', 'bed', or 'bed.gz'; 'norm' ignores 'fil_in'
        without a mask and reads the header of a BAM or CRAM file with one. For
        'dist' and 'frag', '-' reads standard input and requires 'fmt_in'.
    siz_bin : int
        Target signal-bin width in base pairs. Used only by 'frag' and 'norm';
        callers must supply a positive value smaller than 'siz_gen'.
    siz_gen : int
        Effective genome size in base pairs. Used only by 'frag' and 'norm';
        callers must supply a positive value. Under a mask, it is the size
        before the masked bases come off.
    mode : str
        One of 'dist', 'frag', or 'norm'. 'dist' reads bedGraph column four,
        filters finite values, applies 'eps' and 'mode_nz', retains 'v_i > 0',
        applies 'method', then applies 'dep_min := max(dep_min, floor)' without
        using or validating 'siz_bin' or 'siz_gen'. 'frag' returns
        '((n * b) / g) / (1 - (b / g))', where 'n' is the counted
        alignment-record total. 'norm' returns '(b / g) / (1 - (b / g))'. Here,
        'b = siz_bin' and 'g = siz_gen'.
    method : str
        Distribution rule used only by 'dist'. 'qntl_nz' selects the quantile;
        'frc_mdn_nz' returns 'coef * median(v_i)'; 'frc_avg_nz' returns
        'coef * mean(v_i)'; and 'min_nz' returns 'coef * min(v_i)' over the
        filtered positive values.
    qntl_nz : float
        Quantile percentage in '[0, 100]', used only by 'dist/qntl_nz'. For
        sorted filtered values and 'q = qntl_nz / 100', select
        'i = floor(q * (N - 1))', clamped to '[0, N - 1]', then
        'dep_min = sorted_vals[i]'.
    coef : float | None
        Nonnegative coefficient for the three coefficient-based 'dist' methods.
        'None' matches 'compute_pseudo.py' defaults: '0.01' for 'frc_*' and
        '1.0' for 'min_nz'. Ignored by 'qntl_nz'.
    floor : float
        Nonnegative lower bound applied after the raw 'dist' statistic.
    eps : float
        Nonnegative zero tolerance used only by 'dist'.
    mode_nz : str
        Epsilon rule used only by 'dist': 'closed' drops 'abs(v_i) <= eps';
        'open' drops 'abs(v_i) < eps'; and 'off' disables epsilon filtering.
        Positive-only filtering follows.
    paired_flags : set[int] | None
        Optional paired-end main-alignment FLAG allowlist for BAM or CRAM
        counting. Fragments are counted if both allowlists are 'None'; if only
        this one is, it is 'PAIRED_FLAGS'.
    single_flags : set[int] | None
        Optional single-end main-alignment FLAG allowlist for BAM or CRAM
        counting. Fragments are counted if both allowlists are 'None'; if only
        this one is, it is 'SINGLE_FLAGS'.
    skp_pfx : tuple[str, ...]
        Prefixes skipped as header or metadata rows in BED and bedGraph inputs.
    fmt_in : str | None
        Required case-insensitive format hint when 'fil_in' is '-'. Accepts
        'bam', 'cram', 'bed', or 'bedGraph' and resolves to a canonical format;
        ignored, with a warning, for named paths and in 'norm'.
    ref_fa : str | None
        Reference FASTA required for CRAM decoding and ignored, with a warning,
        otherwise.
    threads : int
        Maximum number of worker processes, used only by 'frag' to count the
        fragments of a named BAM or CRAM path that has an index.
    fil_mask : str | None
        BED path of regions to exclude in 'frag' and 'norm', which then need a
        named BAM or CRAM 'fil_in' and take no FLAG allowlist. A fragment
        wholly inside the regions is not counted, and the masked bases of the
        chromosomes that 'fil_in' has come off 'siz_gen'.
    mode_mask : str
        How 'fil_mask' is applied. Used only with it.
    chr_siz : str | None
        Chromosome sizes path for a 'fil_mask' that names chromosomes which
        'fil_in' does not have. It only checks. Used only with 'fil_mask'.

    Returns
    -------
    dep_min : float
        Unrounded denominator floor. Callers apply it as
        'denominator := max(denominator, dep_min)'.

    Raises
    ------
    InputFloorValidationError
        If the 'frag'/'norm' dimensions, a bedGraph data line, filtered values,
        or computed floor are invalid, or if CRAM input in 'frag' mode has no
        existing reference FASTA.
    AlignmentReadError
        If an alignment input cannot be read.
    InputError
        If, in a mode that reads an input, the path has a short bedGraph suffix
        such as 'reads.bdg' or the format hint names no format.
    ValueError
        If the mode is unknown, the input format is not one the mode reads, or
        a parameter has no effect.
    """

    if mode not in {"dist", "frag", "norm"}:
        raise ValueError(
            f"Error: Invalid mode '{mode}'. Use 'dist', 'frag', or 'norm'.",
        )

    _validate_mode_dimensions(mode, siz_bin, siz_gen)
    _check_params_mode(
        fil_in,
        mode,
        method,
        coef,
        paired_flags,
        single_flags,
        fmt_in,
        ref_fa,
        fil_mask,
        chr_siz,
    )

    if fil_mask is not None:
        _check_params_mask(
            fil_in,
            mode,
            paired_flags,
            single_flags,
            infer_input_format(fil_in, fmt_in),
        )

    if mode == "dist":
        fmt_nam = infer_input_format(fil_in, fmt_in)
        _warn_ref_fa(fmt_nam, ref_fa)
        if fmt_nam != "bedGraph":
            raise ValueError(
                "Error: '--mode dist' requires a bedGraph input file "
                "('.bedGraph', optionally with '.gz').",
            )

        # Keep only positive values, since ratio denominators are positive. The
        # helpers refuse settings that cannot act: 'eps' needs zero filtering,
        # and only 'qntl_nz' takes quantile settings, but no coefficient. A
        # malformed data line ends the run with its path and line number.
        try:
            vals = list(
                iter_vals_bdg(
                    fil_in,
                    eps=None if mode_nz == "off" else eps,
                    mode_nz=mode_nz,
                    skp_pfx=skip_status(skp_pfx, read_status(fil_in)),
                    nz_policy="pos",
                ),
            )
        except InputError as error:
            raise InputFloorValidationError(f"Error: {error}") from error

        vals = [v for v in vals if v > 0.0]

        if not vals:
            raise InputFloorValidationError(
                "Error: No positive finite values found after filtering "
                "(cannot compute distribution-based 'dep_min').",
            )

        quantile = method == "qntl_nz"
        coef_eff = determine_coef_eff(method, None if quantile else coef)

        dep_min = pick_stabilizer(
            vals,
            method=method,
            coef=coef_eff,
            qntl_pct=qntl_nz if quantile else None,
            floor=floor,
            qntl_rule="floor" if quantile else None,
        )

        if not math.isfinite(dep_min):
            raise InputFloorValidationError(
                "Error: 'dep_min' is non-finite; check input values and "
                "filters.",
            )

        return dep_min

    mask = None

    if fil_mask is not None:
        _validate_cram_reference(infer_input_format(fil_in, fmt_in), ref_fa)
        mask, siz_gen = _apply_mask(
            fil_in,
            siz_bin,
            siz_gen,
            ref_fa,
            fil_mask,
            mode_mask,
            chr_siz,
        )

    b_over_g = siz_bin / siz_gen

    # Normalized mode does not depend on the alignment count.
    if mode == "norm":
        dep_min = b_over_g / (1.0 - b_over_g)
        return dep_min

    fmt_nam = infer_input_format(fil_in, fmt_in)
    _warn_ref_fa(fmt_nam, ref_fa)

    if fmt_nam == "bed" and (
        paired_flags is not None or single_flags is not None
    ):
        raise ValueError(
            "'paired_flags' and 'single_flags' are for BAM or CRAM input; "
            "they have no effect with BED input.",
        )

    if fmt_nam in {"bam", "cram"}:
        _validate_cram_reference(fmt_nam, ref_fa)
        n_in = _count_alignment_records(
            fil_in,
            paired_flags=paired_flags,
            single_flags=single_flags,
            alignment_format=fmt_nam,
            ref_fa=ref_fa,
            threads=threads,
            mask=mask,
        )
    elif fmt_nam == "bed":
        n_in = _count_bed_records(fil_in, skp_pfx)
    elif fmt_nam == "bedGraph":
        raise ValueError(
            "Error: '--mode frag' expects bam, cram, or bed/bed.gz (alignment "
            "records), not bedGraph.",
        )
    else:
        raise ValueError(
            f"Error: Unsupported file type: {fil_in}. Provide a bam, cram, or "
            "bed/bed.gz file.",
        )

    dep_min = ((n_in * siz_bin) / siz_gen) / (1.0 - b_over_g)
    return dep_min


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """
    Parse command-line arguments.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    arguments : argparse.Namespace
        Parsed alignment, binning, and input-floor options.

    Raises
    ------
    SystemExit
        If argument parsing fails or help is requested.
    """

    parser = CapArgumentParser(
        description=(
            "Compute 'dep_min', a floor for positive input denominators that "
            "helps prevent extreme or erroneous IP/input ratios. The current "
            "repository consumer, 'compute_signal_ratio', applies it as "
            "'denominator := max(denominator, dep_min)'. 'frag' and 'norm' "
            "compute the fragment-normalization and normalized-coverage "
            "floors of the Dickson/siQ-ChIP and *Bio-protocol* workflows. "
            "Their floor is the mean per-bin input depth, which suits large, "
            "sparse genomes such as human and mouse but overwrites real "
            "depletion in small, dense genomes such as S. cerevisiae and S. "
            "pombe. 'dist' takes the floor from the input's own values and "
            "suits both."
        ),
        prog="compute_input_floor",
        _sectioned_help=_SectionedHelpConfig(
            usage_rows=(
                ("help", "verbose"),
                ("threads",),
                ("mode",),
                ("fil_in", "fmt_in", "ref_fa", "skp_pfx"),
                ("fil_mask", "mode_mask", "chr_siz"),
                ("method", "qntl_nz", "coef", "eps", "mode_nz", "floor"),
                ("siz_bin", "siz_gen", "flags_pe", "flags_se"),
                ("dp",),
            ),
            examples=(
                _HelpExample(
                    description=(
                        "Compute a first-percentile floor from bedGraph "
                        "values."
                    ),
                    command_lines=(
                        "compute_input_floor",
                        "--mode dist",
                        "--fil_in signal.bedGraph",
                        "--method qntl_nz",
                        "--qntl_nz 1",
                    ),
                ),
                _HelpExample(
                    description=(
                        "Compute a normalized floor from explicit dimensions."
                    ),
                    command_lines=(
                        "compute_input_floor --mode norm --siz_bin 30 "
                        "--siz_gen 12157105",
                    ),
                ),
            ),
        ),
    )
    add_help_cap(parser)
    parser.add_argument(
        "-v",
        "--verbose",
        dest="verbose",
        action="store_true",
        default=False,
        help="Run script in verbose mode.",
    )

    parser.add_argument(
        "-t",
        "--threads",
        dest="threads",
        type=int,
        default=1,
        help=(
            "Number of threads to use (>= 1; default: %(default)s).\n"
            "\n"
            "Used to count the fragments of a named BAM or CRAM file in "
            "'--mode frag'; ignored with a warning otherwise. More than one "
            "needs an alignment index ('.bai' or '.crai'); without it, one "
            "thread reads the file. The count is the same for every number of "
            "threads."
        ),
    )

    parser.add_argument(
        "-md",
        "--mode",
        dest="mode",
        choices=["dist", "frag", "norm"],
        default="dist",
        help=(
            "Floor-computation mode (default: '%(default)s').\n"
            "- dist: Suits sparse and dense genomes alike. Read bedGraph "
            "column four, skip non-data rows, filter to finite values, apply "
            "'--eps'/'--mode_nz', retain 'v_i > 0' because ratio denominators "
            "occupy a positive domain, and summarize with '--method'. See the "
            "method-specific options for calculations and bounds.\n"
            "- frag: The fragment-normalization floor of the Dickson/siQ-ChIP "
            "and *Bio-protocol* workflows, designed for large, sparse "
            "genomes. Count BAM or CRAM fragments, or BED records, and "
            "compute 'dep_min = ((n * b) / g) / [1 - (b / g)]'. Here, 'n' is "
            "the count, 'b = siz_bin', and 'g = siz_gen'. A fragment is an "
            "aligned single-end read, or a proper pair with a length above 0. "
            "Duplicates are counted; secondary, supplementary, and QC-fail "
            "records are not. A pair whose forward read starts exactly where "
            "its reverse read ends has a length of 0 and is not counted, "
            "although BWA-MEM and bwa-mem2 can call it proper.\n"
            "- norm: The normalized-coverage floor of the Dickson/siQ-ChIP "
            "and *Bio-protocol* workflows, designed for large, sparse "
            "genomes. Compute 'dep_min = (b / g) / [1 - (b / g)]' from "
            "'b = siz_bin' and 'g = siz_gen'. The command returns one scalar "
            "'dep_min'.\n"
            "\n"
            "Used with '--mode frag' or '--mode norm': '--fil_mask', which "
            "'--mode dist' refuses.\n"
            "\n"
            "Used with '--mode dist': '--method', '--qntl_nz', '--coef', "
            "'--eps', '--mode_nz', and '--floor', which other modes refuse.\n"
            "\n"
            "Used with '--mode frag' or '--mode norm': '--siz_bin' and "
            "'--siz_gen', which '--mode dist' refuses.\n"
            "\n"
            "Used with '--mode frag': '--flags_pe' and '--flags_se', which "
            "other modes refuse. '--mode norm' without '--fil_mask' refuses "
            "'--fil_in' and ignores '--fmt_in', '--ref_fa', and '--skp_pfx' "
            "with a warning."
        ),
    )

    parser.add_argument(
        "-fi",
        "--fil_in",
        dest="fil_in",
        type=str,
        required=False,
        default=None,
        help=(
            "Input path. For 'dist', provide bedGraph ('.bedGraph'), "
            "optionally with '.gz'. For 'frag', provide BAM, CRAM, or "
            "BED/BED.GZ. For 'dist' and 'frag', '-' reads stdin and requires "
            "'--fmt_in'. Refused with '--mode norm', unless '--fil_mask' is "
            "given: it then must be a BAM or CRAM file. For 'frag', a BED "
            "file made with 'compute_signal --fil_mask' is refused, since its "
            "rows are pieces of fragments."
        ),
    )
    parser.add_argument(
        "--fil-in",
        dest="fil_in",
        type=str,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-fmi",
        "--fmt_in",
        dest="fmt_in",
        type=_format_hint,
        choices=FORMATS,
        metavar="{bam,cram,bed,bedGraph}",
        default=None,
        help=(
            "Case-insensitive input-format hint for 'dist' or 'frag'. "
            "Required when '--fil_in -' reads stdin; otherwise, ignored with "
            "a warning. Choose 'bam', 'cram', 'bed', or 'bedGraph', in any "
            "letter case."
        ),
    )
    parser.add_argument(
        "--fmt-in",
        dest="fmt_in",
        type=_format_hint,
        choices=FORMATS,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-rf",
        "--ref_fa",
        dest="ref_fa",
        default=None,
        help=(
            "Reference FASTA file.\n"
            "\n"
            "Required for CRAM input; otherwise, ignored with a warning."
        ),
    )
    parser.add_argument(
        "--ref-fa",
        dest="ref_fa",
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-sp",
        "--skp_pfx",
        dest="skp_pfx",
        type=str,
        default=",".join(DEF_SKP_PFX),
        help=(
            "Comma-separated header prefixes skipped in BED/BED.GZ and "
            "bedGraph-like input; an empty string disables skipping (default: "
            "'%(default)s'). With '--mode norm' or BAM or CRAM input, ignored "
            "with a warning."
        ),
    )
    parser.add_argument(
        "--skp-pfx",
        dest="skp_pfx",
        type=str,
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-fm",
        "--fil_mask",
        dest="fil_mask",
        default=None,
        help=(
            "BED file of regions to exclude in '--mode frag' or '--mode norm' "
            "(default: %(default)s). Refused with '--mode dist', whose track "
            "is made under the mask instead.\n"
            "\n"
            "Give the mask that the tracks were made under. A fragment wholly "
            "inside the regions is not counted; one with any base outside "
            "them counts once. The masked bases of the chromosomes that the "
            "alignment file has come off '--siz_gen'.\n"
            "\n"
            "With a mask, '--fil_in' must be a named BAM or CRAM file, also "
            "for '--mode norm', which reads only its header. '--flags_pe' and "
            "'--flags_se' are refused (issue #79).\n"
            "\n"
            "Coordinates are 0-based and half-open, in the first three "
            "tab-separated columns; later columns are not read. Each row must "
            "name a chromosome of the alignment file, or one that '--chr_siz' "
            "names, and must end within it. A note on stderr gives the digest "
            "of the mask and the genome size used. A mask without rows is no "
            "mask."
        ),
    )
    parser.add_argument(
        "--fil-mask",
        dest="fil_mask",
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-mm",
        "--mode_mask",
        dest="mode_mask",
        choices=MODE_MASK_CHOICES,
        default=MODE_MASK_CHOICES[0],
        help=(
            "How '--fil_mask' excludes its regions (default: %(default)s). "
            "Refused without '--fil_mask'.\n"
            "\n"
            "The only mode, 'clip', cuts each fragment to the pieces outside "
            "the regions. A fragment counts once if any piece is left, and is "
            "removed if none is."
        ),
    )
    parser.add_argument(
        "--mode-mask",
        dest="mode_mask",
        choices=MODE_MASK_CHOICES,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-cs",
        "--chr_siz",
        dest="chr_siz",
        default=None,
        help=(
            "Chromosome sizes file, for a '--fil_mask' that names the "
            "chromosomes of more than one species (default: %(default)s). "
            "Without '--fil_mask', it is ignored with a warning.\n"
            "\n"
            "Column 1 is the name of a chromosome and column 2 its length, "
            "with whitespace between them; later columns are not read, so a "
            "'.fai' file works as it is. A mask row on a chromosome that only "
            "this file names must end within the length given here, and is "
            "then skipped.\n"
            "\n"
            "For BAM and CRAM input, the header decides which chromosomes a "
            "run has and how long they are. '--chr_siz' only checks: it never "
            "adds a chromosome, and never changes a track, a count, or a "
            "factor."
        ),
    )
    parser.add_argument(
        "--chr-siz",
        dest="chr_siz",
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-m",
        "--method",
        dest="method",
        choices=("qntl_nz", "frc_mdn_nz", "frc_avg_nz", "min_nz"),
        default="qntl_nz",
        help=(
            "Distribution method for '--mode dist' (default: '%(default)s'); "
            "refused otherwise.\n"
            "- qntl_nz: 'dep_min = Q_q({v_i : v_i > 0})'. See '--qntl_nz' for "
            "the selection rule.\n"
            "- frc_mdn_nz: 'dep_min = coef * median({v_i : v_i > 0})'.\n"
            "- frc_avg_nz: 'dep_min = coef * mean({v_i : v_i > 0})'.\n"
            "- min_nz: 'dep_min = coef * min({v_i : v_i > 0})'.\n"
            "After this statistic, '--floor' applies the lower bound."
        ),
    )
    parser.add_argument(
        "-qn",
        "--qntl_nz",
        dest="qntl_nz",
        type=float,
        default=1.0,
        help=(
            "Quantile percentage in '[0, 100]' for "
            "'--mode dist --method qntl_nz'; refused otherwise. For sorted "
            "filtered values and 'q = qntl_nz / 100', select "
            "'i = floor(q * (N - 1))', clamped to '[0, N - 1]' and then "
            "'dep_min = sorted_vals[i]' (default: %(default)s)."
        ),
    )
    parser.add_argument(
        "--qntl-nz",
        dest="qntl_nz",
        type=float,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-c",
        "--coef",
        dest="coef",
        type=float,
        default=None,
        help=(
            "Nonnegative coefficient for the 'frc_mdn_nz', 'frc_avg_nz', and "
            "'min_nz' distribution methods of '--mode dist'; refused "
            "otherwise. If omitted, defaults match 'compute_pseudo.py': 0.01 "
            "for 'frc_*' and 1.0 for 'min_nz'."
        ),
    )
    parser.add_argument(
        "-e",
        "--eps",
        dest="eps",
        type=float,
        default=0.0,
        help=(
            "Nonnegative zero tolerance for '--mode dist' (default: "
            "%(default)s); refused otherwise."
        ),
    )
    parser.add_argument(
        "-mn",
        "--mode_nz",
        dest="mode_nz",
        choices=("closed", "open", "off"),
        default="closed",
        help=(
            "Epsilon rule for '--mode dist'; refused otherwise. 'closed' "
            "drops 'abs(v_i) <= eps', 'open' drops 'abs(v_i) < eps', and "
            "'off' disables epsilon filtering. Positive-only filtering "
            "follows (default: '%(default)s')."
        ),
    )
    parser.add_argument(
        "--mode-nz",
        dest="mode_nz",
        choices=("closed", "open", "off"),
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-f",
        "--floor",
        dest="floor",
        type=float,
        default=0.0,
        help=(
            "Nonnegative lower bound applied after the raw '--mode dist' "
            "statistic as 'dep_min := max(dep_min, floor)' (default: "
            "%(default)s); refused with other modes."
        ),
    )

    parser.add_argument(
        "-sb",
        "--siz_bin",
        dest="siz_bin",
        type=int,
        default=10,
        help=(
            "Target signal-bin width in base pairs for 'frag' and 'norm'; it "
            "must be positive and smaller than '--siz_gen' (default: "
            "%(default)s). Refused with '--mode dist'."
        ),
    )
    parser.add_argument(
        "--siz-bin",
        dest="siz_bin",
        type=int,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-sg",
        "--siz_gen",
        dest="siz_gen",
        type=int,
        default=12157105,
        help=(
            "Positive effective genome size in base pairs for 'frag' and "
            "'norm' (default: %(default)s, appropriate for S. cerevisiae when "
            "retaining multi-mapping alignments). Refused with '--mode dist'. "
            "With '--fil_mask', give the size before the masked bases come "
            "off; the command takes them off itself."
        ),
    )
    parser.add_argument(
        "--siz-gen",
        dest="siz_gen",
        type=int,
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-fp",
        "--flags_pe",
        dest="flags_pe",
        type=str,
        default=None,
        help=(
            "Comma-separated SAM FLAGs for paired-end main alignments in "
            "'frag' BAM/CRAM input. Accepts decimal or hexadecimal values. "
            "With this option or '--flags_se', each record with a listed FLAG "
            "is counted in place of the fragments; this list is "
            "99,1123,163,1187 if only '--flags_se' is given. Refused with "
            "other modes, with BED input, and with '--fil_mask'."
        ),
    )
    parser.add_argument(
        "--flags-pe",
        dest="flags_pe",
        type=str,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-fs",
        "--flags_se",
        dest="flags_se",
        type=str,
        default=None,
        help=(
            "Comma-separated SAM FLAGs for single-end main alignments in "
            "'frag' BAM/CRAM input. Accepts decimal or hexadecimal values. "
            "With this option or '--flags_pe', each record with a listed FLAG "
            "is counted in place of the fragments; this list is "
            "0,16,1024,1040 if only '--flags_pe' is given. Refused with other "
            "modes, with BED input, and with '--fil_mask'."
        ),
    )
    parser.add_argument(
        "--flags-se",
        dest="flags_se",
        type=str,
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-dp",
        "--dp",
        dest="dp",
        type=int,
        default=None,
        help=(
            "Number of significant digits kept in each written value; unset, "
            "or 17 or more, writes each value in full (the shortest digits "
            "that read back exactly)."
        ),
    )

    argv_parse = sys.argv[1:] if argv is None else argv

    if not argv_parse:
        parser.print_help(sys.stderr)
        raise SystemExit(0)

    args = parser.parse_args(argv_parse)
    args.supplied = find_supplied(parser, argv_parse, args)

    return args


def _check_opts_mode(args: argparse.Namespace) -> None:
    """
    Refuse or warn about given options that the mode does not use.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed input-floor arguments, with 'supplied' from 'find_supplied()'.

    Raises
    ------
    InputError
        For the first given option that the mode refuses.

    Notes
    -----
    Per 'HELP.PARAMETER.APPLICABILITY', options that would change the result
    are refused, and supporting inputs are ignored with a warning and not
    passed on.
    """

    supplied = args.supplied
    now = f"'--mode {args.mode}'"

    if args.mode != "dist":
        check_opts_apply(supplied, "refuse", _OPTS_DIST, "'--mode dist'", now)

    if args.mode == "dist":
        check_opts_apply(
            supplied,
            "refuse",
            _OPTS_DIMS,
            "'--mode frag' or '--mode norm'",
            now,
        )

        if args.method == "qntl_nz":
            check_opts_apply(
                supplied,
                "refuse",
                {"coef": "--coef"},
                "'--method frc_mdn_nz', 'frc_avg_nz', or 'min_nz'",
                "'--method qntl_nz'",
            )
        else:
            check_opts_apply(
                supplied,
                "refuse",
                {"qntl_nz": "--qntl_nz"},
                "'--method qntl_nz'",
                f"'--method {args.method}'",
            )

        if args.mode_nz == "off":
            check_opts_apply(
                supplied,
                "refuse",
                {"eps": "--eps"},
                "'--mode_nz closed' or 'open'",
                "'--mode_nz off'",
            )

    if args.mode != "frag":
        check_opts_apply(supplied, "refuse", _OPTS_FLAGS, "'--mode frag'", now)
        check_opts_apply(supplied, "warn", _OPTS_THREADS, "'--mode frag'", now)

    _check_opts_mask(args, now)

    if args.mode == "norm" and args.fil_mask is None:
        check_opts_apply(
            supplied,
            "refuse",
            {"fil_in": "--fil_in"},
            "'--mode dist' or '--mode frag'",
            now,
        )
        check_opts_apply(
            supplied,
            "warn",
            _OPTS_INPUT,
            "'--mode dist' or '--mode frag'",
            now,
        )


def _check_opts_mask(args: argparse.Namespace, now: str) -> None:
    """
    Check the options of a mask against the mode and each other.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed input-floor arguments, whose 'chr_siz' becomes None without a
        mask.
    now : str
        The mode given, as an error names it.

    Raises
    ------
    InputError
        If an option of a mask cannot act, if a FLAG list is given with a mask,
        or if the mask or the chromosome sizes file is missing or not a file.
    """

    if args.fil_mask is None:
        check_opts_apply(
            args.supplied,
            "refuse",
            {"mode_mask": "--mode_mask"},
            "'--fil_mask'",
            "no mask",
        )
        check_opts_apply(
            args.supplied,
            "warn",
            {"chr_siz": "--chr_siz"},
            "'--fil_mask'",
            "no mask",
        )
        args.chr_siz = None

        return

    if args.mode == "dist":
        check_opts_apply(
            args.supplied,
            "refuse",
            _OPTS_MASK,
            "'--mode frag' or '--mode norm'",
            now,
        )

    if args.flags_pe or args.flags_se:
        raise InputError(
            "'--flags_pe' and '--flags_se' cannot be used with '--fil_mask', "
            "which acts on fragments and not on records of a FLAG; see issue "
            "#79.",
        )

    check_mask_paths(args.fil_mask, args.chr_siz)


def _check_threads(args: argparse.Namespace, fmt_nam: str) -> None:
    """
    Check the number of threads in 'frag', or warn that it does nothing.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed input-floor arguments, whose 'threads' becomes 1 where one
        thread reads the input.
    fmt_nam : str
        Canonical input format.

    Raises
    ------
    InputError
        If the number is used and is below 1.
    """

    if fmt_nam not in {"bam", "cram"}:
        now = f"{_FORMAT_LABELS[fmt_nam]} input"
    elif args.fil_in == "-":
        now = "'--fil_in -'"
    elif args.flags_pe or args.flags_se:
        now = "'--flags_pe' or '--flags_se'"
    else:
        validate_comparison(args.threads, "ge", 1, "threads", allow_none=False)

        return

    check_opts_apply(
        args.supplied,
        "warn",
        _OPTS_THREADS,
        "the fragments of a named BAM or CRAM file",
        now,
    )
    args.threads = 1


def _validate_data_arguments(args: argparse.Namespace) -> str:
    """
    Validate input format and mode-specific numeric arguments.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed input-floor arguments for distance or fragment mode.

    Returns
    -------
    fmt_nam : str
        Canonical input format.

    Raises
    ------
    FileNotFoundError
        If a named input path does not exist.
    InputFloorValidationError
        If the required input or its format is invalid.
    InputError
        If a numeric distance-mode argument is invalid.
    """

    if not args.fil_in:
        if args.fil_mask is not None:
            raise InputFloorValidationError(
                "Error: '--fil_in' is required with '--fil_mask'.",
            )

        raise InputFloorValidationError(
            "Error: '--fil_in' is required when '--mode dist' or "
            "'--mode frag'.",
        )

    fmt_nam = infer_input_format(args.fil_in, args.fmt_in)

    if args.fil_mask is not None and (
        args.fil_in == "-" or fmt_nam not in {"bam", "cram"}
    ):
        raise InputFloorValidationError(
            "Error: '--fil_mask' needs a named BAM or CRAM '--fil_in' (got "
            f"'{args.fil_in}'): its header says which chromosomes are masked, "
            "and BED rows can be pieces of fragments.",
        )

    label = f"{_FORMAT_LABELS[fmt_nam]} input"

    if args.fil_in != "-":
        check_opts_apply(
            args.supplied,
            "warn",
            {"fmt_in": "--fmt_in"},
            "'--fil_in -'",
            "a named '--fil_in' path",
        )
        args.fmt_in = None

    if fmt_nam != "cram":
        check_opts_apply(
            args.supplied,
            "warn",
            {"ref_fa": "--ref_fa"},
            "CRAM input",
            label,
        )
        args.ref_fa = None

    if args.mode == "frag" and fmt_nam == "bed":
        check_opts_apply(
            args.supplied,
            "refuse",
            _OPTS_FLAGS,
            "BAM or CRAM input",
            label,
        )

    if args.mode == "frag":
        _check_threads(args, fmt_nam)

    if fmt_nam in {"bam", "cram"}:
        check_opts_apply(
            args.supplied,
            "warn",
            {"skp_pfx": "--skp_pfx"},
            "BED or bedGraph input",
            label,
        )

    if args.mode == "dist":
        if fmt_nam != "bedGraph":
            if args.fil_in == "-":
                message = (
                    "Error: When '--fil_in -' is used with '--mode dist', "
                    "provide '--fmt_in bedGraph'."
                )
            else:
                message = (
                    f"Error: Unsupported file type for '--mode dist': "
                    f"'{args.fil_in}'. Provide bedGraph input ('.bedGraph', "
                    "optionally with '.gz')."
                )

            raise InputFloorValidationError(message)

        validate_comparison(args.floor, "ge", 0.0, "floor", allow_none=False)
        validate_comparison(args.eps, "ge", 0.0, "eps", allow_none=False)
        validate_comparison(args.coef, "ge", 0.0, "coef", allow_none=True)

        if args.method == "qntl_nz" and (
            not math.isfinite(args.qntl_nz) or not 0.0 <= args.qntl_nz <= 100.0
        ):
            raise InputFloorValidationError(
                "Error: '--qntl_nz' must be finite and in [0, 100].",
            )

    elif fmt_nam not in {"bam", "cram", "bed"}:
        if args.fil_in == "-":
            message = (
                "Error: When '--fil_in -' is used with '--mode frag', provide "
                "'--fmt_in {bam,cram,bed}'."
            )
        else:
            input_path = args.fil_in
            mode = "--mode frag"
            detail = f"Unsupported file type for '{mode}': '{input_path}'."
            message = f"Error: {detail} Provide bam, cram, or bed/bed.gz."

        raise InputFloorValidationError(message)

    if args.fil_in != "-":
        check_exists(
            args.fil_in,
            kind="file",
            label=fmt_nam.upper(),
        )

    _validate_cram_reference(fmt_nam, args.ref_fa)

    return fmt_nam


def _validate_input_floor_arguments(
    args: argparse.Namespace,
) -> tuple[str | None, str | None, str | None]:
    """
    Validate shared and mode-specific input-floor arguments.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed input-floor arguments.

    Returns
    -------
    fmt_nam, flags_pe, flags_se : tuple[
        str | None, str | None, str | None
    ]
        Canonical input format and raw paired- and single-end flag values.
    """

    _check_opts_mode(args)
    _validate_mode_dimensions(
        args.mode,
        args.siz_bin,
        args.siz_gen,
    )

    validate_comparison(args.dp, "ge", 1, "dp", allow_none=True)

    flags_pe = getattr(args, "flags_pe", None)
    flags_se = getattr(args, "flags_se", None)

    if args.mode == "norm" and args.fil_mask is None:
        fmt_nam = None
    else:
        fmt_nam = _validate_data_arguments(args)

    return fmt_nam, flags_pe, flags_se


def _parse_fragment_flags(
    args: argparse.Namespace,
    flags_pe: str | None,
    flags_se: str | None,
) -> tuple[set[int] | None, set[int] | None]:
    """
    Parse fragment-mode alignment flags and report ignored selections.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed input-floor arguments.
    flags_pe : str | None
        Raw paired-end flag selection.
    flags_se : str | None
        Raw single-end flag selection.

    Returns
    -------
    paired_flags, single_flags : tuple[set[int] | None, set[int] | None]
        Parsed paired- and single-end flag allowlists.
    """

    paired_flags = None
    single_flags = None

    if args.mode == "frag":
        if flags_pe:
            paired_flags = parse_flag_csv(flags_pe, "flags_pe")

        if flags_se:
            single_flags = parse_flag_csv(flags_se, "flags_se")

    return paired_flags, single_flags


def _print_input_floor_arguments(
    args: argparse.Namespace,
    paired_flags: set[int] | None,
    single_flags: set[int] | None,
    skp_pfx: tuple[str, ...],
) -> None:
    """
    Print the verbose input-floor argument banner.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed input-floor arguments.
    paired_flags : set[int] | None
        Parsed paired-end flag allowlist.
    single_flags : set[int] | None
        Parsed single-end flag allowlist.
    skp_pfx : tuple[str, ...]
        Parsed input-header prefixes.
    """

    if not args.verbose:
        return

    if paired_flags is None and single_flags is None:
        paired_flags_text = single_flags_text = "None (count fragments)"
    else:
        paired_flags_text = str(paired_flags or PAIRED_FLAGS)
        single_flags_text = str(single_flags or SINGLE_FLAGS)

    with redirect_stdout(sys.stderr):
        print("####################################")
        print("## Arguments: compute_input_floor ##")
        print("####################################")
        print("")
        print("--verbose")

        if args.mode == "frag":
            print(f"--threads {args.threads}")

        print(f"--mode {args.mode}")

        # Report only the options the mode and method use.
        if args.mode != "norm" or args.fil_mask is not None:
            print(f"--fil_in {args.fil_in}")

            if args.fmt_in is not None:
                print(f"--fmt_in {args.fmt_in}")

            if args.ref_fa is not None:
                print(f"--ref_fa {args.ref_fa}")

            print(f"--skp_pfx {skp_pfx}")

        if args.fil_mask is not None:
            print(f"--fil_mask {args.fil_mask}")
            print(f"--mode_mask {args.mode_mask}")

            if args.chr_siz is not None:
                print(f"--chr_siz {args.chr_siz}")

        if args.mode == "dist":
            print(f"--method {args.method}")

            if args.method == "qntl_nz":
                print(f"--qntl_nz {args.qntl_nz}")

            if args.method != "qntl_nz":
                print(f"--coef {args.coef}")

            print(f"--eps {args.eps}")
            print(f"--mode_nz {args.mode_nz}")
            print(f"--floor {args.floor}")
        else:
            print(f"--siz_bin {args.siz_bin}")
            print(f"--siz_gen {args.siz_gen}")

        if args.mode == "frag":
            print(f"--flags_pe {paired_flags_text}")
            print(f"--flags_se {single_flags_text}")

        print(f"--dp {'unset' if args.dp is None else args.dp}")
        print("")
        print("")


def _compute_input_floor_from_args(
    args: argparse.Namespace,
    paired_flags: set[int] | None,
    single_flags: set[int] | None,
    skp_pfx: tuple[str, ...],
) -> float:
    """
    Compute one input floor from validated command-line arguments.

    Parameters
    ----------
    args : argparse.Namespace
        Validated input-floor arguments.
    paired_flags : set[int] | None
        Parsed paired-end flag allowlist.
    single_flags : set[int] | None
        Parsed single-end flag allowlist.
    skp_pfx : tuple[str, ...]
        Parsed input-header prefixes.

    Returns
    -------
    floor : float
        Computed minimum input depth.
    """

    data_mode = args.mode != "norm" or args.fil_mask is not None

    return compute_input_floor(
        fil_in=args.fil_in if data_mode else "-",
        siz_bin=args.siz_bin,
        siz_gen=args.siz_gen,
        mode=args.mode,
        method=args.method,
        qntl_nz=args.qntl_nz,
        coef=args.coef,
        floor=args.floor,
        eps=args.eps,
        mode_nz=args.mode_nz,
        paired_flags=paired_flags,
        single_flags=single_flags,
        skp_pfx=skp_pfx,
        fmt_in=args.fmt_in if data_mode else None,
        ref_fa=args.ref_fa if data_mode else None,
        threads=args.threads if args.mode == "frag" else 1,
        fil_mask=args.fil_mask,
        mode_mask=args.mode_mask,
        chr_siz=args.chr_siz,
    )


@run_cli
def main(argv: list[str] | None = None) -> int:
    """
    Execute the primary control flow for the script.

    Parameters
    ----------
    argv : list[str] | None
        Arguments to parse. The process arguments are used by default.

    Returns
    -------
    status : int
        Zero on success, or 2, through '@run_cli', for an anticipated failure.

    Raises
    ------
    SystemExit
        For help or a parser rejection, which '@run_cli' passes through.

    Notes
    -----
    - Refuses '--flags_pe' and '--flags_se' with BED input, where they have no
      effect.
    - '@run_cli' prints an anticipated failure as one error line on stderr and
      exits quietly on a broken pipe.
    """

    args = parse_args(argv)

    (
        _fmt_nam,
        flags_pe,
        flags_se,
    ) = _validate_input_floor_arguments(args)

    skp_pfx = parse_skp_pfx(args.skp_pfx, default=DEF_SKP_PFX)

    if args.mode in {"frag", "norm"} and args.siz_bin > (0.5 * args.siz_gen):
        print(
            "Warning: 'siz_bin' is a large fraction of 'siz_gen'; 'dep_min' "
            "may be very large.",
            file=sys.stderr,
        )

    paired_flags, single_flags = _parse_fragment_flags(
        args,
        flags_pe,
        flags_se,
    )

    _print_input_floor_arguments(args, paired_flags, single_flags, skp_pfx)

    dep_min = _compute_input_floor_from_args(
        args,
        paired_flags,
        single_flags,
        skp_pfx,
    )

    if args.mode == "frag" and dep_min == 0:
        print(
            "Warning: No alignments counted in input; dep_min will be 0 in "
            "'frag' mode.",
            file=sys.stderr,
        )

    print(format_value(dep_min, args.dp))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
