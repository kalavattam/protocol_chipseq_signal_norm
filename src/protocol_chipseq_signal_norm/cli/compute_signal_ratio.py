#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: compute_signal_ratio.py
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
Compute per-bin ratios between two bedGraph tracks.

The CLI accepts input bedGraphs, output path, ratio method, scaling,
pseudocount, denominator floor, filtering, and formatting options. It writes a
bedGraph-like ratio track and, when requested, a finite-valued '.track' sidecar
suitable for genome browsers.

Examples
--------
python -m protocol_chipseq_signal_norm.cli.compute_signal_ratio \\
    --fil_A <file> --fil_B <file> --fil_out <file> [options]
"""

from __future__ import annotations

import argparse
import math
import signal
import sys
from collections.abc import Iterator
from contextlib import nullcontext, redirect_stdout, suppress
from typing import TextIO

from protocol_chipseq_signal_norm.utilities.utils_bdg import (
    check_grid_bin,
    check_size_bin,
    generate_name_track,
    key_bin,
    load_chromosome_sizes,
    validate_bounds_bdg,
)
from protocol_chipseq_signal_norm.utilities.utils_check import (
    InputError,
    check_bedgraph_path,
    check_exists,
    check_writable,
    validate_comparison,
    validate_output_path,
)
from protocol_chipseq_signal_norm.utilities.utils_cli import (
    CapArgumentParser,
    add_help_cap,
    check_opts_apply,
    find_supplied,
    run_cli,
    warn_as_note,
)
from protocol_chipseq_signal_norm.utilities.utils_format import format_value
from protocol_chipseq_signal_norm.utilities.utils_io import (
    DEF_SKP_PFX,
    iter_data_lines,
    open_in,
    open_out,
    parse_skp_pfx,
)
from protocol_chipseq_signal_norm.utilities.utils_mask import (
    check_same_mask,
    note_scl_fct,
    skip_status,
)

with suppress(AttributeError, ValueError):
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)

assert sys.version_info >= (3, 11), "Python >= 3.11 required."

# TODO: Continue strengthening bin-grid validation beyond quick upfront checks,
# while keeping default runtime practical for large bedGraph pairs.

# Restrict output to bedGraph filename extensions.
BEDGRAPH_FORMATS = ("bedGraph",)

# Map accepted `--method` values to canonical internal names.
# fmt: off
METHOD_CANON = {
    # Compute the ratio as A / B, on a linear scale rather than log2 scale.
    "linear": "linear",

    # Compute the log2 ratio as log2(A / B). Canonical names precede their
    # aliases, which sets the order the rendered choices show.
    "log2": "log2",
    "l2": "log2",

    # Compute the reciprocal linear ratio as B / A.
    "linear_r": "linear_r",

    # Compute the reciprocal log2 ratio as log2(B / A).
    "log2_r": "log2_r",
    "l2_r": "log2_r",
}
# fmt: on
METHOD_CHOICES = tuple(METHOD_CANON.keys())


def parse_pair(val: str, def_sec: float) -> tuple[float, float]:
    """
    Parse 'A' or 'A:B' into two floats.

    A missing second value uses the caller-supplied default.

    Parameters
    ----------
    val : str
        String, e.g., '2.0', '2.0:1.5', etc.
    def_sec : float
        Default for the second value when only 'A' is provided.

    Returns
    -------
    first, second : tuple[float, float]
        Tuple (A, B).

    Raises
    ------
    InputError
        If the string is not of the form 'A' or 'A:B' with numeric parts.
    """

    parts = val.split(":")

    if len(parts) == 1:
        try:
            return float(parts[0]), def_sec
        except ValueError as e:
            raise InputError("Expected number for 'A'.") from e

    if len(parts) == 2:
        try:
            return float(parts[0]), float(parts[1])
        except ValueError as e:
            raise InputError("Expected numeric 'A:B'.") from e

    raise InputError("Expected 'A' or 'A:B'.")


def calc_rat_bin(
    sig_a: float,
    sig_b: float,
    scl_a: float | None,
    scl_b: float | None,
    psc_a: float | None,
    psc_b: float | None,
    dep_min: float | None,
    log2: bool,
    recip: bool,
    skip_00: str | None,
    eps: float = 0.0,
) -> float | None:
    """
    Compute one optionally transformed 'A / B' ratio.

    Per-file scaling, pseudocounts, a denominator floor, logarithmic
    transformation, and reciprocal output are applied as requested.

    Parameters
    ----------
    sig_a : float
        First file (e.g., IP) signal for a bin (A).
    sig_b : float
        Second file (e.g., input) signal for a bin (B).
    scl_a : float | None
        Per-file multiplicative scale factor for A. If None or 1.0, treated as
        neutral.
    scl_b : float | None
        Per-file multiplicative scale factor for B. If None or 1.0, treated as
        neutral.
    psc_a : float | None
        Pseudocount added to A in unscaled track units, before any optional
        scaling. If None or 0.0, skipped.
    psc_b : float | None
        Pseudocount added to B in unscaled track units, before any optional
        scaling. If None or 0.0, skipped.
    dep_min : float | None
        Minimum allowed denominator after any optional pseudocount addition
        and/or scaling. If provided, 'B := max(B, dep_min)' to avoid extreme
        and undefined (e.g., 'n / 0') divisions.
    log2 : bool
        If True, return 'log2(A / B)'. If False, return linear 'A / B'.
    recip : bool
        If True, return the reciprocal of the computed ratio:
            - linear: '1 / (A / B)'
            - log2: '-log2(A / B)' (since 'log2(1 / x) = -log2(x)')
    skip_00 : str | None
        Optional zero-bin ('0 / 0' or 'ε / ε') drop stage. One of "pre_scale",
        "post_scale", or None.
            - "pre_scale": Compare the raw pair; a match drops the bin. Runs
                           before any optional pseudocount addition and/or
                           scaling.
            - "post_scale": Compare the scaled pair; a match drops the bin.
                            Scaling is applied here for the comparison only.
                            Runs before any optional pseudocount addition.
            - None: Do not drop '0 / 0' or 'ε / ε' bins.
    eps : float, default 0.0
        Tolerance (epsilon value: ε) for treating values as zero in the
        pre-pseudocount zero-zero check. Use 0.0 for exact-zero behavior,
        similar to what is done in deepTools. A tiny value can be used to
        ignore "float noise."

    Returns
    -------
    value : float | None
        The computed value: a linear ratio or log2 ratio, possibly
        reciprocated.

        May also return the following:
            - None: When 'skip_00' is specified and the bin is '0 / 0' or
                    'ε / ε'.
            - -inf: When 'log2' is requested and 'ratio == 0'.
            -  inf: When 'reciprocal' is requested on a zero linear ratio.
            -  nan: When the computation is undefined (e.g., negative ratio for
                    'log2', or 'B == 0' even after clamping).

        Caller skips writing the bin when a return value is None.

    Notes
    -----
    This function is defensive: domain issues are mapped to sentinel return
    values instead of exceptions. Specifically,
        - '0 / 0' (or 'ε / ε') bins may return None (i.e., when '--skip_00'
          applies).
        - denominator underflow after optional clamping yields 'float('nan')'.
        - with 'log2=True', 'ratio == 0' yields '-inf', and 'ratio < 0' yields
          'nan'.
        - with 'log2=False' and 'recip=True', 'ratio == 0' yields 'inf'.

    Callers should validate option domains (e.g., 'scl_fct > 0', 'eps >= 0')
    prior to calling. A TypeError may still propagate if non-numeric inputs are
    passed.

    Order of operations:
        1. Optionally skip zero-zero bins, in one of two modes:
             - 'pre_scale':  '|A| <= ε and |B| <= ε', the raw pair.
             - 'post_scale': '|sf_A × A| <= ε and |sf_B × B| <= ε', the scaled
                             pair. Scaling is applied here for the comparison
                             only.
           With 'ε = 0' the modes coincide; on non-negative input, 'pre_scale'
           matches deepTools 'bamCompare --skipZeroOverZero'.
        2. Optionally add pseudocounts in unscaled track units.
        3. Optionally scale each file, after optional pseudocount addition.
        4. Optionally clamp denominator by 'dep_min'.
        5. If the denominator is <= ε, treat the bin as undefined.
        6. Divide 'A / B'.
        7. Optionally perform log2 transformation.
        8. Optionally compute reciprocal of #6 (linear) or #7 (log2).
    """

    # Optionally skip an empty pair before any optional pseudocount addition
    # and/or scaling.
    if skip_00 == "pre_scale" and abs(sig_a) <= eps and abs(sig_b) <= eps:
        return None

    # Optionally skip an empty scaled pair. Scaling is applied here for the
    # comparison only and runs before any optional pseudocount addition.
    if skip_00 == "post_scale":
        tst_a = sig_a if (scl_a is None or scl_a == 1.0) else (scl_a * sig_a)
        tst_b = sig_b if (scl_b is None or scl_b == 1.0) else (scl_b * sig_b)

        if abs(tst_a) <= eps and abs(tst_b) <= eps:
            return None

    # Add non-neutral pseudocounts, in unscaled track units.
    num = sig_a if psc_a in (None, 0.0) else (sig_a + psc_a)
    den = sig_b if psc_b in (None, 0.0) else (sig_b + psc_b)

    # Apply non-neutral scale factors to the regularized values, which is
    # edgeR's order: 'addPriorCount' regularizes in count space then scales.
    if scl_a not in (None, 1.0):
        num *= scl_a

    if scl_b not in (None, 1.0):
        den *= scl_b

    # Clamp the denominator when a minimum was specified.
    if dep_min is not None and den < dep_min:
        den = dep_min

    # Treat an effectively zero denominator as undefined.
    if abs(den) <= eps:
        return float("nan")

    # Compute the ratio.
    ratio = num / den

    # Apply the optional log2 transformation.
    if log2:
        if ratio > 0.0:
            transformed = math.log2(ratio)
        elif ratio == 0.0:
            transformed = float("-inf")
        else:
            transformed = float("nan")

        # Apply the optional reciprocal in log space.
        return -transformed if recip else transformed

    # Apply the optional reciprocal in linear space.
    if recip:
        return (1.0 / ratio) if ratio != 0.0 else float("inf")

    return ratio


def _write_ratio_row(
    main_output: TextIO,
    track_output: TextIO | None,
    chrom: str,
    start: int,
    end: int,
    value: float | None,
    *,
    dp: int | None,
    drop_nonfinite: bool,
) -> None:
    """
    Write one main ratio row and its optional finite track row.

    Parameters
    ----------
    main_output : TextIO
        Writable main bedGraph handle.
    track_output : TextIO | None
        Optional writable finite-only track handle.
    chrom : str
        Chromosome or reference-sequence name.
    start : int
        Zero-based interval start.
    end : int
        Half-open interval end.
    value : float | None
        Computed ratio, or None for an omitted zero-zero bin.
    dp : int | None
        Significant digits kept in each finite value; 'None' writes each value
        in full.
    drop_nonfinite : bool
        Whether the main output omits non-finite values.
    """

    if value is None:
        return

    if drop_nonfinite and not math.isfinite(value):
        return

    rendered = format_value(value, dp)
    main_output.write(f"{chrom}\t{start}\t{end}\t{rendered}\n")

    if track_output is not None and math.isfinite(value):
        track_output.write(f"{chrom}\t{start}\t{end}\t{rendered}\n")


def _next_data_line(rows: Iterator[tuple[int, str]]) -> str:
    """
    Return the next data line stripped of whitespace, or '' at end of file.
    """

    item = next(rows, None)

    return "" if item is None else item[1].strip()


def _parse_ratio_row(
    line: str | None,
    *,
    ordinal: str,
    example: str,
) -> tuple[str, int, int, float] | None:
    """
    Parse and validate one ratio-input bedGraph row.

    Parameters
    ----------
    line : str | None
        Current data line, or None at end of stream.
    ordinal : str
        Public file label such as "first" or "second".
    example : str
        Public example label such as "IP" or "input".

    Returns
    -------
    row : tuple[str, int, int, float] | None
        Parsed chromosome, start, end, and value, or None at end of stream.

    Raises
    ------
    InputError
        If the row is incomplete, nonnumeric, or non-positive width.
    """

    if not line:
        return None

    fields = line.split()
    if len(fields) < 4:
        raise InputError(
            f"Malformed bedGraph line in {ordinal} file (e.g., {example}): "
            f"{line!r}",
        )

    try:
        chrom = fields[0]
        start = int(fields[1])
        end = int(fields[2])
        value = float(fields[3])
    except ValueError as exc:
        raise InputError(
            (
                f"Non-numeric start/end/signal in {ordinal}-file "
                f"(e.g., {example}) line: {line!r}"
            ),
        ) from exc

    if start >= end:
        raise InputError(
            f"Non-positive width in {ordinal}-file (e.g., {example}) line: "
            f"{line!r}",
        )

    return chrom, start, end, value


def comp_sig_rat(
    fil_a: str,
    fil_b: str,
    fil_out: str,
    scl_a: float,
    scl_b: float,
    psc_a: float,
    psc_b: float,
    dep_min: float | None,
    dp: int | None,
    log2: bool,
    recip: bool,
    skip_00: str | None,
    eps: float,
    track: bool,
    drp_nan: bool,
    skp_pfx: tuple[str, ...] = DEF_SKP_PFX,
    strict_bins: bool = False,
    chrom_sizes: dict[str, int] | None = None,
) -> None:
    """
    Stream ratios between two bedGraph tracks.

    Scaling, pseudocounts, denominator clamping, logarithmic transformation,
    and reciprocal output are applied as requested. The merge matches bins by
    chromosome and start coordinate.

    See module docstring for more details.

    Parameters
    ----------
    fil_a : str
        Path to first (e.g., IP) bedGraph file (can be gzipped; A).
    fil_b : str
        Path to second (e.g., input) bedGraph file (can be gzipped; B).
    fil_out : str
        Output file path (if '.gz' extension, gzip compression).
    scl_a : float
        Scale factor for A.
    scl_b : float
        Scale factor for B.
    psc_a : float
        Pseudocount added to A before scaling, in unscaled track units (0.0
        means no addition).
    psc_b : float
        Pseudocount added to B before scaling, in unscaled track units (0.0
        means no addition).
    dep_min : float | None
        Denominator clamp ("minimum input depth") to avoid extreme and/or
        erroneous division.
    dp : int | None
        Significant digits kept in each finite value; 'None' writes each value
        in full.
    log2 : bool
        If True, return 'log2(A / B)'. If False, return linear 'A / B'.
    recip : bool
        If True, return reciprocal of the final value:
            - linear path: '1 / (A / B)'
            - log2 path: '-log2(A / B)'
    skip_00 : str | None
        Optional zero-bin ('0 / 0' or 'ε / ε') drop stage. One of "pre_scale",
        "post_scale", or None.
            - "pre_scale": Compare the raw pair; a match drops the bin. Runs
                           before any optional pseudocount addition and/or
                           scaling.
            - "post_scale": Compare the scaled pair; a match drops the bin.
                            Scaling is applied here for the comparison only.
                            Runs before any optional pseudocount addition.
            - None: Do not drop '0 / 0' bins.
    eps : float
        Epsilon for zero tests used in the pre-optional-pseudocount '0 / 0'
        drop and for post-clamp denominator zero checks.
    track : bool
        If True, write a '.track' sidecar omitting non-finite values ('inf',
        '-inf', and 'nan').
    drp_nan : bool
        If True, omit non-finite values from the main output as well.
    skp_pfx : tuple[str, ...]
        Prefixes to skip as bedGraph header/meta lines.
    strict_bins : bool
        Whether to require identical chromosome/start/end grids.
    chrom_sizes : dict[str, int] | None
        Optional chromosome sizes used to validate input bounds.

    Raises
    ------
    FileNotFoundError
        If an input file or the output directory is missing.
    PermissionError
        If the output directory is not writable.
    InputError
        If the inputs were not made under the same mask; on malformed bedGraph
        lines, inconsistent bin sizes or grids, or bins outside the given
        chromosome sizes.
    ValueError
        If a path is '-' or 'dp' is below 1.
    OSError
        On I/O errors opening, reading, and/or writing files.

    Notes
    -----
    The standard bedGraph contains all computed ratios unless '--drp_nan' omits
    rows with non-finite values. Each value is written through 'format_value':
    in full, or to 'dp' significant digits, stripped of trailing zeros. When
    'track' is true, a '.track' sidecar excludes all non-finite values. Both
    files start with the mask status line of the inputs, if they have one.
    """

    if fil_a == "-" or fil_b == "-" or fil_out == "-":
        raise ValueError(
            "Dash input/output is no longer supported; provide real file "
            "paths for '--fil_A', '--fil_B', and '--fil_out'.",
        )

    status = check_same_mask([fil_a, fil_b])
    skp_pfx = skip_status(skp_pfx, status)

    if status is not None and dep_min is not None:
        print(
            "Note: '--dep_min' is used as given, and both tracks were made "
            "under a mask; a floor worked out without that mask does not "
            "allow for the bases it removed.",
            file=sys.stderr,
        )

    # A factor of 1, which is also the default, changes nothing.
    if scl_a != 1.0 or scl_b != 1.0:
        note_scl_fct(status)

    if chrom_sizes is not None:
        validate_bounds_bdg(
            fil_a,
            chrom_sizes,
            skp_pfx=skp_pfx,
            label="first file (file A)",
        )
        validate_bounds_bdg(
            fil_b,
            chrom_sizes,
            skp_pfx=skp_pfx,
            label="second file (file B)",
        )

    if strict_bins:
        check_grid_bin(fil_a=fil_a, fil_b=fil_b, skp_pfx=skp_pfx)
    else:
        check_size_bin(fil_a=fil_a, fil_b=fil_b, skp_pfx=skp_pfx)

    track_path = generate_name_track(fil_out) if track else None

    def calculate(sig_a: float, sig_b: float) -> float | None:
        """
        Calculate one row ratio with the configured transformations.
        """

        return calc_rat_bin(
            sig_a=sig_a,
            sig_b=sig_b,
            scl_a=scl_a,
            scl_b=scl_b,
            psc_a=psc_a,
            psc_b=psc_b,
            dep_min=dep_min,
            log2=log2,
            recip=recip,
            skip_00=skip_00,
            eps=eps,
        )

    with (
        open_in(fil_a) as opn_a,
        open_in(fil_b) as opn_b,
        open_out(fil_out) as f_out,
        open_out(track_path) if track else nullcontext() as track_handle,
    ):
        if status is not None:
            f_out.write(status.format_line())

            if track_handle is not None:
                track_handle.write(status.format_line())

        rows_a = iter_data_lines(opn_a, fil_a, skp_pfx)
        rows_b = iter_data_lines(opn_b, fil_b, skp_pfx)
        lin_a = _next_data_line(rows_a)
        lin_b = _next_data_line(rows_b)

        while lin_a or lin_b:
            row_a = _parse_ratio_row(
                lin_a,
                ordinal="first",
                example="IP",
            )
            row_b = _parse_ratio_row(
                lin_b,
                ordinal="second",
                example="input",
            )
            advance_a = False
            advance_b = False

            if row_a is not None and row_b is not None:
                chrom_a, start_a, end_a, signal_a = row_a
                chrom_b, start_b, end_b, signal_b = row_b
                key_a = key_bin(chrom_a, start_a)
                key_b = key_bin(chrom_b, start_b)

                if key_a == key_b:
                    output = (
                        chrom_a,
                        start_a,
                        end_a,
                        calculate(signal_a, signal_b),
                    )
                    advance_a = True
                    advance_b = True
                elif key_a < key_b:
                    output = (
                        chrom_a,
                        start_a,
                        end_a,
                        calculate(signal_a, 0.0),
                    )
                    advance_a = True
                else:
                    output = (
                        chrom_b,
                        start_b,
                        end_b,
                        calculate(0.0, signal_b),
                    )
                    advance_b = True
            elif row_a is not None:
                chrom_a, start_a, end_a, signal_a = row_a
                output = (
                    chrom_a,
                    start_a,
                    end_a,
                    calculate(signal_a, 0.0),
                )
                advance_a = True
            else:
                assert row_b is not None

                chrom_b, start_b, end_b, signal_b = row_b

                output = (
                    chrom_b,
                    start_b,
                    end_b,
                    calculate(0.0, signal_b),
                )
                advance_b = True

            _write_ratio_row(
                f_out,
                track_handle,
                *output,
                dp=dp,
                drop_nonfinite=drp_nan,
            )

            if advance_a:
                lin_a = _next_data_line(rows_a)

            if advance_b:
                lin_b = _next_data_line(rows_b)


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
        Parsed numerator, denominator, scaling, and output options.

    Raises
    ------
    SystemExit
        If argument parsing fails or help is requested.
    """

    parser = CapArgumentParser(
        description=(
            "Compute per-bin ratios between two bedGraphs [A (numerator) and "
            "B (denominator)] with optional per-file multiplicative scaling, "
            "pseudocount addition, 'dep_min' clamping (denominator "
            "thresholding, i.e., a divisor floor), log2 transformation, and "
            "reciprocal computation.\n"
            "\n"
            "Can assign an error tolerance (ε [an epsilon value]) for "
            "treating values (e.g., float noise) as zero. deepTools "
            "'bamCompare' has no ε of its own; the default here, 'ε = 0.0', "
            "is its behavior.\n"
            "\n"
            "Order of operations follows deepTools 'bamCompare' except that "
            "pseudocounts are added before scaling, where 'bamCompare' scales "
            "first:\n"
            "  1. Optionally skip zero-zero bins in one of two modes:\n"
            "     - 'pre_scale':  '|A| <= ε and |B| <= ε', the raw pair; a "
            "match drops the bin. Runs before any optional pseudocount "
            "addition and/or scaling.\n"
            "     - 'post_scale': '|sf_A × A| <= ε and |sf_B × B| <= ε', the "
            "scaled pair. Scaling is applied here for the comparison only. "
            "Runs before any optional pseudocount addition.\n"
            "     - With 'ε = 0' the modes coincide; on non-negative input, "
            "'pre_scale' matches deepTools 'bamCompare "
            "--skipZeroOverZero'.\n"
            "  2. Optionally add pseudocounts, in unscaled track units.\n"
            "  3. Optionally scale each file, after its pseudocount.\n"
            "  4. Optionally clamp divisor (denominator) by 'dep_min' (see "
            "below).\n"
            "  5. If the divisor (denominator) is <= ε, treat the bin as "
            "undefined.\n"
            "  6. Divide 'A / B'.\n"
            "  7. Optionally perform log2 transformation.\n"
            "  8. Optionally compute reciprocal of #6 (linear) or #7 (log2).\n"
            "\n"
            "(See module docstring for more details.)"
        ),
    )
    add_help_cap(parser)
    parser.add_argument(
        "-v",
        "--verbose",
        dest="verbose",
        action="store_true",
        default=False,
        help=(
            "Run script in verbose mode.\n"
            "\n"
        ),
    )

    parser.add_argument(
        "-fA",
        "--fil_A",
        dest="fil_A",
        default=None,
        type=str,
        help=(
            "First bedGraph input file, file A (e.g., IP). Supports plain "
            "text and '.gz'. A name ending in '.bdg' or '.bg' is refused; use "
            "'.bedGraph'.\n"
            "\n"
            "Files A and B must have been made under the same mask, or both "
            "without one, as the first line of a file from "
            "'compute_signal --fil_mask' says. The output then starts with "
            "that line.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--fil-A",
        dest="fil_A",
        type=str,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-fB",
        "--fil_B",
        dest="fil_B",
        default=None,
        type=str,
        help=(
            "Second bedGraph input file, file B (e.g., input). Supports plain "
            "text and '.gz'. A name ending in '.bdg' or '.bg' is refused; use "
            "'.bedGraph'.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--fil-B",
        dest="fil_B",
        type=str,
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-fo",
        "--fil_out",
        dest="fil_out",
        default=None,
        type=str,
        help=(
            "Output file path. The result is written as bedGraph, so the path "
            "must end in '.bedGraph', optionally followed by '.gz'.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--fil-out",
        dest="fil_out",
        type=str,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-cs",
        "--chr_siz",
        dest="chr_siz",
        default=None,
        help=(
            "Chromosome sizes file in UCSC-style TSV format used to validate "
            "input bedGraph interval bounds. This validation is independent "
            "of '--strict_bins'.\n"
            "\n"
            "For BAM and CRAM input, the header decides which chromosomes a "
            "run has and how long they are. '--chr_siz' only checks: it never "
            "adds a chromosome, and never changes a track, a count, or a "
            "factor.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--chr-siz",
        dest="chr_siz",
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-me",
        "--method",
        dest="method",
        choices=METHOD_CHOICES,
        default="linear",
        help=(
            "Ratio-computation subtype (default: '%(default)s').\n"
            "  - Linear method: 'linear', giving 'A / B'.\n"
            "  - Log2 method: 'log2' (alias 'l2'), giving 'log2(A / B)'.\n"
            "  - Reciprocal-linear method: 'linear_r', giving 'B / A'.\n"
            "  - Reciprocal-log2 method: 'log2_r' (alias 'l2_r'), giving "
            "'log2(B / A)'.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "-sf",
        "--scl_fct",
        dest="scl_fct",
        type=str,
        default=None,
        help=(
            "Scaling factor. Accepts a per-file spec 'A[:B]'. If only 'A' is "
            "given, 'B' defaults to 1.0.\n"
            "\n"
            "With tracks made under a mask, the factor must come from counts "
            "under the same mask. It is used as given, and a note names the "
            "digest of the mask to compare with that of the scaling-factor "
            "table.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--scl-fct",
        dest="scl_fct",
        type=str,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-ps",
        "--pseudo",
        dest="pseudo",
        type=str,
        default="0:0",
        help=(
            "Per-file pseudocount spec 'A:B' added in unscaled track units, "
            "before any optional scaling (default: %(default)s).\n"
            "\n"
            "Each pseudocount is added to its own track ('A' to file A, 'B' "
            "to file B) before that track's '--scl_fct' value is applied, if "
            "one is specified.\n"
            "\n"
            "Both values are required. A bare 'A' is refused, since it would "
            "leave file B unregularized; use 'A:A' for the same pseudocount "
            "on both tracks.\n"
            "\n"
            "The ordering follows edgeR: 'addPriorCount' regularizes in count "
            "space, then scales. Here the pseudocount is denominated in "
            "whatever units the track carries, which for the fractional "
            "signal types is not counts, so the prior is adapted from edgeR "
            "rather than reproduced.\n"
            "\n"
            "Note: This is primarily useful for log2-ratio methods, where it "
            "helps avoid undefined values such as 'log2(A / 0)'; for linear "
            "ratios, '--dep_min' may be preferable when the main concern is "
            "bounding low-depth extremes.\n"
            "\n"
            "Using '--pseudo' together with '--dep_min' is allowed, but "
            "usually makes low-depth stabilization harder to interpret.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "-dm",
        "--dep_min",
        dest="dep_min",
        type=float,
        default=None,
        help=(
            "Minimum allowed denominator threshold or \"clamp\" (i.e., "
            "\"minimum input depth\" as described in PMID 40364978). This is "
            "a \"floor\" ensuring denominators do not fall below this value.\n"
            "\n"
            "The 'dep_min' value is applied after any optional pseudocount "
            "addition and/or scaling ('B := max(B, dep_min)').\n"
            "\n"
            "With or without clamping, a zero-guard with ε ('--eps') is "
            "applied after this optional step in the order of operations; if "
            "'--dep_min <flt>' is specified, choose 'dep_min > ε'.\n"
            "\n"
            "With tracks made under a mask, the value is used as given, and a "
            "note says that it may not allow for the mask.\n"
            "\n"
            "Using '--dep_min' together with '--pseudo' is allowed, but "
            "usually makes low-depth stabilization harder to interpret.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--dep-min",
        dest="dep_min",
        type=float,
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-e",
        "--eps",
        dest="eps",
        type=float,
        default=0.0,
        help=(
            "Zero tolerance epsilon for zero checks: Values satisfying "
            "'|value| <= ε' are treated as zero (default: %(default)s).\n"
            "\n"
            "Applied in two places:\n"
            "  - '--skip_00':\n"
            "    + If '--skip_00 pre_scale', check raw values (before any "
            "optional pseudocount addition and/or scaling).\n"
            "    + If '--skip_00 post_scale', check scaled values (before any "
            "optional pseudocount addition).\n"
            "  - Denominator guard:\n"
            "    + If '|B| <= ε', then the bin is emitted as 'nan'.\n"
            "    + If optional denominator clamping is specified, the "
            "denominator guard takes place after that.\n"
            "\n"
            "Notes:\n"
            "  - With 'ε = 0.0', '--skip_00 pre_scale' and "
            "'--skip_00 post_scale' are equivalent.\n"
            "  - With 'ε > 0' and 'scaling != 1', '--skip_00 post_scale' "
            "interprets ε in scaled units (i.e., the same units that are "
            "divided).\n"
            "  - Ignored with a warning when '--dep_min' is above ε and "
            "'--skip_00' is not given, since the clamped denominator never "
            "reaches the guard.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "-s0",
        "--skip_00",
        dest="skip_00",
        choices=["pre_scale", "post_scale"],
        default=None,
        help=(
            "Skip rows where both compared values are zero. Values satisfying "
            "'|value| <= ε' are treated as zero for this check.\n"
            "  - '--skip_00 pre_scale':  Compare the raw pair; a match drops "
            "the row.\n"
            "  - '--skip_00 post_scale': Compare the scaled pair; a match "
            "drops the row. Scaling is applied here for the comparison only. "
            "Runs before any optional pseudocount addition; what continues is "
            "unscaled until #3, where the pseudocount is scaled with it.\n"
            "  - Omit entirely to disable the '0 / 0' (or 'ε / ε') drop.\n"
            "\n"
            "Notes:\n"
            "  - If not omitted, then 'pre_scale' and 'post_scale' modes are "
            "equivalent if 'ε = 0' or if no scaling is applied (i.e., "
            "'scl_A = scl_B = 1').\n"
            "  - With 'ε = 0', 'pre_scale' matches deepTools "
            "'bamCompare --skipZeroOverZero'. deepTools has no ε of its own, "
            "so 'ε > 0' has no counterpart there.\n"
            "  - Both modes are conjunctions, so an 'n / 0' bin is "
            "unaffected.\n"
            "  - On sparse input, which is what 'compute_signal' writes, a "
            "bin that is '0 / 0' is absent from both files and never reaches "
            "this check. The modes matter for dense input, such as coverage "
            "that writes explicit zero rows.\n"
            "  - Pseudocounts do not affect this check in either mode.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--skip-00",
        dest="skip_00",
        choices=["pre_scale", "post_scale"],
        help=argparse.SUPPRESS,
    )

    parser.add_argument(
        "-dn",
        "--drp_nan",
        dest="drp_nan",
        action="store_true",
        default=False,
        help=(
            "Drop non-finite values from main output. Values 'nan', 'inf', "
            "and '-inf' are skipped.\n"
            "\n"
            "Note: '--track' output will still drop 'inf', '-inf', and "
            "'nan'.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--drp-nan",
        dest="drp_nan",
        action="store_true",
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-tr",
        "--track",
        dest="track",
        action="store_true",
        default=False,
        help=(
            "Write a companion track file where rows with 'inf', '-inf', and "
            "'nan' values are excluded. The new file will have '.track' "
            "before the extension.\n"
            "\n"
            "Notes:\n"
            "  - This file is safe for use in genome browsers such as IGV.\n"
            "  - Needed only without a positive '--pseudo' on both tracks "
            "with '--eps' below it, which keeps every ratio finite.\n"
        ),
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
            "that read back exactly).\n"
            "\n"
        ),
    )
    parser.add_argument(
        "-sp",
        "--skp_pfx",
        dest="skp_pfx",
        type=str,
        default=",".join(DEF_SKP_PFX),
        help=(
            "Comma-separated list of header prefixes to skip in bedGraph "
            "headers/metadata; to disable skipping, pass an empty string "
            "(default: %(default)s).\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--skp-pfx",
        dest="skp_pfx",
        type=str,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-stn",
        "--strict_bins",
        dest="strict_bins",
        action="store_true",
        default=False,
        help=(
            "Require strict bin compatibility: both input bedGraphs must have "
            "the same ordered '(chrom, start, end)' grid across all data "
            "rows. Without this flag, only the first few paired rows are "
            "checked for equal bin width.\n"
            "\n"
        ),
    )
    parser.add_argument(
        "--strict-bins",
        dest="strict_bins",
        action="store_true",
        help=argparse.SUPPRESS,
    )

    argv_parse = sys.argv[1:] if argv is None else argv

    if not argv_parse:
        parser.print_help(sys.stderr)
        raise SystemExit(0)

    args = parser.parse_args(argv_parse)
    args.supplied = find_supplied(parser, argv_parse, args)

    return args


@run_cli
def main(argv: list[str] | None = None) -> int:
    """
    Execute the primary control flow for the script.

    Parameters
    ----------
    argv : list[str] | None
        Optional list of command-line arguments. When None (the default),
        'sys.argv[1:]' is used (the typical CLI entry point).

    Returns
    -------
    status : int
        Zero on success after writing the main bedGraph and optional '.track'
        sidecar, or 2, through '@run_cli', for invalid paths or numeric
        arguments, malformed inputs, incompatible bins, or read and write
        failures.

    Raises
    ------
    SystemExit
        For help or a parser rejection, which '@run_cli' passes through.

    Notes
    -----
    Verbose argument banners and human-readable failure diagnostics are written
    to stderr.
    """

    args = parse_args(argv)

    # A hidden hyphen spelling is a separate action, so argparse's own
    # 'required' check cannot see it. Require the value, not the action.
    for option, value in (
        ("--fil_A", args.fil_A),
        ("--fil_B", args.fil_B),
        ("--fil_out", args.fil_out),
    ):
        if value is None:
            raise SystemExit(f"{option!r} is required.")

    if args.fil_A == "-" or args.fil_B == "-":
        raise SystemExit(
            "Dash input is no longer supported; provide file paths for "
            "'--fil_A' and '--fil_B'.",
        )

    if args.fil_out == "-":
        raise SystemExit(
            "Dash output is no longer supported; provide a file path for "
            "'--fil_out'.",
        )

    check_bedgraph_path(args.fil_A)
    check_exists(args.fil_A, "file", "First file (A)")

    check_bedgraph_path(args.fil_B)
    check_exists(args.fil_B, "file", "Second file (B)")

    if args.chr_siz is not None:
        check_exists(args.chr_siz, "file", "chr.sizes file")
        chrom_sizes = load_chromosome_sizes(args.chr_siz)
    else:
        chrom_sizes = None

    with warn_as_note():
        fil_out, _, _ = validate_output_path(
            args.fil_out,
            BEDGRAPH_FORMATS,
        )

    check_writable(fil_out, kind="file")

    skp_pfx = parse_skp_pfx(args.skp_pfx, default=DEF_SKP_PFX)

    if args.scl_fct is not None:
        scl_a, scl_b = parse_pair(args.scl_fct, 1.0)
    else:
        scl_a, scl_b = 1.0, 1.0

    # A bare 'A' would regularize file A alone and leave file B's zero bins
    # undefined, so it is refused rather than read as 'A:0'.
    if ":" not in args.pseudo:
        raise InputError(
            "'--pseudo' needs 'A:B'; use 'A:A' for the same pseudocount on "
            "both tracks.",
        )

    psc_a, psc_b = parse_pair(args.pseudo, 0.0)

    if args.skip_00 not in {None, "pre_scale", "post_scale"}:
        raise SystemExit(
            (
                "Invalid '--skip_00'; expected None, 'pre_scale', or "
                "'post_scale'."
            ),
        )

    # The denominator is clamped to at least '--dep_min', so a minimum above
    # epsilon keeps it off the zero guard; without '--skip_00', epsilon acts
    # nowhere. An ignored value is not checked.
    if (
        args.dep_min is not None
        and args.skip_00 is None
        and args.dep_min > args.eps
    ):
        check_opts_apply(
            args.supplied,
            "warn",
            {"eps": "--eps"},
            "'--skip_00' or a '--dep_min' at or below it",
            "'--dep_min' above it and no '--skip_00'",
        )
        args.eps = 0.0

    for label, value in (("scl_fct:A", scl_a), ("scl_fct:B", scl_b)):
        validate_comparison(value, "gt", 0.0, label, allow_none=False)

    for label, value in (("pseudo:A", psc_a), ("pseudo:B", psc_b)):
        validate_comparison(value, "ge", 0.0, label, allow_none=False)

    validate_comparison(
        args.dep_min,
        "gt",
        0.0,
        "dep_min",
        allow_none=True,
    )
    validate_comparison(args.eps, "ge", 0.0, "eps", allow_none=False)
    validate_comparison(args.dp, "ge", 1, "dp", allow_none=True)

    requested_method = args.method
    args.method = METHOD_CANON[args.method]

    log2 = args.method in {"log2", "log2_r"}
    recip = args.method in {"linear_r", "log2_r"}

    if args.verbose and args.dep_min is not None and args.dep_min <= args.eps:
        # A clamp at or below epsilon does not prevent undefined ratios.
        print(
            f"Warning: 'dep_min' ({args.dep_min}) <= 'ε' ({args.eps}), so "
            "denominator guard will emit 'nan' whenever '|B| <= ε'. Consider "
            "choosing 'dep_min > ε'.",
            file=sys.stderr,
        )

    if (
        args.verbose
        and args.dep_min is not None
        and (psc_a > 0.0 or psc_b > 0.0)
    ):
        print(
            "Warning: Both '--dep_min' and '--pseudo' were supplied. This is "
            "allowed, but interpretability may be reduced because both "
            "arguments stabilize low-depth ratio behavior in different ways.",
            file=sys.stderr,
        )

    if (
        args.verbose
        and args.skip_00 is not None
        and (psc_a > 0.0 or psc_b > 0.0)
        and args.eps > 0.0
    ):
        print(
            "Warning: '--skip_00', '--eps', and non-zero '--pseudo' were all "
            "supplied. This is allowed, but note that the zero-zero skip is "
            "applied before pseudocount addition, so pseudocounts do not "
            "rescue bins dropped by '--skip_00'.",
            file=sys.stderr,
        )

    if args.verbose:
        with redirect_stdout(sys.stderr):
            print("##########################################")
            print("## Arguments for 'compute_signal_ratio' ##")
            print("##########################################")
            print("")

            print(f"--fil_A    {args.fil_A}")
            print(f"--fil_B    {args.fil_B}")
            print(f"--chr_siz {args.chr_siz}")
            print(f"--fil_out  {fil_out}")

            if requested_method != args.method:
                method_display = (
                    f"{requested_method}  (standardized internally to "
                    f"{args.method})"
                )

                print(f"--method   {method_display}")
            else:
                print(f"--method   {args.method}")

            if args.scl_fct is not None:
                print(f"--scl_fct {scl_a}:{scl_b}")

            print(f"--pseudo   {psc_a}:{psc_b}")

            if args.dep_min is not None:
                print(f"--dep_min  {args.dep_min}")

            if args.skip_00:
                print(f"--skip_00  {args.skip_00}")

            print(f"--eps      {args.eps}")

            if args.drp_nan:
                print("--drp_nan")

            print(f"--track    {args.track}")

            print(f"--dp       {'unset' if args.dp is None else args.dp}")
            print(f"--skp_pfx  {skp_pfx}")
            print(f"--strict_bins {args.strict_bins}")

            print("")
            print("")

    comp_sig_rat(
        fil_a=args.fil_A,
        fil_b=args.fil_B,
        fil_out=fil_out,
        scl_a=scl_a,
        scl_b=scl_b,
        psc_a=psc_a,
        psc_b=psc_b,
        dep_min=args.dep_min,
        dp=args.dp,
        log2=log2,
        recip=recip,
        skip_00=args.skip_00,
        eps=args.eps,
        track=args.track,
        drp_nan=args.drp_nan,
        skp_pfx=skp_pfx,
        strict_bins=args.strict_bins,
        chrom_sizes=chrom_sizes,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
