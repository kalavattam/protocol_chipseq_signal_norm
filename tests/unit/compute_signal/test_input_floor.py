#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_input_floor.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5, Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


import argparse
import hashlib
import inspect
import io
import re
import subprocess
import sys
from collections.abc import Callable
from itertools import pairwise
from pathlib import Path
from shutil import copyfile

import pytest

from protocol_chipseq_signal_norm.cli import (
    compute_input_floor as input_floor_module,
)
from protocol_chipseq_signal_norm.cli.compute_input_floor import (
    AlignmentReadError,
    FlagParseError,
    InputFloorError,
    InputFloorValidationError,
    _count_alignment_records,
    _count_bed_records,
    _validate_data_arguments,
    compute_input_floor,
    infer_input_format,
    main,
    parse_args,
    parse_flag_csv,
)
from protocol_chipseq_signal_norm.utilities import utils_frg
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_cli import (
    CapArgumentParser,
)
from protocol_chipseq_signal_norm.utilities.utils_frg import sum_frgs
from protocol_chipseq_signal_norm.utilities.utils_io import DEF_SKP_PFX
from protocol_chipseq_signal_norm.utilities.utils_mask import Mask

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "compute_signal"
BAM_SE = FIXTURES / "bam" / "se" / "tiny_se.bam"
CRAM_SE = FIXTURES / "cram" / "se" / "tiny_se.cram"
REFERENCE_FASTA = FIXTURES / "reference" / "tiny.fa"
BEDGRAPH_UNIT = ROOT / "tests" / "fixtures" / "bedgraph"

MIXED_CASE_FORMAT_HINTS = (
    ("bAm", "bam"),
    ("CrAm", "cram"),
    ("bEd", "bed"),
    ("bedGraph", "bedGraph"),
    ("bedgraph", "bedGraph"),
    ("BeDgRaPh", "bedGraph"),
)
DIST_DIMENSION_CASES = (
    (10, 100),
    (0, 100),
    (10, 0),
    (-1, 100),
    (10, -1),
    (100, 100),
    (101, 100),
    (51, 100),
)

# The error line from '@run_cli' starts with this.
ERROR_PREFIX = "error(compute_input_floor.py::main): "

INVALID_MODE_DIMENSION_CASES = (
    (0, 100, "Error: 'siz_bin' must be positive (got siz_bin=0).\n"),
    (10, 0, "Error: 'siz_gen' must be positive (got siz_gen=0).\n"),
    (-1, 100, "Error: 'siz_bin' must be positive (got siz_bin=-1).\n"),
    (10, -1, "Error: 'siz_gen' must be positive (got siz_gen=-1).\n"),
    (
        100,
        100,
        "Error: 'siz_bin' must be smaller than 'siz_gen' "
        "(got siz_bin=100, siz_gen=100).\n",
    ),
    (
        101,
        100,
        "Error: 'siz_bin' must be smaller than 'siz_gen' "
        "(got siz_bin=101, siz_gen=100).\n",
    ),
)


def test_parse_flag_csv_accepts_decimal_and_hex() -> None:
    assert parse_flag_csv("99, 0x400", "flags") == {99, 1024}


def test_parse_flag_csv_rejects_invalid_token() -> None:
    with pytest.raises(
        FlagParseError,
        match="Error: Invalid FLAG 'bad' in 'flags'",
    ):
        parse_flag_csv("99, bad", "flags")


def test_parse_flag_csv_rejects_an_out_of_range_flag() -> None:
    # The range check sits outside the 'try' around 'int()', whose 'except
    # ValueError' would otherwise replace this message.
    with pytest.raises(
        FlagParseError,
        match="Error: FLAG out of range \\(0..65535\\): 65536",
    ):
        parse_flag_csv("99, 65536", "flags")


def test_input_floor_errors_are_input_errors() -> None:
    assert issubclass(InputFloorError, InputError)


def test_parse_flag_csv_rejects_empty_list() -> None:
    with pytest.raises(
        FlagParseError,
        match="Error: No valid FLAGs parsed for 'flags'",
    ):
        parse_flag_csv(",", "flags")


def test_infer_input_format_recognizes_suffixes_and_stdin_hints() -> None:
    assert infer_input_format("x.bam") == "bam"
    assert infer_input_format("x.cram") == "cram"
    assert infer_input_format("x.bed.gz") == "bed"
    assert infer_input_format("x.bedGraph") == "bedGraph"
    assert infer_input_format("-", "cram") == "cram"
    assert infer_input_format("-", "bedGraph") == "bedGraph"
    assert infer_input_format("x.txt") == "other"


@pytest.mark.parametrize(
    ("hint", "expected"),
    MIXED_CASE_FORMAT_HINTS,
)
def test_input_format_hints_are_case_insensitive_and_canonical(
    hint: str,
    expected: str,
) -> None:
    assert infer_input_format("-", hint) == expected

    args = parse_args(
        [
            "--mode",
            "dist",
            "--fil_in",
            "-",
            "--fmt_in",
            hint,
        ],
    )

    assert args.fmt_in == expected


@pytest.mark.parametrize("hint", ("bdg", "BdG", "bg", "bG"))
def test_short_bedgraph_hints_are_refused(
    hint: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    message = f"Format '{hint}' is not accepted; use 'bedGraph'."

    with pytest.raises(InputError, match=message):
        infer_input_format("-", hint)

    with pytest.raises(SystemExit) as error:
        parse_args(["--mode", "dist", "--fil_in", "-", "--fmt_in", hint])

    assert error.value.code == 2
    assert message in capsys.readouterr().err


@pytest.mark.parametrize(
    ("path", "want"),
    (
        ("x.bdg", ".bedGraph"),
        ("x.BDG.gz", ".bedGraph.gz"),
        ("x.bg", ".bedGraph"),
        ("x.bg.gz", ".bedGraph.gz"),
    ),
)
def test_short_bedgraph_suffixes_are_refused(path: str, want: str) -> None:
    with pytest.raises(InputError, match=f"must end in '{want}'"):
        infer_input_format(path)


def test_named_path_format_inference_ignores_explicit_hint() -> None:
    assert infer_input_format("x.BAM", "BeDgRaPh") == "bam"
    assert infer_input_format("x.BEDGRAPH.GZ", "CrAm") == "bedGraph"


def test_compute_input_floor_accepts_mixed_case_direct_hint(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr("sys.stdin", io.StringIO())
    monkeypatch.setattr(
        input_floor_module,
        "iter_vals_bdg",
        lambda *args, **kwargs: iter([2.0]),
    )

    result = compute_input_floor(
        "-",
        10,
        100,
        mode="dist",
        fmt_in="BeDgRaPh",
    )

    assert result == 2.0


# Each distribution method on the ratio fixture with the floor it gave before
# the helpers began refusing parameters that cannot act. 'mode_nz' 'off' leaves
# no zero filtering for 'eps' to tune.
DIST_FLOORS = (
    ("frc_mdn_nz", "closed", 0.015),
    ("frc_avg_nz", "closed", 0.07 / 3),
    ("min_nz", "closed", 1.0),
    ("qntl_nz", "closed", 1.0),
    ("frc_mdn_nz", "off", 0.015),
)


@pytest.mark.parametrize(("method", "mode_nz", "expected"), DIST_FLOORS)
def test_dist_passes_its_helpers_only_settings_that_apply(
    method: str,
    mode_nz: str,
    expected: float,
) -> None:
    result = compute_input_floor(
        str(FIXTURES / "bedgraph" / "ratio_A.bedGraph"),
        10,
        100,
        mode="dist",
        method=method,
        mode_nz=mode_nz,
    )

    assert result == pytest.approx(expected)


def test_main_accepts_mixed_case_cli_hint(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr("sys.stdin", io.StringIO())
    monkeypatch.setattr(
        input_floor_module,
        "iter_vals_bdg",
        lambda *args, **kwargs: iter([2.0]),
    )

    status = main(
        [
            "--mode",
            "dist",
            "--fil_in",
            "-",
            "--fmt_in",
            "BeDgRaPh",
        ],
    )
    captured = capsys.readouterr()

    assert status == 0
    assert captured.out == "2\n"
    assert captured.err == ""


def test_help_uses_approved_applicability_wording(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as error:
        parse_args(["--help"])

    captured = capsys.readouterr()
    normalized_help = " ".join(captured.out.split())
    applicability = (
        "'frag' and 'norm' compute the fragment-normalization and "
        "normalized-coverage floors of the Dickson/siQ-ChIP and "
        "*Bio-protocol* workflows. Their floor is the mean per-bin input "
        "depth, which suits large, sparse genomes such as human and mouse but "
        "overwrites real depletion in small, dense genomes such as S. "
        "cerevisiae and S. pombe. 'dist' takes the floor from the input's own "
        "values and suits both."
    )

    assert error.value.code == 0
    assert applicability in normalized_help
    assert "- dist: Suits sparse and dense genomes alike." in captured.out
    assert "new analyses" not in captured.out
    assert "Retained to reproduce the legacy workflow." not in captured.out
    assert "legacy-reproducible" not in captured.out
    assert "The command returns one scalar 'dep_min'." in captured.out
    assert "PMF" not in captured.out
    assert "CDF" not in captured.out
    assert "probability mass function" not in captured.out
    assert "cumulative distribution function" not in captured.out


def test_help_shows_one_public_bedgraph_spelling(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as error:
        parse_args(["--help"])

    captured = capsys.readouterr()
    public_choices = "{bam,cram,bed,bedGraph}"
    public_choice_count = captured.out.count(public_choices)

    assert error.value.code == 0
    assert public_choice_count == 2
    assert "bedGraph,bedgraph" not in captured.out
    assert "bedgraph,bedGraph" not in captured.out


def test_help_examples_use_exact_bash_blocks(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as error:
        parse_args(["--help"])

    captured = capsys.readouterr()
    expected_examples = (
        "Examples\n"
        "--------\n"
        "  1. Compute a first-percentile floor from bedGraph values.\n"
        "    '''bash\n"
        "    compute_input_floor \\\n"
        "        --mode dist \\\n"
        "        --fil_in signal.bedGraph \\\n"
        "        --method qntl_nz \\\n"
        "        --qntl_nz 1\n"
        "    '''\n\n"
        "  2. Compute a normalized floor from explicit dimensions.\n"
        "    '''bash\n"
        "    compute_input_floor --mode norm --siz_bin 30 "
        "--siz_gen 12157105\n"
        "    '''\n"
    )

    assert error.value.code == 0
    assert captured.out.endswith(expected_examples)
    assert expected_examples.count("\\\n") == 4


def test_help_output_is_byte_exact(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as error:
        parse_args(["--help"])

    rendered = capsys.readouterr().out.encode()

    assert error.value.code == 0
    assert len(rendered) == 9604
    assert hashlib.sha256(rendered).hexdigest() == (
        "33cb8422aebc75ae00b449ff7018b7bf1f5b37e1bf26c5923c167fe8846eabbe"
    )


def _first_indivisible_unit(line: str) -> str:
    tokens = line.strip().split()
    unit = [tokens.pop(0)]
    quote_is_open = unit[0].count("'") % 2 == 1

    while quote_is_open:
        token = tokens.pop(0)
        unit.append(token)
        quote_is_open = token.count("'") % 2 == 0

    return " ".join(unit)


@pytest.mark.parametrize(
    ("option", "destination"),
    [
        ("--flags_pe", "flags_pe"),
        ("--flags-pe", "flags_pe"),
        ("--flags_se", "flags_se"),
        ("--flags-se", "flags_se"),
    ],
)
def test_flag_spellings_share_canonical_destinations(
    option: str,
    destination: str,
) -> None:
    args = parse_args([option, "99"])

    assert getattr(args, destination) == "99"


def test_help_displays_only_canonical_flag_spellings(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as error:
        parse_args(["--help"])

    help_text = capsys.readouterr().out

    assert error.value.code == 0
    assert "--flags_pe" in help_text
    assert "--flags_se" in help_text
    assert "--flags-pe" not in help_text
    assert "--flags-se" not in help_text


def test_help_uses_approved_semantic_cli_order(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as error:
        parse_args(["--help"])

    help_text = capsys.readouterr().out
    usage = help_text.split("\n\n", maxsplit=1)[0]
    options = (
        "\n"
        + help_text.split("Options\n-------\n", maxsplit=1)[1].split(
            "\nExamples\n",
            maxsplit=1,
        )[0]
    )
    usage_tokens = (
        "[--help]",
        "[--verbose]",
        "[--threads THREADS]",
        "[--mode {dist,frag,norm}]",
        "[--fil_in FIL_IN]",
        "[--fmt_in {bam,cram,bed,bedGraph}]",
        "[--ref_fa REF_FA]",
        "[--skp_pfx SKP_PFX]",
        "[--fil_mask FIL_MASK]",
        "[--mode_mask {clip}]",
        "[--chr_siz CHR_SIZ]",
        "[--method {qntl_nz,frc_mdn_nz,frc_avg_nz,min_nz}]",
        "[--qntl_nz QNTL_NZ]",
        "[--coef COEF]",
        "[--eps EPS]",
        "[--mode_nz {closed,open,off}]",
        "[--floor FLOOR]",
        "[--siz_bin SIZ_BIN]",
        "[--siz_gen SIZ_GEN]",
        "[--flags_pe FLAGS_PE]",
        "[--flags_se FLAGS_SE]",
        "[--dp DP]",
    )
    option_tokens = (
        "\n  -h, --help",
        "\n  -v, --verbose",
        "\n  -t, --threads THREADS",
        "\n  -md, --mode {dist,frag,norm}",
        "\n  -fi, --fil_in FIL_IN",
        "\n  -fmi, --fmt_in {bam,cram,bed,bedGraph}",
        "\n  -rf, --ref_fa REF_FA",
        "\n  -sp, --skp_pfx SKP_PFX",
        "\n  -fm, --fil_mask FIL_MASK",
        "\n  -mm, --mode_mask {clip}",
        "\n  -cs, --chr_siz CHR_SIZ",
        "\n  -m, --method {qntl_nz,frc_mdn_nz,frc_avg_nz,min_nz}",
        "\n  -qn, --qntl_nz QNTL_NZ",
        "\n  -c, --coef COEF",
        "\n  -e, --eps EPS",
        "\n  -mn, --mode_nz {closed,open,off}",
        "\n  -f, --floor FLOOR",
        "\n  -sb, --siz_bin SIZ_BIN",
        "\n  -sg, --siz_gen SIZ_GEN",
        "\n  -fp, --flags_pe FLAGS_PE",
        "\n  -fs, --flags_se FLAGS_SE",
        "\n  -dp, --dp DP",
    )

    assert error.value.code == 0
    assert [usage.index(token) for token in usage_tokens] == sorted(
        usage.index(token) for token in usage_tokens
    )
    assert [options.index(token) for token in option_tokens] == sorted(
        options.index(token) for token in option_tokens
    )


def test_verbose_argument_report_uses_applicable_semantic_order(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr("sys.stdin", io.StringIO())
    monkeypatch.setattr(
        input_floor_module,
        "iter_vals_bdg",
        lambda *args, **kwargs: iter([2.0]),
    )

    status = main(
        [
            "--verbose",
            "--mode",
            "dist",
            "--fil_in",
            "-",
            "--fmt_in",
            "BeDgRaPh",
            "--skp_pfx",
            "#",
        ],
    )
    captured = capsys.readouterr()
    reported_options = [
        line.split(maxsplit=1)[0]
        for line in captured.err.splitlines()
        if line.startswith("--")
    ]

    assert status == 0
    assert captured.out == "2\n"
    assert reported_options == [
        "--verbose",
        "--mode",
        "--fil_in",
        "--fmt_in",
        "--skp_pfx",
        "--method",
        "--qntl_nz",
        "--eps",
        "--mode_nz",
        "--floor",
        "--dp",
    ]


def test_callable_docstring_summary_matches_signature() -> None:
    docstring = inspect.getdoc(compute_input_floor)
    source = inspect.getsource(compute_input_floor)

    assert docstring is not None

    extended_summary = " ".join(
        docstring.split(
            "\n\nParameters\n----------",
            maxsplit=1,
        )[0].splitlines(),
    )

    assert (
        "The 'mode' parameter selects 'dist', 'frag', or 'norm'. 'frag' and "
        "'norm' compute the fragment-normalization and normalized-coverage "
        "floors of the Dickson/siQ-ChIP and *Bio-protocol* workflows, which "
        "suit large, sparse genomes but not small, dense ones; 'dist' takes "
        "the floor from the input distribution and suits both."
    ) in extended_summary
    assert docstring.index("The 'mode' parameter") < docstring.index(
        "Parameters\n----------",
    )

    parameter_section = docstring.split(
        "Parameters\n----------\n",
        maxsplit=1,
    )[1].split("\n\nReturns\n-------", maxsplit=1)[0]
    documented_parameters = re.findall(
        r"^([a-z_]+) : ",
        parameter_section,
        flags=re.MULTILINE,
    )
    signature_parameters = list(
        inspect.signature(compute_input_floor).parameters,
    )
    docstring_start = source.index('    """')
    docstring_end = source.index('    """', docstring_start + 7) + 7
    source_docstring = source[docstring_start:docstring_end]
    source_lines = source_docstring.splitlines()
    prose_paragraphs: list[list[str]] = [[source_lines[1]]]
    extended_start = source_lines.index(
        "    The 'mode' parameter selects 'dist', 'frag', or 'norm'. 'frag' "
        "and 'norm'",
    )
    parameters_start = source_lines.index("    Parameters")
    prose_paragraphs.append(
        source_lines[extended_start : parameters_start - 1],
    )
    description: list[str] = []

    for line in source_lines[parameters_start:]:
        if line.startswith("        "):
            description.append(line)
        elif description:
            prose_paragraphs.append(description)
            description = []

    assert not description
    assert len(prose_paragraphs) == 26

    for paragraph in prose_paragraphs:
        assert all(len(line) <= 79 for line in paragraph)

        for previous, continuation in pairwise(paragraph):
            first_unit = _first_indivisible_unit(continuation)

            assert len(previous) + 1 + len(first_unit) > 79

    assert documented_parameters == signature_parameters
    assert (
        "    fil_in : str\n"
        "        Input path. 'dist' accepts '.bedGraph', optionally with "
        "'.gz'; 'frag'\n"
        "        accepts 'bam', 'cram', 'bed', or 'bed.gz'; 'norm' ignores "
        "'fil_in'\n"
        "        without a mask and reads the header of a BAM or CRAM file "
        "with one. For\n"
        "        'dist' and 'frag', '-' reads standard input and requires "
        "'fmt_in'."
    ) in source_docstring
    assert len(docstring.encode()) == 4802
    assert hashlib.sha256(docstring.encode()).hexdigest() == (
        "40fd1b112df3a005cfa22f7f9432c2459c6293e0cacdd4e2c4566a201a38c7c8"
    )
    assert hashlib.sha256(
        " ".join(docstring.split()).encode(),
    ).hexdigest() == (
        "e2ddf616055b1fec43545af5ce689db3bf081c50f703350c860bfbb1d578ef9d"
    )
    assert hashlib.sha256((source_docstring + "\n").encode()).hexdigest() == (
        "19bed1985aa58faa889a9233b35e0266d807e17f491672f2d81ad5783d35a70e"
    )


def test_main_trims_noninformative_finite_output(
    capsys: pytest.CaptureFixture[str],
) -> None:
    bedgraph = BEDGRAPH_UNIT / "input_floor" / "one_bin_nonround.bedGraph"

    status = main(
        [
            "--mode",
            "dist",
            "--fil_in",
            str(bedgraph),
            "--dp",
            "4",
        ],
    )
    captured = capsys.readouterr()

    assert status == 0
    assert captured.out == "1.23\n"
    assert captured.err == ""


def test_main_renders_normalized_floor_with_bounded_precision(
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = main(
        [
            "--mode",
            "norm",
            "--siz_bin",
            "10",
            "--siz_gen",
            "100",
            "--dp",
            "4",
        ],
    )
    captured = capsys.readouterr()

    assert status == 0
    assert captured.out == "0.1111\n"
    assert captured.err == ""


def test_main_normalizes_negative_zero_output(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr(
        input_floor_module,
        "_compute_input_floor_from_args",
        lambda *args, **kwargs: -0.0,
    )

    status = main(
        [
            "--mode",
            "norm",
            "--siz_bin",
            "10",
            "--siz_gen",
            "100",
            "--dp",
            "2",
        ],
    )
    captured = capsys.readouterr()

    assert status == 0
    assert captured.out == "0\n"
    assert captured.err == ""


def test_count_aln_bed_refuses_a_blank_line_after_headers() -> None:
    path = BEDGRAPH_UNIT / "input_floor" / "headers_and_blanks.bed"

    with pytest.raises(AlignmentReadError) as caught:
        _count_bed_records(str(path), DEF_SKP_PFX)

    assert str(caught.value) == (
        f"line 4 in '{path}' is blank; blank lines are not allowed."
    )


def test_alignment_helpers_raise_specific_reusable_errors(
    tmp_path: Path,
) -> None:
    missing_bed = tmp_path / "missing.bed"
    missing_alignment = tmp_path / "missing.bam"

    with pytest.raises(AlignmentReadError, match="Cannot open bed file"):
        _count_bed_records(str(missing_bed), DEF_SKP_PFX)

    with pytest.raises(
        AlignmentReadError,
        match="Cannot process bam alignment",
    ):
        _count_alignment_records(
            str(missing_alignment),
            alignment_format="bam",
        )


def test_alignment_counting_supports_cram_without_an_index(
    tmp_path: Path,
) -> None:
    copied_cram = tmp_path / "tiny_se.cram"
    copyfile(CRAM_SE, copied_cram)

    cram_count = _count_alignment_records(
        str(CRAM_SE),
        alignment_format="cram",
        ref_fa=str(REFERENCE_FASTA),
    )
    unindexed_cram_count = _count_alignment_records(
        str(copied_cram),
        alignment_format="cram",
        ref_fa=str(REFERENCE_FASTA),
    )
    bam_count = _count_alignment_records(
        str(BAM_SE),
        alignment_format="bam",
    )

    assert cram_count == 2
    assert unindexed_cram_count == 2
    assert bam_count == 2


@pytest.mark.parametrize("form", ["bam", "cram"])
@pytest.mark.parametrize(
    ("layout", "n_frg", "n_flag"),
    [
        ("pe", 9, 10),
        ("se", 5, 5),
    ],
)
def test_alignment_counting_uses_fragments_unless_flags_are_given(
    form: str,
    layout: str,
    n_frg: int,
    n_flag: int,
) -> None:
    """
    The paired-end library holds a pair of each class of record.

    A FLAG list counts its pair of length 0 and its pair on two references, and
    not its pair of same-strand reads. The count of fragments does the reverse.
    Both hold its pair of length 1 and its normal pairs.
    """

    def count(**flags: set[int]) -> int:
        return _count_alignment_records(
            str(FIXTURES / form / layout / f"classes.{form}"),
            alignment_format=form,
            ref_fa=str(FIXTURES / "reference" / "classes.fa"),
            **flags,
        )

    assert count() == n_frg

    # The other list keeps its default, so either option gives the same count.
    assert count(paired_flags=input_floor_module.PAIRED_FLAGS) == n_flag
    assert count(single_flags=input_floor_module.SINGLE_FLAGS) == n_flag


@pytest.mark.parametrize("form", ["bam", "cram"])
@pytest.mark.parametrize("threads", ["1", "8"])
def test_main_gives_one_floor_for_every_number_of_threads(
    form: str,
    threads: str,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    counted = []

    def count(*args: object, **options: object) -> tuple[int, int]:
        counted.append(options["threads"])

        return sum_frgs(*args, **options)

    monkeypatch.setattr(utils_frg, "sum_frgs", count)

    argv = [
        "--threads",
        threads,
        "--mode",
        "frag",
        "--fil_in",
        str(FIXTURES / form / "pe" / f"classes.{form}"),
        "--siz_bin",
        "10",
        "--siz_gen",
        "100",
    ]

    if form == "cram":
        argv += ["--ref_fa", str(FIXTURES / "reference" / "classes.fa")]

    assert main(argv) == 0
    assert capsys.readouterr() == ("1\n", "")
    assert counted == [int(threads)]


@pytest.mark.parametrize("form", ["bam", "cram"])
def test_main_counts_the_fragments_of_standard_input(form: str) -> None:
    path = FIXTURES / form / "pe" / f"classes.{form}"
    options = ["--mode", "frag", "--siz_bin", "10", "--siz_gen", "100"]

    if form == "cram":
        options += ["--ref_fa", str(FIXTURES / "reference" / "classes.fa")]

    with path.open("rb") as stream:
        done = subprocess.run(
            [
                sys.executable,
                "-m",
                "protocol_chipseq_signal_norm.cli.compute_input_floor",
                *options,
                "--fil_in",
                "-",
                "--fmt_in",
                form,
            ],
            stdin=stream,
            capture_output=True,
            text=True,
            check=False,
        )

    # HTSlib notes on standard error that a CRAM stream has no index.
    assert (done.returncode, done.stdout) == (0, "1\n")


def test_cram_reference_validation_preserves_anticipated_errors(
    tmp_path: Path,
) -> None:
    arguments = (
        str(CRAM_SE),
        10,
        100,
    )

    with pytest.raises(
        InputFloorValidationError,
        match="CRAM input requires '--ref_fa'",
    ):
        compute_input_floor(*arguments, mode="frag")

    missing_reference = tmp_path / "missing.fa"

    with pytest.raises(
        InputFloorValidationError,
        match="Error: Reference FASTA not found:",
    ):
        compute_input_floor(
            *arguments,
            mode="frag",
            ref_fa=str(missing_reference),
        )


def test_cram_stdin_hint_reaches_reader_as_resolved_format(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    observed: dict[str, object] = {}

    def count_records(
        fil_aln: str,
        paired_flags: set[int] | None = None,
        single_flags: set[int] | None = None,
        *,
        alignment_format: str,
        ref_fa: str | None = None,
        threads: int = 1,
        mask: Mask | None = None,
    ) -> int:
        observed.update(
            {
                "fil_aln": fil_aln,
                "paired_flags": paired_flags,
                "single_flags": single_flags,
                "alignment_format": alignment_format,
                "ref_fa": ref_fa,
                "threads": threads,
                "mask": mask,
            },
        )

        return 2

    monkeypatch.setattr(
        input_floor_module,
        "_count_alignment_records",
        count_records,
    )

    result = compute_input_floor(
        "-",
        10,
        100,
        mode="frag",
        fmt_in="cram",
        ref_fa=str(REFERENCE_FASTA),
        threads=4,
    )

    assert result == pytest.approx(2 / 9)
    assert observed == {
        "fil_aln": "-",
        "paired_flags": None,
        "single_flags": None,
        "alignment_format": "cram",
        "ref_fa": str(REFERENCE_FASTA),
        "threads": 4,
        "mask": None,
    }


def test_data_validation_raises_without_owning_process_exit() -> None:
    args = parse_args(["--mode", "dist"])

    with pytest.raises(
        InputFloorValidationError,
        match="'--fil_in' is required",
    ):
        _validate_data_arguments(args)


def test_compute_input_floor_norm_and_dist_modes() -> None:
    bdg = BEDGRAPH_UNIT / "input_floor" / "five_bins.bedGraph"

    normalized_floor = compute_input_floor("-", 10, 100, mode="norm")

    observed_floor = compute_input_floor(
        str(bdg),
        10,
        100,
        mode="dist",
        method="qntl_nz",
        qntl_nz=50,
    )

    assert normalized_floor == pytest.approx(1 / 9)
    assert observed_floor == 2.0


@pytest.mark.parametrize(
    ("siz_bin", "siz_gen"),
    DIST_DIMENSION_CASES,
)
def test_compute_input_floor_dist_ignores_all_dimension_cases(
    siz_bin: int,
    siz_gen: int,
) -> None:
    bedgraph = BEDGRAPH_UNIT / "input_floor" / "one_bin_2.bedGraph"

    result = compute_input_floor(
        str(bedgraph),
        siz_bin,
        siz_gen,
        mode="dist",
    )

    assert result == 2.0


@pytest.mark.parametrize("mode", ("frag", "norm"))
@pytest.mark.parametrize(
    ("siz_bin", "siz_gen", "error_text"),
    INVALID_MODE_DIMENSION_CASES,
)
def test_compute_input_floor_frag_and_norm_reject_invalid_dimensions(
    mode: str,
    siz_bin: int,
    siz_gen: int,
    error_text: str,
) -> None:
    with pytest.raises(
        InputFloorValidationError,
        match=re.escape(error_text.rstrip()),
    ):
        compute_input_floor(
            "-",
            siz_bin,
            siz_gen,
            mode=mode,
        )


@pytest.mark.parametrize("mode", ("frag", "norm"))
def test_compute_input_floor_frag_and_norm_accept_large_fraction(
    mode: str,
) -> None:
    bed = BEDGRAPH_UNIT / "input_floor" / "one_interval.bed"
    input_path = str(bed) if mode == "frag" else "-"

    result = compute_input_floor(
        input_path,
        51,
        100,
        mode=mode,
    )

    assert result == pytest.approx(51 / 49)


def test_main_preserves_flag_error_diagnostic_and_status(
    capsys: pytest.CaptureFixture[str],
) -> None:
    # FLAGs apply to BAM or CRAM input; with BED they are refused unchecked.
    status = main(
        [
            "--mode",
            "frag",
            "--fil_in",
            str(BAM_SE),
            "--flags_pe",
            "bad",
        ],
    )

    assert status == 2
    assert capsys.readouterr().err == ERROR_PREFIX + (
        "Error: Invalid FLAG 'bad' in 'flags_pe'. Use decimal (e.g., 99) or "
        "hex (e.g., 0x63).\n"
    )


def test_main_refuses_a_malformed_bedgraph_line_with_its_diagnostic(
    capsys: pytest.CaptureFixture[str],
) -> None:
    bedgraph = BEDGRAPH_UNIT / "input_floor" / "bad_value.bedGraph"

    status = main(["--mode", "dist", "--fil_in", str(bedgraph)])

    assert status == 2
    assert capsys.readouterr().err == ERROR_PREFIX + (
        f"Error: Malformed bedGraph line 2 in '{bedgraph}': value 'abc' is "
        "not a number.\n"
    )


def test_main_translates_data_validation_error_to_diagnostic_and_status(
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = main(["--mode", "dist"])

    assert status == 2
    assert capsys.readouterr().err == ERROR_PREFIX + (
        "Error: '--fil_in' is required when '--mode dist' or '--mode frag'.\n"
    )


def test_main_counts_reference_backed_cram(
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = main(
        [
            "--mode",
            "frag",
            "--fil_in",
            str(CRAM_SE),
            "--ref_fa",
            str(REFERENCE_FASTA),
            "--siz_bin",
            "10",
            "--siz_gen",
            "100",
        ],
    )
    captured = capsys.readouterr()

    assert status == 0
    assert float(captured.out) == pytest.approx(2 / 9)
    assert captured.err == ""


def test_main_reports_missing_cram_reference_as_anticipated_error(
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = main(
        [
            "--mode",
            "frag",
            "--fil_in",
            str(CRAM_SE),
        ],
    )

    assert status == 2
    assert capsys.readouterr().err == ERROR_PREFIX + (
        "Error: CRAM input requires '--ref_fa' for reference-backed "
        "decoding.\n"
    )


@pytest.mark.parametrize(
    ("siz_bin", "siz_gen"),
    DIST_DIMENSION_CASES,
)
def test_main_dist_refuses_dimension_options(
    siz_bin: int,
    siz_gen: int,
    run_refused: Callable[..., str],
) -> None:
    bedgraph = BEDGRAPH_UNIT / "input_floor" / "one_bin_2.bedGraph"

    # Refused before the values are checked, so any pair is refused by name.
    error = run_refused(
        main,
        [
            "--mode",
            "dist",
            "--fil_in",
            str(bedgraph),
            "--siz_bin",
            str(siz_bin),
            "--siz_gen",
            str(siz_gen),
        ],
    )

    assert error == (
        "'--siz_bin' is for '--mode frag' or '--mode norm'; it has no effect "
        "with '--mode dist'."
    )


@pytest.mark.parametrize("mode", ("frag", "norm"))
@pytest.mark.parametrize(
    ("siz_bin", "siz_gen", "error_text"),
    INVALID_MODE_DIMENSION_CASES,
)
def test_main_frag_and_norm_reject_invalid_dimensions(
    capsys: pytest.CaptureFixture[str],
    mode: str,
    siz_bin: int,
    siz_gen: int,
    error_text: str,
) -> None:
    bed = BEDGRAPH_UNIT / "input_floor" / "one_interval.bed"
    arguments = [
        "--mode",
        mode,
        "--siz_bin",
        str(siz_bin),
        "--siz_gen",
        str(siz_gen),
    ]

    if mode == "frag":
        arguments.extend(["--fil_in", str(bed)])

    status = main(arguments)
    captured = capsys.readouterr()

    assert status == 2
    assert captured.out == ""
    assert captured.err == ERROR_PREFIX + error_text


@pytest.mark.parametrize("mode", ("frag", "norm"))
def test_main_frag_and_norm_warn_and_succeed_for_large_fraction(
    capsys: pytest.CaptureFixture[str],
    mode: str,
) -> None:
    bed = BEDGRAPH_UNIT / "input_floor" / "one_interval.bed"
    arguments = [
        "--mode",
        mode,
        "--siz_bin",
        "51",
        "--siz_gen",
        "100",
        "--dp",
        "4",
    ]

    if mode == "frag":
        arguments.extend(["--fil_in", str(bed)])

    status = main(arguments)
    captured = capsys.readouterr()

    assert status == 0
    assert captured.out == "1.041\n"
    assert captured.err == (
        "Warning: 'siz_bin' is a large fraction of 'siz_gen'; 'dep_min' may "
        "be very large.\n"
    )


def test_parse_args_binds_unsupplied_fragment_flags_to_none() -> None:
    """
    Unsupplied '--flags_pe' and '--flags_se' are None, not absent.

    'CapArgumentParser' sets 'argument_default=argparse.SUPPRESS', so each
    needs an explicit 'default=None'. The value stays None rather than carrying
    the documented flag sets, because 'PAIRED_FLAGS' and 'SINGLE_FLAGS' apply
    only under '--mode frag' and because '_parse_fragment_flags' reports an
    ignored selection from truthiness: a bound literal would warn on every run
    in every other mode.
    """

    args = parse_args(["--fil_in", "input.bam"])

    assert args.flags_pe is None
    assert args.flags_se is None


def test_hidden_fragment_flag_aliases_still_bind() -> None:
    """
    The hidden aliases share a 'dest' and declare no default of their own.

    'argparse' binds the declared default from whichever action carries one, so
    the alias keeps working without restating it.
    """

    args = parse_args(["--fil_in", "input.bam", "--flags-pe", "99"])

    assert args.flags_pe == "99"
    assert args.flags_se is None


# The fragment-flag help spells its defaults as literals because '%(default)s'
# would render None: the argparse default is None, and 'PAIRED_FLAGS' and
# 'SINGLE_FLAGS' are substituted downstream by 'compute_input_floor'. Nothing
# else ties the prose to the constants.
FLAG_DEFAULT_HELP = (
    pytest.param("--flags_pe", "PAIRED_FLAGS", id="flags_pe"),
    pytest.param("--flags_se", "SINGLE_FLAGS", id="flags_se"),
)


@pytest.mark.parametrize(("option", "constant"), FLAG_DEFAULT_HELP)
def test_fragment_flag_help_names_the_applied_default(
    option: str,
    constant: str,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    The documented FLAGs must be exactly the ones the code substitutes.

    Membership is asserted rather than rendered order, which groups each FLAG
    with its duplicate-marked counterpart instead of sorting. A help string
    that stops naming a default fails on the missing marker rather than passing
    on an empty comparison.
    """

    parser_type = input_floor_module.CapArgumentParser
    captured: dict[str, object] = {}

    def capture_parser(*args: object, **kwargs: object) -> object:
        parser = parser_type(*args, **kwargs)
        captured["parser"] = parser

        return parser

    monkeypatch.setattr(
        input_floor_module, "CapArgumentParser", capture_parser
    )
    parse_args(["--fil_in", "input.bam"])
    actions = getattr(captured["parser"], "_actions")
    flag_action = next(
        action for action in actions if option in action.option_strings
    )
    listed = re.search(r"this list is ([0-9,]+) if only", flag_action.help)

    assert listed is not None

    documented = {int(token) for token in listed[1].split(",")}

    assert documented == getattr(input_floor_module, constant)


# Hidden hyphen aliases are separate 'add_argument' calls that must restate the
# primary's 'type', 'choices', and action; argparse enforces none of that. Each
# pair is exercised below, and a completeness guard fails when an alias reaches
# the parser without a row here.
HYPHEN_ALIASES = (
    pytest.param("--chr_siz", "--chr-siz", "value", id="chr_siz"),
    pytest.param("--fil_in", "--fil-in", "value", id="fil_in"),
    pytest.param("--fil_mask", "--fil-mask", "value", id="fil_mask"),
    pytest.param("--flags_pe", "--flags-pe", "value", id="flags_pe"),
    pytest.param("--flags_se", "--flags-se", "value", id="flags_se"),
    pytest.param("--fmt_in", "--fmt-in", "bam", id="fmt_in"),
    pytest.param("--mode_mask", "--mode-mask", "clip", id="mode_mask"),
    pytest.param("--mode_nz", "--mode-nz", "closed", id="mode_nz"),
    pytest.param("--qntl_nz", "--qntl-nz", "0.5", id="qntl_nz"),
    pytest.param("--ref_fa", "--ref-fa", "value", id="ref_fa"),
    pytest.param("--siz_bin", "--siz-bin", "7", id="siz_bin"),
    pytest.param("--siz_gen", "--siz-gen", "7", id="siz_gen"),
    pytest.param("--skp_pfx", "--skp-pfx", "value", id="skp_pfx"),
)


def _alias_parser() -> argparse.ArgumentParser:
    """
    Return the parser built by the module under test.
    """

    captured: dict[str, argparse.ArgumentParser] = {}
    original = CapArgumentParser.parse_args

    def capture(
        self: CapArgumentParser,
        *args: object,
        **kwargs: object,
    ) -> None:
        captured["parser"] = self

        raise SystemExit(0)

    CapArgumentParser.parse_args = capture

    try:
        parse_args(["--mode", "frag", "--fil_in", "-"])
    except SystemExit:
        pass
    finally:
        CapArgumentParser.parse_args = original

    return captured["parser"]


def _registered_hyphen_aliases() -> set[str]:
    """
    Return hidden hyphen spellings that alias a visible option.

    A hidden *option* may also carry a hyphen spelling; those are excluded, as
    they alias nothing the user can see.
    """

    parser = _alias_parser()
    visible = {
        action.dest
        for action in parser._actions
        if action.help is not argparse.SUPPRESS
    }

    return {
        option
        for action in parser._actions
        if action.help is argparse.SUPPRESS and action.dest in visible
        for option in action.option_strings
        if option.startswith("--") and "_" not in option
    }


@pytest.mark.parametrize(("primary", "alias", "value"), HYPHEN_ALIASES)
def test_hidden_hyphen_alias_matches_its_primary(
    primary: str,
    alias: str,
    value: str | None,
) -> None:
    """
    Each hidden hyphen alias parses to the primary's value and type.
    """

    base = list(["--mode", "frag", "--fil_in", "-"])
    supplied = [primary] if value is None else [primary, value]
    aliased = [alias] if value is None else [alias, value]
    destination = primary.lstrip("-")

    from_primary = getattr(parse_args(base + supplied), destination)
    from_alias = getattr(parse_args(base + aliased), destination)

    assert from_primary == from_alias
    assert type(from_primary) is type(from_alias)


def test_every_hidden_hyphen_alias_is_covered() -> None:
    """
    No hidden hyphen alias may exist without a row in 'HYPHEN_ALIASES'.
    """

    covered = {row.values[1] for row in HYPHEN_ALIASES}
    registered = _registered_hyphen_aliases()

    assert registered == covered


def test_hidden_hyphen_aliases_stay_out_of_rendered_help(
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    Hidden aliases remain usable but are never advertised in help.
    """

    with pytest.raises(SystemExit):
        parse_args(["--help"])

    rendered = capsys.readouterr().out
    registered = _registered_hyphen_aliases()

    for alias in registered:
        assert alias not in rendered
