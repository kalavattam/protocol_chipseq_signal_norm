#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_input_errors.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Test which refusals in the commands are 'InputError' and which are bugs.

Under 'PY.ERROR.EXIT', a refusal that a user's input can reach raises
'InputError', and one that only a mistake in the package can reach raises a
plain 'ValueError'. Refusals that a command's own test file already covers are
asserted there.
"""

from __future__ import annotations

import io
import sys
from argparse import Namespace
from collections.abc import Callable
from contextlib import nullcontext
from pathlib import Path

import numpy as np
import pysam
import pytest

from protocol_chipseq_signal_norm.cli import (
    add_coeffs_namespaced,
    calculate_scaling_factor_siqchip,
    calculate_scaling_factor_spike,
    compute_input_floor,
    compute_pseudo,
    compute_pseudo_deeptools,
    compute_signal,
    compute_signal_ratio,
    merge_bins_bdg,
    parse_metadata_siqchip,
    relativize_scaling_factors,
)
from protocol_chipseq_signal_norm.utilities.utils_check import InputError

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures"
SIGNAL = FIXTURES / "compute_signal"
BAM = str(SIGNAL / "bam" / "se" / "tiny_se.bam")
BAM_BAD_BYTE = str(SIGNAL / "bam" / "bad_byte" / "header.bam")
BAM_NO_INDEX = str(SIGNAL / "bam" / "no_index" / "tiny_se.bam")
CRAM = str(SIGNAL / "cram" / "se" / "tiny_se.cram")
BDG = str(SIGNAL / "bedgraph" / "ratio_A.bedGraph")
BED = str(FIXTURES / "bedgraph" / "input_floor" / "one_interval.bed")

SIQCHIP = [
    *("--mass_ip", "1", "--mass_in", "1", "--vol_all", "10", "--vol_in", "1"),
    *("--len_ip", "1", "--len_in", "1"),
]
SPIKE = [
    *("--main_ip", "5", "--spike_ip", "5", "--main_in", "5"),
    *("--spike_in", "5"),
]

SIQCHIP_DEPTHS = {
    "required": {},
    "optional": {"dep_ip": "dep_ip", "dep_in": "dep_in"},
}

# One array each of bin starts, bin ends, and fragment lengths.
ARR_ONE = [np.array([x], dtype=np.int64) for x in (0, 10, 0)]


def run_unguarded(command: object, *argv: str) -> object:
    """
    Run a command's 'main' without '@run_cli', so its error reaches the test.
    """

    return command.main.__wrapped__(list(argv))


def make_config(**changes: object) -> dict[str, object]:
    """
    Return a valid siQ-ChIP configuration with some top-level sections changed.
    """

    return {
        "filename": {"fields": ["sample"]},
        "matching": {"fields": ["sample"]},
        "calculator_inputs": {"siqchip": {}},
        **changes,
    }


def make_read(is_paired: bool = False) -> pysam.AlignedSegment:
    """
    Return one mapped read, the leftmost of a proper pair on request.
    """

    read = pysam.AlignedSegment()
    read.reference_id = 0
    read.reference_start = 0
    read.query_name = "r1"
    read.query_sequence = "A" * 10
    read.cigarstring = "10M"

    if is_paired:
        read.flag = 99
        read.next_reference_id = 0
        read.template_length = 20

    return read


def refuse_in_worker(task: object) -> object:
    """
    Stand in for a signal task whose input is bad; workers import it by name.
    """

    raise InputError("the worker's input is bad")


INPUT_CASES = {
    "add_coeffs no header": (
        lambda: add_coeffs_namespaced._parse_tsv_rows(io.StringIO(), "a.tsv"),
        "Input has no header",
    ),
    "add_coeffs empty name": (
        lambda: add_coeffs_namespaced._parse_tsv_rows(
            io.StringIO("sample\t\ts\n"), "a.tsv"
        ),
        "empty field name",
    ),
    "add_coeffs short row": (
        lambda: add_coeffs_namespaced._parse_tsv_rows(
            io.StringIO("sample\ts\nA\n"), "a.tsv"
        ),
        "Malformed TSV row",
    ),
    "add_coeffs no sample": (
        lambda: add_coeffs_namespaced._coefficient_columns(["s"]),
        "Missing required column: 'sample'",
    ),
    "add_coeffs no coefficient": (
        lambda: add_coeffs_namespaced._coefficient_columns(["sample"]),
        "Missing required column: 's'",
    ),
    "add_coeffs gmean": (
        lambda: add_coeffs_namespaced.gmean([0.0]),
        "gmean",
    ),
    "add_coeffs hmean": (
        lambda: add_coeffs_namespaced.hmean([0.0]),
        "hmean",
    ),
    "add_coeffs dp": (
        lambda: run_unguarded(add_coeffs_namespaced, "a.tsv", "--dp", "0"),
        "'--dp' must be >= 1",
    ),
    "add_coeffs two outputs": (
        lambda: run_unguarded(
            add_coeffs_namespaced, "a.tsv", "--in_place", "--fil_out", "b.tsv"
        ),
        "not both",
    ),
    "siqchip volumes": (
        lambda: run_unguarded(
            calculate_scaling_factor_siqchip,
            *("--eqn", "6nd", *SIQCHIP, "--vol_in", "10"),
        ),
        "Invalid volumes",
    ),
    "siqchip one library volume": (
        lambda: run_unguarded(
            calculate_scaling_factor_siqchip,
            *("--eqn", "6nd", *SIQCHIP, "--lib_vol_ip", "1"),
        ),
        "Library-loading volume",
    ),
    "siqchip no depths": (
        lambda: run_unguarded(
            calculate_scaling_factor_siqchip, "--eqn", "6", *SIQCHIP
        ),
        "require both '--dep_ip' and",
    ),
    "spike coefficient": (
        lambda: calculate_scaling_factor_spike.normalize_coef("bogus"),
        "Invalid --coef",
    ),
    "spike missing count": (
        lambda: run_unguarded(
            calculate_scaling_factor_spike, "--coef", "fractional"
        ),
        "is required for '--coef fractional'",
    ),
    "spike plain with all": (
        lambda: run_unguarded(
            calculate_scaling_factor_spike,
            *(*SPIKE, "--coef", "all", "--format", "plain"),
        ),
        "requires a single coefficient",
    ),
    "input_floor dist without a hint": (
        lambda: run_unguarded(
            compute_input_floor, "--mode", "dist", "--fil_in", "-"
        ),
        "provide '--fmt_in bedGraph'",
    ),
    "input_floor dist unknown type": (
        lambda: run_unguarded(
            compute_input_floor, "--mode", "dist", "--fil_in", "reads.txt"
        ),
        r"'reads\.txt'\. Provide bedGraph input",
    ),
    "input_floor frag without a hint": (
        lambda: run_unguarded(
            compute_input_floor,
            *("--mode", "frag", "--siz_bin", "10", "--siz_gen", "50"),
            *("--fil_in", "-"),
        ),
        "'--fmt_in {bam,cram,bed}'",
    ),
    "input_floor frag unknown type": (
        lambda: run_unguarded(
            compute_input_floor,
            *("--mode", "frag", "--siz_bin", "10", "--siz_gen", "50"),
            *("--fil_in", "reads.txt"),
        ),
        r"'reads\.txt'\. Provide bam, cram, or bed",
    ),
    "pseudo quantile": (
        lambda: run_unguarded(
            compute_pseudo,
            *("--fil_A", BDG, "--method", "qntl_nz", "--qntl_nz", "101"),
        ),
        "'--qntl_nz' must be finite",
    ),
    "pseudo unadj": (
        lambda: run_unguarded(
            compute_pseudo,
            *("--fil_A", BDG, "--method", "edger", "--typ_sig", "unadj"),
        ),
        "entails '--n_ovlp_A'",
    ),
    "pseudo fragments": (
        lambda: run_unguarded(
            compute_pseudo,
            *("--fil_A", BDG, "--method", "edger", "--typ_sig", "norm"),
        ),
        "requires '--n_frg_A'",
    ),
    "pseudo_deeptools RPGC": (
        lambda: run_unguarded(
            compute_pseudo_deeptools, "--fil_A", BDG, "--typ_sig", "RPGC"
        ),
        "requires '--sf_A'",
    ),
    "pseudo_deeptools prt_arg": (
        lambda: run_unguarded(
            compute_pseudo_deeptools, "--fil_A", BDG, "--prt_arg"
        ),
        "no single-track form",
    ),
    "signal report path": (
        lambda: compute_signal.resolve_report_path(
            compute_signal.REPORT_DERIVE, None, "n_frg", "--report_n_frg"
        ),
        "was given without a path",
    ),
    "signal CRAM reference": (
        lambda: compute_signal.check_idx_aln(CRAM, None),
        "require '--ref_fa'",
    ),
    "signal no index": (
        lambda: compute_signal.check_idx_aln(BAM_NO_INDEX, None),
        "require an alignment index",
    ),
    "signal no fragments": (
        lambda: compute_signal.apply_sig_adj(
            ("direct_sparse_np", []), 0, True, None, False
        ),
        "non-zero total fragments",
    ),
    "signal no counts": (
        lambda: compute_signal.apply_sig_adj(
            ("direct_sparse_np", []), 1, False, None, True
        ),
        "non-zero total bin counts",
    ),
    "signal writers": (
        lambda: run_unguarded(
            compute_signal,
            *("--fil_in", BAM, "--fil_out", "out.bedGraph"),
            *("--siz_bin", "10", "--strat_writer", "serial"),
            *("--wrk_writer", "2"),
        ),
        "'--wrk_writer' must be 1",
    ),
    "ratio short row": (
        lambda: compute_signal_ratio._parse_ratio_row(
            "I 0 10", ordinal="first", example="IP"
        ),
        "Malformed bedGraph line",
    ),
    "ratio nonnumeric row": (
        lambda: compute_signal_ratio._parse_ratio_row(
            "I 0 x 1", ordinal="first", example="IP"
        ),
        "Non-numeric start/end/signal",
    ),
    "ratio empty interval": (
        lambda: compute_signal_ratio._parse_ratio_row(
            "I 10 10 1", ordinal="first", example="IP"
        ),
        "Non-positive width",
    ),
    "ratio pseudocount": (
        lambda: run_unguarded(
            compute_signal_ratio,
            *("--fil_A", BDG, "--fil_B", BDG),
            *("--fil_out", "out.bedGraph", "--pseudo", "1"),
        ),
        "'--pseudo' needs 'A:B'",
    ),
    "metadata alignment": (
        lambda: run_unguarded(
            parse_metadata_siqchip,
            *("--cfg", "config.yaml", "--tbl_met", "-", "--alignment", "-"),
        ),
        "'--alignment -' is not supported",
    ),
    "metadata mapping": (
        lambda: parse_metadata_siqchip.require_mapping([], "table"),
        "must be a mapping",
    ),
    "metadata list": (
        lambda: parse_metadata_siqchip.require_list_string("a", "fields"),
        "must be a YAML list",
    ),
    "metadata empty list": (
        lambda: parse_metadata_siqchip.require_list_string([], "fields"),
        "must be a non-empty list",
    ),
    "metadata list item": (
        lambda: parse_metadata_siqchip.require_list_string([1], "fields"),
        "must be a non-empty string",
    ),
    "metadata input column": (
        lambda: parse_metadata_siqchip.normalize_input_map({"a": 1}, "req"),
        "must name one metadata column",
    ),
    "metadata input map": (
        lambda: parse_metadata_siqchip.normalize_input_map(1, "req"),
        "must be a YAML list or mapping",
    ),
    "metadata filename": (
        lambda: parse_metadata_siqchip.parse_filename(
            "IP_1.bam",
            {
                "filename": {
                    "delimiter": "_",
                    "fields": ["sample"],
                    "strip_extensions": [],
                    "strip_suffixes": [],
                },
            },
        ),
        "split into 2 token",
    ),
    "metadata matching column": (
        lambda: parse_metadata_siqchip.find_row_matching(
            [{"rep": "1"}], {"sample": "IP"}, make_config()
        ),
        "missing matching column",
    ),
    "metadata no match": (
        lambda: parse_metadata_siqchip.find_row_matching(
            [{"sample": "in"}], {"sample": "IP"}, make_config()
        ),
        "No metadata row matched",
    ),
    "metadata two matches": (
        lambda: parse_metadata_siqchip.find_row_matching(
            [{"sample": "IP"}] * 2, {"sample": "IP"}, make_config()
        ),
        "Multiple metadata rows",
    ),
    "relativize no column": (
        lambda: relativize_scaling_factors.determine_scaling_column(["a"]),
        "No supported scaling-factor column",
    ),
    "relativize IP text": (
        lambda: relativize_scaling_factors.relativize(
            ["sample", "siq"], [{"sample": "IP", "siq": "x"}], "siq", True, 3
        ),
        "Non-numeric 'siq' value on row 2",
    ),
    "relativize no IP": (
        lambda: relativize_scaling_factors.relativize(
            ["sample", "siq"], [{"sample": "in_A"}], "siq", True, 3
        ),
        "contains no IP samples",
    ),
    "relativize zero": (
        lambda: relativize_scaling_factors.relativize(
            ["sample", "siq"], [{"sample": "IP", "siq": "0"}], "siq", True, 3
        ),
        "scaling value is zero",
    ),
    "relativize input text": (
        lambda: relativize_scaling_factors.relativize(
            ["sample", "siq"],
            [
                {"sample": "IP", "siq": "1"},
                {"sample": "in_A", "siq": "x"},
            ],
            *("siq", True, 3),
        ),
        "Non-numeric 'siq' value on row 3",
    ),
}


@pytest.mark.parametrize(
    ("call", "message"), INPUT_CASES.values(), ids=INPUT_CASES
)
def test_bad_input_raises_an_input_error(
    monkeypatch: pytest.MonkeyPatch,
    call: Callable[[], object],
    message: str,
) -> None:
    # Only the '--alignment' case gets as far as reading a configuration.
    monkeypatch.setattr(
        parse_metadata_siqchip, "check_exists", lambda *_, **__: None
    )
    monkeypatch.setattr(
        parse_metadata_siqchip, "load_config", lambda *_, **__: {}
    )

    with pytest.raises(InputError, match=message):
        call()


BUG_CASES = {
    "add_coeffs median": (
        lambda: add_coeffs_namespaced.median([]),
        "empty list",
    ),
    "spike plain with all": (
        lambda: calculate_scaling_factor_spike.emit_output(
            {}, "all", "plain", 3
        ),
        "requires a single coefficient",
    ),
    "spike absent coefficient": (
        lambda: calculate_scaling_factor_spike.emit_output(
            {}, "fractional", "tsv", 3
        ),
        "was not computed",
    ),
    "spike output format": (
        lambda: calculate_scaling_factor_spike.emit_output(
            {}, "all", "xml", 3
        ),
        "Unknown format",
    ),
    "spike checked format": (
        lambda: calculate_scaling_factor_spike.validate_counts(
            Namespace(
                **dict.fromkeys(calculate_scaling_factor_spike.USES_COUNT, 5),
                coef="fractional",
                fmt="xml",
                dp=None,
                supplied=set(),
            ),
        ),
        "Invalid --format",
    ),
    "spike coefficient name": (
        lambda: calculate_scaling_factor_spike.calculate_scaling_factors(
            1, 1, 1, 1, required=("bogus",)
        ),
        "Invalid coefficient name",
    ),
    "input_floor alignment format": (
        lambda: compute_input_floor._count_alignment_records(
            BAM, alignment_format="sam"
        ),
        "must be 'bam' or 'cram'",
    ),
    "input_floor CRAM reference": (
        lambda: compute_input_floor._count_alignment_records(
            CRAM, alignment_format="cram"
        ),
        "requires a reference FASTA",
    ),
    "input_floor mode": (
        lambda: compute_input_floor.compute_input_floor(BDG, 10, 50, "bogus"),
        "Invalid mode",
    ),
    "input_floor dist format": (
        lambda: compute_input_floor.compute_input_floor(BED, 10, 50, "dist"),
        "requires a bedGraph input",
    ),
    "input_floor frag bedGraph": (
        lambda: compute_input_floor.compute_input_floor(BDG, 10, 50, "frag"),
        "not bedGraph",
    ),
    "input_floor frag unknown type": (
        lambda: compute_input_floor.compute_input_floor(
            "reads.txt", 10, 50, "frag"
        ),
        "Unsupported file type: reads.txt",
    ),
    "signal index of stdin": (
        lambda: compute_signal.check_idx_aln("-", None),
        "require a named BAM or CRAM",
    ),
    "signal paired extension": (
        lambda: compute_signal.read_to_frg(
            make_read(is_paired=True), lambda _: "I", {"I": 80}, 0
        ),
        "paired-end extension",
    ),
    "signal single extension": (
        lambda: compute_signal.read_to_frg(
            make_read(), lambda _: "I", {"I": 80}, 0
        ),
        "single-end extension",
    ),
    "signal chromosome size": (
        lambda: compute_signal.calc_sig_chrom_direct_sparse_np(
            "I", *ARR_ONE, 0, 10, True
        ),
        "Chromosome size must be > 0",
    ),
    "signal fragment length": (
        lambda: compute_signal.calc_sig_chrom_direct_sparse_np(
            "I", *ARR_ONE, 80, 10, True
        ),
        "Fragment length must be > 0",
    ),
    "signal task kind": (
        lambda: compute_signal.calc_sig_profile_task(("bogus", 0, ())),
        "Unknown profiled task kind",
    ),
    "signal bin bounds": (
        lambda: compute_signal.format_bdg_rows("I", [80], [1.0], 10, None, 80),
        "outside chromosome bounds",
    ),
}


@pytest.mark.parametrize(
    ("call", "message"), BUG_CASES.values(), ids=BUG_CASES
)
def test_a_mistake_in_the_package_raises_a_plain_value_error(
    call: Callable[[], object],
    message: str,
) -> None:
    with pytest.raises(ValueError, match=message) as caught:
        call()

    assert not isinstance(caught.value, InputError)


CONFIG_CASES = {
    "list": ([1], "must contain a YAML mapping"),
    "section": ({"filename": {}}, "missing required top-level section"),
    "delimiter": (
        make_config(filename={"delimiter": 1}),
        "'filename.delimiter' must be a string",
    ),
    "repeat": (make_config(filename={"fields": ["a", "a"]}), "repeats 'a'"),
    "matching": (make_config(matching={"fields": ["b"]}), "references 'b'"),
    "undeclared": (
        make_config(field_to_column={"b": "B"}),
        "references a field not declared",
    ),
    "column": (
        make_config(field_to_column={"sample": 1}),
        "must name one column",
    ),
    "overlap": (
        make_config(
            calculator_inputs={
                "siqchip": {"required": ["a"], "optional": ["a"]},
            },
        ),
        "both required and optional: a",
    ),
}


@pytest.mark.parametrize(
    ("configuration", "message"), CONFIG_CASES.values(), ids=CONFIG_CASES
)
def test_load_config_refuses_a_bad_configuration(
    monkeypatch: pytest.MonkeyPatch,
    configuration: object,
    message: str,
) -> None:
    # Any readable file does, since the parsed value is replaced.
    monkeypatch.setattr(
        parse_metadata_siqchip.yaml, "safe_load", lambda _: configuration
    )

    with pytest.raises(InputError, match=message):
        parse_metadata_siqchip.load_config(BDG)


@pytest.mark.parametrize(
    ("raw", "cause"),
    [
        (b"a: \xff\n", UnicodeDecodeError),
        (b"a: 2026-13-45\n", ValueError),
    ],
    ids=["not UTF-8", "date"],
)
def test_load_config_chains_what_the_yaml_reader_raised(
    monkeypatch: pytest.MonkeyPatch,
    raw: bytes,
    cause: type[Exception],
) -> None:
    monkeypatch.setattr(
        parse_metadata_siqchip,
        "open",
        lambda *_, **__: io.TextIOWrapper(io.BytesIO(raw), encoding="utf-8"),
        raising=False,
    )

    with pytest.raises(InputError, match="is not valid YAML: ") as caught:
        parse_metadata_siqchip.load_config("config.yaml")

    assert type(caught.value.__cause__) is cause


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "No non-header rows"),
        ("a\ta\n1\t2\n", "duplicate header names"),
    ],
    ids=["empty", "duplicate"],
)
def test_load_table_refuses_a_bad_table(
    monkeypatch: pytest.MonkeyPatch,
    text: str,
    message: str,
) -> None:
    monkeypatch.setattr(sys, "stdin", io.StringIO(text))

    with pytest.raises(InputError, match=message):
        parse_metadata_siqchip.load_table("-", ("#",))


@pytest.mark.parametrize("value", ["x", "0"])
def test_collect_outputs_refuses_a_bad_paired_value(value: str) -> None:
    with pytest.raises(InputError, match="Optional metadata field 'dep_ip'"):
        parse_metadata_siqchip.collect_outputs(
            {"dep_ip": value, "dep_in": "5"},
            make_config(calculator_inputs={"siqchip": SIQCHIP_DEPTHS}),
        )


def test_collect_outputs_refuses_a_missing_required_value() -> None:
    siqchip = {"required": {"mass_ip": "mass_ip"}, "optional": {}}

    with pytest.raises(InputError, match="mass_ip"):
        parse_metadata_siqchip.collect_outputs(
            {}, make_config(calculator_inputs={"siqchip": siqchip})
        )


def test_add_coeffs_chains_the_error_that_float_raised() -> None:
    with pytest.raises(InputError, match="could not convert") as caught:
        add_coeffs_namespaced._column_as_floats([{"s": "x"}], "s")

    assert type(caught.value.__cause__) is ValueError


def test_add_coeffs_refuses_text_that_is_not_utf_8() -> None:
    with (
        pytest.raises(InputError, match="codec can't decode") as caught,
        add_coeffs_namespaced.open_maybe_gzip_input(BAM) as handle,
    ):
        handle.read()

    assert isinstance(caught.value.__cause__, UnicodeDecodeError)


def test_add_coeffs_refuses_a_table_without_rows(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    text = "sample\tpair_s\tpair_alpha_rxinput\tip_alpha_ip\tin_alpha_in\n"
    monkeypatch.setattr(
        add_coeffs_namespaced,
        "open_maybe_gzip_input",
        lambda _: nullcontext(io.StringIO(text)),
    )

    with pytest.raises(InputError, match="no data rows"):
        run_unguarded(add_coeffs_namespaced, "a.tsv")


CHAIN_CASES = {
    "input_floor flag": (
        lambda: compute_input_floor.parse_flag_csv("x", "--flags_se"),
        "Invalid FLAG 'x'",
        ValueError,
    ),
    "input_floor alignment": (
        lambda: compute_input_floor._count_alignment_records(
            BDG, alignment_format="bam"
        ),
        "Cannot process bam alignment",
        ValueError,
    ),
    "input_floor missing BED": (
        lambda: compute_input_floor._count_bed_records("none.bed", ()),
        "Cannot open bed file 'none.bed'",
        FileNotFoundError,
    ),
    "signal alignment": (
        lambda: compute_signal.get_siz_chr(BDG),
        "alignment data",
        ValueError,
    ),
    "signal alignment header": (
        lambda: compute_signal.get_siz_chr(BAM_BAD_BYTE),
        "can't decode byte 0xe9",
        UnicodeDecodeError,
    ),
    "metadata number": (
        lambda: parse_metadata_siqchip.collect_outputs(
            {"dep_ip": "x", "dep_in": "5"},
            make_config(calculator_inputs={"siqchip": SIQCHIP_DEPTHS}),
        ),
        "must be a positive number",
        ValueError,
    ),
    "relativize IP": (
        lambda: relativize_scaling_factors.relativize(
            ["sample", "siq"], [{"sample": "IP", "siq": "x"}], "siq", True, 3
        ),
        "on row 2",
        ValueError,
    ),
    "relativize input": (
        lambda: relativize_scaling_factors.relativize(
            ["sample", "siq"],
            [
                {"sample": "IP", "siq": "1"},
                {"sample": "in_A", "siq": "x"},
            ],
            *("siq", True, 3),
        ),
        "on row 3",
        ValueError,
    ),
}


@pytest.mark.parametrize(
    ("call", "message", "cause"), CHAIN_CASES.values(), ids=CHAIN_CASES
)
def test_an_input_error_chains_the_error_it_translates(
    call: Callable[[], object],
    message: str,
    cause: type[Exception],
) -> None:
    with pytest.raises(InputError, match=message) as caught:
        call()

    assert type(caught.value.__cause__) is cause


def test_merge_bins_chains_the_error_that_int_raised(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(
        merge_bins_bdg,
        "open_in",
        lambda *_, **__: nullcontext(io.StringIO("I\t0\tten\t1\n")),
    )

    with pytest.raises(InputError, match="Non-integer") as caught:
        merge_bins_bdg.merge_bins(
            "a.bedGraph", str(tmp_path / "b.bedGraph"), skp_pfx=()
        )

    assert type(caught.value.__cause__) is ValueError


@pytest.mark.parametrize(
    ("name", "message"),
    [
        ("iter_data_lines", "Error: Unexpected error with '"),
        ("open_in", "Error: Unexpected error with '"),
    ],
)
def test_count_bed_records_reports_a_programming_error_as_unexpected(
    monkeypatch: pytest.MonkeyPatch,
    name: str,
    message: str,
) -> None:
    def fail(*_args: object, **_kwargs: object) -> object:
        raise ValueError("a mistake in the package")

    monkeypatch.setattr(compute_input_floor, name, fail)

    with pytest.raises(InputError) as caught:
        compute_input_floor._count_bed_records(BED, ())

    assert str(caught.value).startswith(message)
    assert type(caught.value.__cause__) is ValueError


def test_input_floor_chains_the_refusals_it_words_again(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def refuse(*_args: object, **_kwargs: object) -> object:
        raise InputError("a bad row")

    monkeypatch.setattr(compute_input_floor, "iter_data_lines", refuse)
    monkeypatch.setattr(compute_input_floor, "iter_vals_bdg", refuse)

    calls = (
        lambda: compute_input_floor._count_bed_records(BED, ()),
        lambda: compute_input_floor.compute_input_floor(BDG, 10, 50),
    )

    for call in calls:
        with pytest.raises(InputError, match="a bad row") as caught:
            call()

        assert type(caught.value.__cause__) is InputError


def test_a_programming_error_passes_the_narrowed_handlers(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fail(*_args: object, **_kwargs: object) -> object:
        raise ValueError("a mistake in the package")

    floor = compute_input_floor
    monkeypatch.setattr(floor, "iter_vals_bdg", fail)
    monkeypatch.setattr(floor, "canonicalize_format", fail)

    for command in (compute_pseudo, compute_pseudo_deeptools):
        monkeypatch.setattr(command, "sum_counts_bdg", fail)

    edger = ("--method", "edger", "--typ_sig", "count")
    calls = (
        lambda: floor.compute_input_floor(BDG, 10, 50),
        lambda: floor._format_hint("bam"),
        lambda: run_unguarded(compute_pseudo, "--fil_A", BDG, *edger),
        lambda: run_unguarded(
            compute_pseudo_deeptools, "--fil_A", BDG, "--typ_sig", "CPM"
        ),
    )

    for call in calls:
        with pytest.raises(ValueError, match="a mistake") as caught:
            call()

        assert not isinstance(caught.value, InputError)


@pytest.mark.parametrize("command", [compute_pseudo, compute_pseudo_deeptools])
def test_a_programming_error_in_the_calculation_keeps_its_traceback(
    monkeypatch: pytest.MonkeyPatch,
    command: object,
) -> None:
    def fail(*_args: object, **_kwargs: object) -> object:
        raise ValueError("a mistake in the package")

    monkeypatch.setattr(command, "compute_pseudo_edger", fail)
    argv = ["--n_ovlp_A", "9", "--n_ovlp_B", "9"]
    argv += (
        ["--method", "edger", "--typ_sig", "count"]
        if command is compute_pseudo
        else ["--typ_sig", "CPM"]
    )

    with pytest.raises(ValueError, match="a mistake") as caught:
        run_unguarded(command, *argv)

    assert not isinstance(caught.value, InputError)


def test_a_programming_error_in_the_unadj_total_keeps_its_traceback(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fail(*_args: object, **_kwargs: object) -> object:
        raise ValueError("a mistake in the package")

    # Both overlap counts are given, so only the '--typ_sig unadj' total reads
    # the track.
    monkeypatch.setattr(compute_pseudo, "sum_counts_bdg", fail)

    with pytest.raises(ValueError, match="a mistake") as caught:
        run_unguarded(
            compute_pseudo,
            *("--method", "edger", "--typ_sig", "unadj"),
            *("--fil_A", BDG, "--n_ovlp_A", "9", "--n_frg_A", "3"),
        )

    assert not isinstance(caught.value, InputError)


def test_an_input_error_in_a_worker_is_one_error_line(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    run_refused: Callable[..., str],
) -> None:
    monkeypatch.setattr(
        compute_signal, "calc_sig_idx_fetch_task", refuse_in_worker
    )

    error = run_refused(
        compute_signal.main,
        [
            *("--threads", "2", "--fil_in", BAM, "--siz_bin", "10"),
            *("--fil_out", str(tmp_path / "out.bedGraph")),
        ],
    )

    assert error == "the worker's input is bad"
