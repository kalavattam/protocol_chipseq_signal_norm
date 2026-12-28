#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_add_coeffs_namespaced.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5.5, Opus 5.6).
#
# Distributed under the MIT license.


import io
import os
import shutil
from collections.abc import Iterable, Sequence
from contextlib import nullcontext
from pathlib import Path

import pytest

from protocol_chipseq_signal_norm.cli import add_coeffs_namespaced
from protocol_chipseq_signal_norm.cli.add_coeffs_namespaced import (
    gmean,
    hmean,
    main,
    median,
    safe_refs,
)
from protocol_chipseq_signal_norm.utilities.utils_io import open_out

ROOT = Path(__file__).resolve().parents[3]
DIR_FIX = ROOT / "tests" / "fixtures" / "utilities"
FIL_CLEAN = DIR_FIX / "data_lines" / "clean.tsv"
FIL_COEFS = DIR_FIX / "table" / "coefficients.tsv"


class WriteStop(Exception):
    pass


def stop_after_header(
    path: str,
    header: Sequence[str],
    rows: Iterable[Sequence[object]],
) -> None:
    with open_out(path) as handle:
        handle.write("\t".join(header) + "\n")

        raise WriteStop


def test_reference_summary_helpers() -> None:
    assert median([3, 1, 2]) == 2
    assert gmean([1, 4]) == 2
    assert hmean([1, 2]) == pytest.approx(4 / 3)


def test_safe_refs_omits_unavailable_means(
    capsys: pytest.CaptureFixture[str],
) -> None:
    refs = safe_refs([0.0, 2.0], "coef")

    assert refs["min"] == 0.0
    assert refs["max"] == 2.0
    assert "gmean" not in refs
    assert "hmean" not in refs
    assert "unavailable" in capsys.readouterr().err


@pytest.mark.parametrize("name", ["gmean", "hmean"])
def test_safe_refs_keeps_the_traceback_of_a_programming_error(
    monkeypatch: pytest.MonkeyPatch,
    name: str,
) -> None:
    def fail(_values: list[float]) -> float:
        raise ValueError("a mistake in the package")

    monkeypatch.setattr(add_coeffs_namespaced, name, fail)

    with pytest.raises(ValueError, match="a mistake"):
        safe_refs([1.0, 2.0], "coef")


def test_main_augments_namespaced_coefficients(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    path = tmp_path / "coefficients.tsv"
    path.write_text(
        "sample\tpair_s\tpair_alpha_rxinput\tip_alpha_ip\tin_alpha_in\n"
        "A\t1\t2\t4\t8\n"
        "B\t2\t4\t8\t16\n",
        encoding="utf-8",
    )

    assert main([str(path), "--dp", "2"]) == 0

    out = capsys.readouterr().out

    assert "pair_s_median" in out.splitlines()[0]
    assert out.splitlines()[1].startswith("A\t1\t1\t0.67")


def test_main_keeps_the_numbers_of_each_sample_and_family(
    capsys: pytest.CaptureFixture[str],
) -> None:
    names = (
        "pair_s",
        "pair_alpha_rxinput",
        "ip_alpha_ip",
        "in_alpha_in",
        "in_alpha_in_max",
    )

    assert main([str(FIL_COEFS)]) == 0

    header, *rows = [
        line.split("\t") for line in capsys.readouterr().out.splitlines()
    ]
    columns = [header.index(name) for name in names]

    assert [[row[column] for column in columns] for row in rows] == [
        ["1", "2", "4", "8", "0.8888888888888888"],
        ["3", "5", "7", "9", "1"],
    ]


def test_main_reads_a_cell_padded_with_any_white_space(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    header = "sample\tpair_s\tpair_alpha_rxinput\tip_alpha_ip\tin_alpha_in\n"
    outputs = []

    # The method 'str.strip' removes a file separator, and 'float' refuses it.
    for cell in ("1", " 1\x1c"):
        text = f"{header}A\t{cell}\t2\t4\t{cell}\n"
        monkeypatch.setattr(
            add_coeffs_namespaced,
            "open_maybe_gzip_input",
            lambda _, text=text: nullcontext(io.StringIO(text)),
        )

        assert main(["a.tsv"]) == 0

        outputs.append(capsys.readouterr().out)

    assert outputs[0] == outputs[1]


def test_main_leaves_no_output_when_a_selected_path_write_fails(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    path_in = tmp_path / "coefficients.tsv"
    shutil.copyfile(FIL_CLEAN, path_in)
    path_out = tmp_path / "augmented.tsv"
    monkeypatch.setattr(add_coeffs_namespaced, "write_tsv", stop_after_header)

    with pytest.raises(WriteStop):
        main([str(path_in), "--fil_out", str(path_out)])

    assert sorted(os.listdir(tmp_path)) == ["coefficients.tsv"]


def test_main_keeps_the_input_when_an_in_place_write_fails(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    path_in = tmp_path / "coefficients.tsv"
    shutil.copyfile(FIL_CLEAN, path_in)
    monkeypatch.setattr(add_coeffs_namespaced, "write_tsv", stop_after_header)

    with pytest.raises(WriteStop):
        main([str(path_in), "--in_place"])

    assert path_in.read_bytes() == FIL_CLEAN.read_bytes()
    assert sorted(os.listdir(tmp_path)) == ["coefficients.tsv"]


def test_main_writes_gzip_output_without_a_time_or_name(
    tmp_path: Path,
) -> None:
    path_in = tmp_path / "coefficients.tsv"
    shutil.copyfile(FIL_CLEAN, path_in)
    path_out = tmp_path / "augmented.tsv.gz"

    assert main([str(path_in), "--fil_out", str(path_out)]) == 0

    header = path_out.read_bytes()[:10]

    assert header[3] & 0x08 == 0
    assert header[4:8] == b"\x00\x00\x00\x00"
