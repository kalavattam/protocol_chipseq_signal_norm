#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: conftest.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5.5).
#
# Distributed under the MIT license.


from __future__ import annotations

import inspect
import sys
from collections.abc import Callable
from pathlib import Path

import pytest

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]

for source_root in (
    REPOSITORY_ROOT / "src",
    REPOSITORY_ROOT,
):
    value = str(source_root)

    if value not in sys.path:
        sys.path.insert(0, value)


def write_text(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8")


@pytest.fixture
def run_refused(
    capsys: pytest.CaptureFixture[str],
) -> Callable[[Callable[[list[str]], int], list[str]], str]:
    """
    Run a CLI 'main' that must refuse, and return its error message.

    Parameters
    ----------
    capsys : pytest.CaptureFixture[str]
        Captures the stderr line that '@run_cli' prints.

    Returns
    -------
    run : Callable[[Callable[[list[str]], int], list[str]], str]
        Calls 'main(argv)', asserts status 2 and a last stderr line that begins
        'error(<stem>.py::main): ', and returns the rest of that line.
    """

    def run(main: Callable[[list[str]], int], argv: list[str]) -> str:
        status = main(argv)
        err = capsys.readouterr().err
        stem = Path(inspect.getfile(inspect.unwrap(main))).stem
        prefix = f"error({stem}.py::main): "
        line = err.splitlines()[-1] if err else ""

        assert status == 2, err
        assert line.startswith(prefix), err

        return line.removeprefix(prefix)

    return run
