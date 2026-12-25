#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_chrom.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.6);
# - Anthropic Claude Code (Opus 5.6).
#
# Distributed under the MIT license.


import pytest

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_chrom import sort_chrom


def test_sort_chrom_orders_roman_numeric_mito_and_other() -> None:
    chroms = ["scaffold", "chr2", "chrX", "chrI", "MT", "chr10"]

    assert sorted(chroms, key=sort_chrom) == [
        "chrI",
        "chrX",
        "chr2",
        "chr10",
        "MT",
        "scaffold",
    ]


@pytest.mark.parametrize("name", ["chr²", "9" * 5000], ids=["sign", "digits"])
def test_sort_chrom_refuses_digits_that_int_cannot_read(name: str) -> None:
    with pytest.raises(InputError) as caught:
        sort_chrom(name)

    assert type(caught.value.__cause__) is ValueError
