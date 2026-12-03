#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: utils_format.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# The following were used in design, development, and documentation, with all
# output reviewed, edited, and approved by the author:
# - OpenAI ChatGPT and Codex (GPT-5.5, GPT-5.6);
# - Anthropic Claude Code (Opus 5.5).
#
# Distributed under the MIT license.


"""
Numeric formatting helpers.

Notes
-----
Helpers write each finite value in full, as the shortest digits that read back
exactly, or to a requested number of significant digits, always spelled out
without an exponent and stripped of non-informative trailing zeros.
"""

from __future__ import annotations

import math
import sys
from decimal import Decimal

assert sys.version_info >= (3, 11), "Python >= 3.11 required."

# Seventeen significant digits already identify every float exactly.
MAX_DIGITS = 17


def format_value(value: float, digits: int | None = None) -> str:
    """
    Write a numeric value in full or to a number of significant digits.

    Parameters
    ----------
    value : float
        Numeric value to write.
    digits : int | None, default None
        Number of significant digits kept. 'None', or 17 or more, writes the
        value in full, as the shortest digits that read back exactly.

    Returns
    -------
    text : str
        Value spelled out without an exponent, with trailing zeros and any
        trailing decimal point stripped. Zero and negative zero are '0', and
        non-finite values are 'nan', 'inf', and '-inf'.

    Raises
    ------
    ValueError
        If 'digits' is less than 1.
    """

    if digits is not None and digits < 1:
        raise ValueError(f"'digits' must be >= 1; got {digits}.")

    if math.isnan(value):
        return "nan"

    if math.isinf(value):
        return "-inf" if value < 0 else "inf"

    if digits is None or digits >= MAX_DIGITS:
        text = repr(float(value))
    else:
        text = f"{value:.{digits - 1}e}"

    plain = format(Decimal(text), "f")

    if "." in plain:
        plain = plain.rstrip("0").rstrip(".")

    return "0" if plain == "-0" else plain
