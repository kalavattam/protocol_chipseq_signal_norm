#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: run_refusing_worker.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.6) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Run 'compute_signal' with a signal task that refuses its input.

The arguments go to 'compute_signal' unchanged. The planted refusal stands in
for bad input that only a worker process can see, which no real alignment file
gives without lines of its own from the reading library.
"""

from __future__ import annotations

import multiprocessing

from protocol_chipseq_signal_norm.cli import compute_signal
from protocol_chipseq_signal_norm.utilities.utils_check import InputError


def refuse_in_worker(task: object) -> object:
    """
    Refuse the task; a call outside a worker process is a test failure.
    """

    if multiprocessing.parent_process() is None:
        raise RuntimeError("the task ran outside a worker process")

    raise InputError("the worker's input is bad")


if __name__ == "__main__":
    compute_signal.calc_sig_idx_fetch_task = refuse_in_worker

    raise SystemExit(compute_signal.main())
