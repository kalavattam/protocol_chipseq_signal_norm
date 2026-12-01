#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: run_with_deadline.py
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


"""
Run a command, and end it with every descendant if it outlives a deadline.

A test that runs an external program can hang when the program never exits,
which leaves the whole suite waiting. 'run_capture' in 'test_helpers.sh' runs
its command through this helper when 'TEST_DEADLINE' is set, so a hang becomes
a failure with status 124. Descendants are found from the process table rather
than by process group, since GNU Parallel starts its jobs in groups of their
own.
"""

from __future__ import annotations

import argparse
import os
import signal
import subprocess
import sys

STATUS_DEADLINE = 124


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """
    Parse the deadline and the command to run.
    """

    parser = argparse.ArgumentParser(
        description=(
            "Run a command, and end it with every descendant if it outlives a "
            "deadline."
        ),
    )
    parser.add_argument(
        "--seconds",
        type=float,
        required=True,
        help="Seconds the command may run before it is ended.",
    )
    parser.add_argument(
        "command",
        nargs=argparse.REMAINDER,
        help="Command and arguments to run, after '--'.",
    )
    args = parser.parse_args(argv)

    if args.command[:1] == ["--"]:
        args.command = args.command[1:]

    if not args.command:
        parser.error("a command to run is required after '--'")

    return args


def list_descendants(root: int) -> list[int]:
    """
    Return the process IDs descended from one process.

    Parameters
    ----------
    root : int
        Process ID whose descendants are listed.

    Returns
    -------
    descendants : list[int]
        Every process whose chain of parents reaches 'root', 'root' excluded.
    """

    table = subprocess.run(
        ["ps", "-A", "-o", "pid=,ppid="],
        check=True,
        capture_output=True,
        text=True,
    )
    children: dict[int, list[int]] = {}

    for row in table.stdout.splitlines():
        pid, ppid = (int(field) for field in row.split())
        children.setdefault(ppid, []).append(pid)

    descendants: list[int] = []
    pending = list(children.get(root, []))

    while pending:
        pid = pending.pop()
        descendants.append(pid)
        pending.extend(children.get(pid, []))

    return descendants


def end_processes(pids: list[int]) -> int:
    """
    Send SIGKILL to each listed process, and return how many it reached.
    """

    reached = 0

    for pid in pids:
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            continue

        reached += 1

    return reached


def main(argv: list[str] | None = None) -> int:
    """
    Run the command under its deadline.

    Parameters
    ----------
    argv : list[str] | None
        Explicit arguments, or None to read the process arguments.

    Returns
    -------
    status : int
        The command's exit status, or 124 when the deadline ended it.
    """

    args = parse_args(argv)
    process = subprocess.Popen(args.command)

    try:
        return process.wait(timeout=args.seconds)
    except subprocess.TimeoutExpired:
        descendants = list_descendants(process.pid)

    reached = end_processes([process.pid, *descendants])
    noun = "process" if reached == 1 else "processes"
    process.wait()
    print(
        f"error(run_with_deadline.py::main): '{args.command[0]}' outlived "
        f"its {args.seconds:g}-second deadline; ended {reached} {noun}.",
        file=sys.stderr,
    )

    return STATUS_DEADLINE


if __name__ == "__main__":
    raise SystemExit(main())
