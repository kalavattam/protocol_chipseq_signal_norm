#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_io.py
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


import errno
import gzip
import io
import math
import os
import re
import stat
import sys
from pathlib import Path

import numpy as np
import pytest

from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_io import (
    DEF_SKP_PFX,
    atomic_path,
    ensure_single_stdin,
    is_header,
    load_tsv,
    open_in,
    open_out,
    parse_skp_pfx,
    write_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
TABLE = ROOT / "tests" / "fixtures" / "utilities" / "table"
BAM = ROOT / "tests" / "fixtures" / "compute_signal" / "bam" / "se"


def test_parse_skp_pfx_special_cases() -> None:
    assert parse_skp_pfx(None) == DEF_SKP_PFX
    assert parse_skp_pfx("__default__") == DEF_SKP_PFX
    assert parse_skp_pfx("") == ()
    assert parse_skp_pfx("#,track, custom ") == ("#", "track", "custom")


def test_is_header_matches_column_1_only() -> None:
    assert is_header("browser position chrI:1-10\n")
    assert not is_header("  browser position chrI:1-10\n")
    assert not is_header("\n")
    assert not is_header("# note\n", ())


def test_open_in_and_open_out_handle_gzip(tmp_path: Path) -> None:
    path = tmp_path / "out.txt.gz"

    with open_out(str(path)) as handle:
        handle.write("hello\n")

    with gzip.open(path, "rt", encoding="utf-8") as handle:
        assert handle.read() == "hello\n"

    with open_in(str(path)) as handle:
        assert handle.read() == "hello\n"


@pytest.mark.parametrize("path", ["-", str(BAM / "tiny_se.bam")])
def test_open_in_refuses_text_that_is_not_utf_8(
    monkeypatch: pytest.MonkeyPatch,
    path: str,
) -> None:
    raw = io.BytesIO(b"chrI\t0\t10\t1\n\xff\n")
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(raw, encoding="utf-8"))

    with (
        pytest.raises(InputError, match="codec can't decode") as caught,
        open_in(path) as handle,
    ):
        handle.read()

    assert isinstance(caught.value.__cause__, UnicodeDecodeError)


def test_open_in_leaves_standard_input_open(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(sys, "stdin", io.StringIO("a\n"))

    with open_in("-") as handle:
        assert handle.read() == "a\n"

    assert not sys.stdin.closed


def test_open_out_gzip_writes_same_bytes_for_same_text(tmp_path: Path) -> None:
    arr_path = [tmp_path / "first.txt.gz", tmp_path / "second_name.txt.gz"]

    for path in arr_path:
        with open_out(str(path)) as handle:
            handle.write("chrI\t0\t10\t1\n")

    arr_byte = [path.read_bytes() for path in arr_path]

    # A gzip header holds the flags at byte 3, whose bit 0x08 marks a stored
    # file name, and the modification time at bytes 4 to 7.
    assert arr_byte[0][3] & 0x08 == 0
    assert arr_byte[0][4:8] == b"\x00\x00\x00\x00"
    assert arr_byte[0] == arr_byte[1]


class WriteStop(Exception):
    """
    Stand for a failed write inside a writer block.
    """


@pytest.mark.parametrize("name", ["out.txt", "out.txt.gz"])
def test_open_out_clean_write_leaves_only_the_output(
    tmp_path: Path,
    name: str,
) -> None:
    path = tmp_path / name

    with open_out(str(path)) as handle:
        handle.write("chrI\t0\t10\t1\n")

    assert sorted(os.listdir(tmp_path)) == [name]

    with open_in(str(path)) as handle:
        assert handle.read() == "chrI\t0\t10\t1\n"


@pytest.mark.parametrize("name", ["out.txt", "out.txt.gz"])
def test_open_out_writes_through_a_temporary_file_beside_the_output(
    tmp_path: Path,
    name: str,
) -> None:
    path = tmp_path / name

    with open_out(str(path)) as handle:
        handle.write("chrI\t0\t10\t1\n")
        handle.flush()
        arr_name = os.listdir(tmp_path)
        is_out_early = path.exists()

    assert not is_out_early
    assert len(arr_name) == 1
    assert arr_name[0].startswith(f".{name}.")
    assert arr_name[0].endswith(".tmp")


@pytest.mark.parametrize("name", ["out.txt", "out.txt.gz"])
def test_open_out_failure_leaves_no_output_and_no_temporary_file(
    tmp_path: Path,
    name: str,
) -> None:
    path = tmp_path / name

    with pytest.raises(WriteStop), open_out(str(path)) as handle:
        handle.write("chrI\t0\t10\t1\n")

        raise WriteStop

    assert os.listdir(tmp_path) == []


@pytest.mark.parametrize("name", ["out.txt", "out.txt.gz"])
def test_open_out_failure_keeps_an_existing_output(
    tmp_path: Path,
    name: str,
) -> None:
    path = tmp_path / name

    with open_out(str(path)) as handle:
        handle.write("old\n")

    byte_old = path.read_bytes()

    with pytest.raises(WriteStop), open_out(str(path)) as handle:
        handle.write("new\n")

        raise WriteStop

    assert path.read_bytes() == byte_old
    assert os.listdir(tmp_path) == [name]


def test_open_out_gives_a_new_file_the_mode_plain_open_gives(
    tmp_path: Path,
) -> None:
    umask_old = os.umask(0o022)

    try:
        with open(tmp_path / "plain.txt", "w", encoding="utf-8") as handle:
            handle.write("x\n")

        with open_out(str(tmp_path / "atomic.txt")) as handle:
            handle.write("x\n")
    finally:
        os.umask(umask_old)

    mode_plain = (tmp_path / "plain.txt").stat().st_mode
    mode_atomic = (tmp_path / "atomic.txt").stat().st_mode

    assert mode_atomic == mode_plain


def test_open_out_keeps_an_existing_output_mode(tmp_path: Path) -> None:
    path = tmp_path / "out.txt"
    path.write_text("old\n", encoding="utf-8")
    path.chmod(0o640)

    with open_out(str(path)) as handle:
        handle.write("new\n")

    assert path.stat().st_mode & 0o7777 == 0o640
    assert path.read_text(encoding="utf-8") == "new\n"


def test_open_out_writes_through_a_symbolic_link(tmp_path: Path) -> None:
    target = tmp_path / "target.txt"
    link = tmp_path / "link.txt"
    target.write_text("old\n", encoding="utf-8")
    link.symlink_to(target)

    with open_out(str(link)) as handle:
        handle.write("new\n")

    assert link.is_symlink()
    assert target.read_text(encoding="utf-8") == "new\n"


def test_open_out_yields_stdout_for_dash_without_closing_it(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with open_out("-") as handle:
        assert handle is sys.stdout

        handle.write("to stdout\n")

    assert not sys.stdout.closed
    assert capsys.readouterr().out == "to stdout\n"


def test_atomic_path_renames_the_temporary_path_on_success(
    tmp_path: Path,
) -> None:
    path = tmp_path / "figure.png"

    with atomic_path(str(path)) as path_tmp:
        assert os.path.dirname(path_tmp) == str(tmp_path)
        assert os.path.basename(path_tmp).startswith(".figure.png.")
        assert path_tmp.endswith(".tmp")

        with open(path_tmp, "wb") as handle:
            handle.write(b"\x89PNG")

        assert not path.exists()

    assert path.read_bytes() == b"\x89PNG"
    assert os.listdir(tmp_path) == ["figure.png"]


def test_atomic_path_deletes_the_temporary_path_on_failure(
    tmp_path: Path,
) -> None:
    path = tmp_path / "figure.png"
    path.write_bytes(b"old")

    with pytest.raises(WriteStop), atomic_path(str(path)) as path_tmp:
        with open(path_tmp, "wb") as handle:
            handle.write(b"new")

        raise WriteStop

    assert path.read_bytes() == b"old"
    assert os.listdir(tmp_path) == ["figure.png"]


def test_atomic_path_refuses_dash() -> None:
    with (
        pytest.raises(ValueError, match="needs a file path") as caught,
        atomic_path("-"),
    ):
        pass

    assert not isinstance(caught.value, InputError)


def test_atomic_path_deletes_the_temporary_path_on_interrupt(
    tmp_path: Path,
) -> None:
    path = tmp_path / "figure.png"

    with pytest.raises(KeyboardInterrupt), atomic_path(str(path)):
        raise KeyboardInterrupt

    assert os.listdir(tmp_path) == []


def test_atomic_path_writes_an_output_whose_name_is_at_the_limit(
    tmp_path: Path,
) -> None:
    name_max = os.pathconf(tmp_path, "PC_NAME_MAX")
    path = tmp_path / ("a" * (name_max - 4) + ".txt")

    with open_out(str(path)) as handle:
        handle.write("long\n")

    assert path.read_text(encoding="utf-8") == "long\n"
    assert os.listdir(tmp_path) == [path.name]


def test_atomic_path_names_the_output_when_its_folder_refuses_it(
    tmp_path: Path,
) -> None:
    dir_out = tmp_path / "read_only"
    dir_out.mkdir()
    dir_out.chmod(0o555)
    path = dir_out / "out.txt"

    try:
        with pytest.raises(PermissionError) as error, atomic_path(str(path)):
            pass
    finally:
        dir_out.chmod(0o755)

    assert error.value.filename == str(path)


def test_atomic_path_refuses_a_folder_before_the_block_runs(
    tmp_path: Path,
) -> None:
    path = tmp_path / "folder"
    path.mkdir()
    ran: list[str] = []

    with pytest.raises(IsADirectoryError) as error, atomic_path(str(path)):
        ran.append("block")

    assert ran == []
    assert error.value.filename == str(path)
    assert os.listdir(tmp_path) == ["folder"]


def record_syncs(
    monkeypatch: pytest.MonkeyPatch,
    events: list[str],
    errno_folder: int | None = None,
) -> None:
    """
    Record each file and folder sync and each rename, in order.
    """

    fsync = os.fsync
    replace = os.replace

    def record_fsync(fd: int) -> None:
        is_folder = stat.S_ISDIR(os.fstat(fd).st_mode)
        events.append("fsync folder" if is_folder else "fsync file")

        if is_folder and errno_folder is not None:
            raise OSError(errno_folder, os.strerror(errno_folder))

        fsync(fd)

    def record_replace(src: str, dst: str) -> None:
        events.append("replace")
        replace(src, dst)

    monkeypatch.setattr(os, "fsync", record_fsync)
    monkeypatch.setattr(os, "replace", record_replace)


def test_atomic_path_syncs_the_file_then_renames_then_syncs_the_folder(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    path = tmp_path / "out.txt"
    events: list[str] = []
    record_syncs(monkeypatch, events)

    with open_out(str(path)) as handle:
        handle.write("synced\n")

    assert events == ["fsync file", "replace", "fsync folder"]
    assert path.read_text(encoding="utf-8") == "synced\n"


@pytest.mark.parametrize(
    "errno_folder",
    [errno.EINVAL, errno.ENOTSUP, errno.EOPNOTSUPP],
)
def test_atomic_path_skips_a_folder_sync_the_file_system_lacks(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    errno_folder: int,
) -> None:
    path = tmp_path / "out.txt"
    events: list[str] = []
    record_syncs(monkeypatch, events, errno_folder)

    with open_out(str(path)) as handle:
        handle.write("written\n")

    assert events[-1] == "fsync folder"
    assert path.read_text(encoding="utf-8") == "written\n"


def test_atomic_path_reports_a_failed_folder_sync_after_the_rename(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    path = tmp_path / "out.txt"
    events: list[str] = []
    record_syncs(monkeypatch, events, errno.EIO)

    with pytest.raises(OSError) as error, open_out(str(path)) as handle:
        handle.write("written\n")

    assert error.value.errno == errno.EIO
    assert isinstance(error.value.__cause__, OSError)
    assert error.value.__cause__.errno == errno.EIO
    assert error.value.filename == str(tmp_path)
    assert f"'{path}' was renamed into place" in error.value.strerror
    assert path.read_text(encoding="utf-8") == "written\n"
    assert os.listdir(tmp_path) == ["out.txt"]


def test_ensure_single_stdin_rejects_multiple_stdin_paths() -> None:
    with pytest.raises(InputError, match="At most one"):
        ensure_single_stdin(["-", "file.bedGraph", "-"])


def test_load_tsv_reads_gzip_as_plain() -> None:
    assert load_tsv(str(TABLE / "sample.tsv.gz")) == load_tsv(
        str(TABLE / "sample.tsv"),
    )


def test_load_tsv_keeps_a_quote_mark_in_its_value() -> None:
    header, rows = load_tsv(str(TABLE / "quote_unclosed.tsv"))

    assert header == ["sample", "siq"]
    assert rows == [
        {"sample": '"IP_a', "siq": "3"},
        {"sample": "IP_b", "siq": "6"},
    ]


@pytest.mark.parametrize("name", ["crlf.tsv", "crlf.tsv.gz"])
def test_load_tsv_reads_crlf_endings_as_plain(name: str) -> None:
    assert load_tsv(str(TABLE / name)) == load_tsv(str(TABLE / "sample.tsv"))


def test_load_tsv_keeps_an_empty_field_and_trailing_spaces() -> None:
    header, rows = load_tsv(str(TABLE / "trailing.tsv"))

    assert header == ["sample", "note"]
    assert rows == [
        {"sample": "IP_a", "note": ""},
        {"sample": "IP_b ", "note": "c "},
    ]


@pytest.mark.parametrize(
    ("name", "message"),
    [
        (
            "quote_hash_line.tsv",
            "line 2 in '{path}' has 1 field; the header has 2.",
        ),
        (
            "short_row.tsv",
            "line 2 in '{path}' has 1 field; the header has 2.",
        ),
        ("long_row.tsv", "line 3 in '{path}' has 3 fields; the header has 2."),
        (
            "short_row_after_comment.tsv",
            "line 3 in '{path}' has 1 field; the header has 2.",
        ),
        ("header_only.tsv", "Input TSV has a header but no rows: '{path}'."),
        (
            "header_comment.tsv",
            "Input TSV has a header but no rows: '{path}'.",
        ),
    ],
)
def test_load_tsv_refuses_a_ragged_or_empty_table(
    name: str,
    message: str,
) -> None:
    path = str(TABLE / name)

    with pytest.raises(InputError, match=re.escape(message.format(path=path))):
        load_tsv(path)


def test_load_tsv_reads_stdin(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(sys, "stdin", io.StringIO("sample\tsiq\nIP_a\t3\n"))

    header, rows = load_tsv("-")

    assert header == ["sample", "siq"]
    assert rows == [{"sample": "IP_a", "siq": "3"}]


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "Input TSV has no header: '-'."),
        ("sample\tsiq\tsiq\nIP_a\t3\t4\n", "duplicate column names: '-'."),
    ],
)
def test_load_tsv_rejects_bad_header(
    monkeypatch: pytest.MonkeyPatch,
    text: str,
    message: str,
) -> None:
    monkeypatch.setattr(sys, "stdin", io.StringIO(text))

    with pytest.raises(InputError, match=re.escape(message)):
        load_tsv("-")


def test_open_in_translates_line_endings() -> None:
    with open_in(str(TABLE / "crlf.tsv")) as handle:
        text = handle.read()

    assert text == "sample\tsiq\nIP_a\t3\nIP_b\t6\n"


def test_open_in_yields_stdin_as_it_is(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    stream = io.StringIO("sample\tsiq\r\n")
    monkeypatch.setattr(sys, "stdin", stream)

    with open_in("-") as handle:
        assert handle is stream


@pytest.mark.parametrize("name", ["out.tsv", "out.tsv.gz"])
def test_write_tsv_reads_back_through_load_tsv(
    tmp_path: Path,
    name: str,
) -> None:
    path = str(tmp_path / name)
    rows = [
        ['"q', 'a"b', 3, True, 1e-05],
        ["'x", "x#y", None, False, math.nan],
        ["b", "", np.int64(2), np.bool_(True), -0.0],
    ]

    write_tsv(path, ["sample", "note", "n", "flag", "v"], rows)

    assert load_tsv(path) == (
        ["sample", "note", "n", "flag", "v"],
        [
            {
                "sample": '"q',
                "note": 'a"b',
                "n": "3",
                "flag": "true",
                "v": "0.00001",
            },
            {
                "sample": "'x",
                "note": "x#y",
                "n": "",
                "flag": "false",
                "v": "nan",
            },
            {"sample": "b", "note": "", "n": "2", "flag": "true", "v": "0"},
        ],
    )


def test_write_tsv_writes_stdout_as_a_file(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    path = tmp_path / "out.tsv"

    write_tsv(str(path), ["a", "b"], [["x", 1.5], [None, True]])
    write_tsv("-", ["a", "b"], [["x", 1.5], [None, True]])

    assert capsys.readouterr().out == path.read_text(encoding="utf-8")
    assert path.read_text(encoding="utf-8") == "a\tb\nx\t1.5\n\ttrue\n"


@pytest.mark.parametrize(
    ("header", "rows", "message"),
    [
        (
            ["a", "b"],
            [["x\ty", "1"]],
            "line 2 in '{path}' has a tab or line break in field 1.",
        ),
        (
            ["a", "b"],
            [["x", "y\nz"]],
            "line 2 in '{path}' has a tab or line break in field 2.",
        ),
        (
            ["a", "b"],
            [["x", "y\rz"]],
            "line 2 in '{path}' has a tab or line break in field 2.",
        ),
        (
            ["a\tb", "c"],
            [["1", "2"]],
            "line 1 in '{path}' has a tab or line break in field 1.",
        ),
        (
            ["a", "b\n"],
            [["1", "2"]],
            "line 1 in '{path}' has a tab or line break in field 2.",
        ),
        (
            ["a", "b"],
            [["1"]],
            "line 2 in '{path}' has 1 field; the header has 2.",
        ),
        (
            ["a", "b"],
            [["1", "2"], ["1", "2", "3"]],
            "line 3 in '{path}' has 3 fields; the header has 2.",
        ),
        (
            ["a", "a"],
            [["1", "2"]],
            "Output TSV has duplicate column names: '{path}'.",
        ),
        (["a"], [], "Output TSV has a header but no rows: '{path}'."),
        (
            [],
            [[]],
            "line 1 in '{path}' is blank; blank lines are not allowed.",
        ),
        (
            ["a", "b"],
            [[None, ""]],
            "line 2 in '{path}' is blank; blank lines are not allowed.",
        ),
        (
            ["a"],
            [[" "]],
            "line 2 in '{path}' is blank; blank lines are not allowed.",
        ),
        (
            ["a", "b"],
            [["  #x", "1"]],
            "line 2 in '{path}' starts with whitespace before '#'; header "
            "lines must start at column 1.",
        ),
        (
            ["a", "b"],
            [["#x", "1"]],
            "line 2 in '{path}' starts with '#', which a reader skips as a "
            "comment.",
        ),
        (
            ["#a", "b"],
            [["1", "2"]],
            "line 1 in '{path}' starts with '#', which a reader skips as a "
            "comment.",
        ),
    ],
)
def test_write_tsv_refuses_what_load_tsv_cannot_read_back(
    tmp_path: Path,
    header: list[str],
    rows: list[list[object]],
    message: str,
) -> None:
    path = str(tmp_path / "out.tsv")

    with pytest.raises(ValueError) as caught:
        write_tsv(path, header, rows)

    assert str(caught.value) == message.format(path=path)

    # Only our own code can put a tab or a line break in a cell.
    is_bug = "has a tab or line break" in message

    assert isinstance(caught.value, InputError) is not is_bug

    assert os.listdir(tmp_path) == []


def test_write_tsv_writes_nothing_to_stdout_when_it_refuses(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(ValueError, match="line 3 in '-' has a tab"):
        write_tsv("-", ["a"], [["x"], ["y\tz"]])

    assert capsys.readouterr().out == ""
