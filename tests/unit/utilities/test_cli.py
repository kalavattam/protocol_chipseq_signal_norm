#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Script: test_cli.py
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


import builtins
import importlib.machinery
import io
import sys
import types

import pytest

from protocol_chipseq_signal_norm.utilities import utils_cli
from protocol_chipseq_signal_norm.utilities.utils_check import InputError
from protocol_chipseq_signal_norm.utilities.utils_cli import (
    CLI_ERRORS,
    CapArgumentParser,
    add_help_cap,
    check_opts_apply,
    run_cli,
)


class _RecordingStream(io.StringIO):
    """
    Keep written text readable after 'close()', and count the calls.
    """

    def __init__(self) -> None:
        """
        Start with no text and no 'close()' calls.
        """

        super().__init__()
        self.close_calls = 0

    def close(self) -> None:
        """
        Count the call and leave the buffer open.
        """

        self.close_calls += 1


class _BrokenPipeStream(_RecordingStream):
    """
    Raise 'BrokenPipeError' on 'close()', as flushing into a closed pipe does.
    """

    def close(self) -> None:
        """
        Count the call, leave the buffer open, and raise 'BrokenPipeError'.
        """

        super().close()

        raise BrokenPipeError(32, "Broken pipe")


def test_cap_argument_parser_uses_capitalized_usage(
    capsys: pytest.CaptureFixture[str],
) -> None:
    parser = CapArgumentParser(prog="tool", description="Demo.")
    add_help_cap(parser)

    with pytest.raises(SystemExit) as excinfo:
        parser.parse_args(["--help"])

    assert excinfo.value.code == 0
    assert "Usage:" in capsys.readouterr().out


def test_cap_argument_parser_disables_abbreviation() -> None:
    parser = CapArgumentParser(prog="tool")
    parser.add_argument("--sample-name")

    with pytest.raises(SystemExit):
        parser.parse_args(["--sample", "x"])


def test_default_help_output_remains_exact() -> None:
    parser = CapArgumentParser(prog="tool", description="Demo.")
    add_help_cap(parser)
    parser.add_argument("--value", help="Set a value.")

    assert parser.format_help() == (
        "Usage:\n"
        "tool [-h] [--value VALUE]\n\n"
        "Demo.\n\n"
        "Options:\n"
        "  -h, --help     Show this help message and exit.\n"
        "                 \n"
        "  --value VALUE  Set a value.\n"
    )


def test_pilot_private_help_types_are_not_exported() -> None:
    assert "_HelpExample" not in utils_cli.__all__
    assert "_SectionedHelpConfig" not in utils_cli.__all__


def test_private_sectioned_help_preserves_semantic_lines() -> None:
    command_paragraph = (
        "Command prose remains on one intentionally supplied rendered line "
        "even when that physical output line extends beyond column 79."
    )
    second_command_paragraph = (
        "A second explicitly supplied paragraph remains separate."
    )
    option_paragraph = (
        "Ordinary option prose also remains on one intentionally supplied "
        "rendered line beyond the source-width target."
    )
    bullet = (
        "- nested: This deliberately long bullet remains one physical bullet "
        "line and is never automatically wrapped by the private renderer."
    )
    final_option_paragraph = (
        "A final option paragraph remains separated by one explicit blank."
    )
    parser = CapArgumentParser(
        prog="tool",
        description=f"{command_paragraph}\n\n{second_command_paragraph}",
        _sectioned_help=utils_cli._SectionedHelpConfig(
            usage_rows=(("value",),),
            examples=(
                utils_cli._HelpExample(
                    description="Run the private test command.",
                    command_lines=("tool --value example",),
                ),
            ),
        ),
    )
    parser.add_argument(
        "--value",
        help=(f"{option_paragraph}\n{bullet}\n\n{final_option_paragraph}"),
    )

    rendered = parser.format_help()

    assert len(f"  {command_paragraph}") > 79
    assert len(f"    {option_paragraph}") > 79
    assert len(f"      {bullet}") > 79
    assert rendered == (
        "Usage\n"
        "-----\n"
        "  tool\n"
        "    [--value VALUE]\n"
        "\n"
        f"  {command_paragraph}\n"
        "\n"
        f"  {second_command_paragraph}\n"
        "\n"
        "Options\n"
        "-------\n"
        "  --value VALUE\n"
        f"    {option_paragraph}\n"
        f"      {bullet}\n"
        "\n"
        f"    {final_option_paragraph}\n"
        "\n"
        "Examples\n"
        "--------\n"
        "  1. Run the private test command.\n"
        "    '''bash\n"
        "    tool --value example\n"
        "    '''\n"
    )


def test_cli_errors_are_the_anticipated_input_failures() -> None:
    assert (OSError, EOFError, InputError, UnicodeEncodeError) == CLI_ERRORS


def test_run_cli_returns_what_main_returns(
    capsys: pytest.CaptureFixture[str],
) -> None:
    @run_cli
    def main(argv: list[str] | None = None) -> int:
        return int(argv[0])

    assert main(["0"]) == 0
    assert main(["3"]) == 3
    assert capsys.readouterr().err == ""


@pytest.mark.parametrize(
    ("error", "message"),
    [
        (
            FileNotFoundError(2, "No such file or directory", "in.bedGraph"),
            "[Errno 2] No such file or directory: 'in.bedGraph'",
        ),
        (
            InputError("'--siz_bin' must be positive"),
            "'--siz_bin' must be positive",
        ),
        (EOFError("input ended early"), "input ended early"),
        (
            UnicodeEncodeError("ascii", "\u00e9", 0, 1, "not in range"),
            "'ascii' codec can't encode character '\\xe9' in position 0: not "
            "in range",
        ),
    ],
    ids=["OSError", "InputError", "EOFError", "UnicodeEncodeError"],
)
def test_run_cli_reports_an_anticipated_error_with_status_2(
    capsys: pytest.CaptureFixture[str],
    error: Exception,
    message: str,
) -> None:
    @run_cli
    def main(argv: list[str] | None = None) -> int:
        raise error

    status = main([])

    assert status == 2
    assert capsys.readouterr().err == f"error(test_cli.py::main): {message}\n"


def test_run_cli_reports_a_string_system_exit_with_status_2(
    capsys: pytest.CaptureFixture[str],
) -> None:
    @run_cli
    def main(argv: list[str] | None = None) -> int:
        raise SystemExit("'--coef' has no effect")

    status = main([])

    assert status == 2
    assert capsys.readouterr().err == (
        "error(test_cli.py::main): '--coef' has no effect\n"
    )


@pytest.mark.parametrize("code", [0, 3, None])
def test_run_cli_passes_an_integer_or_none_system_exit_through(
    capsys: pytest.CaptureFixture[str],
    code: int | None,
) -> None:
    @run_cli
    def main(argv: list[str] | None = None) -> int:
        raise SystemExit(code)

    with pytest.raises(SystemExit) as excinfo:
        main([])

    assert excinfo.value.code == code
    assert capsys.readouterr().err == ""


def test_check_opts_apply_refuses_with_an_input_error() -> None:
    # A 'SystemExit' here would escape 'pytest.raises' and fail the test.
    with pytest.raises(InputError) as caught:
        check_opts_apply({"coef"}, "refuse", {"coef": "--coef"}, "'A'", "'B'")

    assert str(caught.value) == (
        "'--coef' is for 'A'; it has no effect with 'B'."
    )


def test_check_opts_apply_treats_an_unknown_act_as_a_bug() -> None:
    with pytest.raises(ValueError, match="'act' must be") as caught:
        check_opts_apply(set(), "stop", {}, "'A'", "'B'")

    assert not isinstance(caught.value, InputError)


@pytest.mark.parametrize(
    "stream_type",
    [_RecordingStream, _BrokenPipeStream],
    ids=["close_succeeds", "close_raises"],
)
def test_run_cli_exits_0_quietly_on_a_broken_pipe(
    monkeypatch: pytest.MonkeyPatch,
    stream_type: type[_RecordingStream],
) -> None:
    stdout = stream_type()
    stderr = stream_type()
    monkeypatch.setattr(sys, "stdout", stdout)
    monkeypatch.setattr(sys, "stderr", stderr)

    @run_cli
    def main(argv: list[str] | None = None) -> int:
        raise BrokenPipeError(32, "Broken pipe")

    status = main([])

    assert status == 0
    assert stderr.getvalue() == ""
    assert stdout.close_calls == 1
    assert stderr.close_calls == 1


@pytest.mark.parametrize(
    "error",
    [
        KeyboardInterrupt(),
        RuntimeError("programmer error"),
        ValueError("programmer error"),
    ],
    ids=["KeyboardInterrupt", "RuntimeError", "ValueError"],
)
def test_run_cli_lets_other_exceptions_propagate(
    capsys: pytest.CaptureFixture[str],
    error: BaseException,
) -> None:
    @run_cli
    def main(argv: list[str] | None = None) -> int:
        raise error

    with pytest.raises(type(error)):
        main([])

    assert capsys.readouterr().err == ""


@pytest.mark.parametrize(
    "entry",
    ["console_script", "python_m"],
)
def test_run_cli_names_the_same_stem_under_both_entry_points(
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
    entry: str,
) -> None:
    def main(argv: list[str] | None = None) -> int:
        raise InputError("bad input")

    # A console-script wrapper runs as '__main__' with no spec and imports
    # 'main' from its module; 'python -m' runs the module itself as '__main__',
    # with a spec that names it.
    entry_module = types.ModuleType("__main__")

    if entry == "console_script":
        entry_module.__spec__ = None
        module_name = __name__
    else:
        entry_module.__spec__ = importlib.machinery.ModuleSpec(__name__, None)
        module_name = "__main__"

    monkeypatch.setitem(sys.modules, "__main__", entry_module)
    entry_main = types.FunctionType(
        main.__code__,
        {
            "__name__": module_name,
            "__builtins__": builtins,
            "InputError": InputError,
        },
        "main",
        main.__defaults__,
    )

    status = run_cli(entry_main)([])

    assert entry_main.__module__ == module_name
    assert status == 2
    assert capsys.readouterr().err == "error(test_cli.py::main): bad input\n"


def test_sectioned_help_treats_an_unknown_action_as_a_bug() -> None:
    with pytest.raises(ValueError, match="exactly one visible") as caught:
        CapArgumentParser()._action_by_destination("absent")

    assert not isinstance(caught.value, InputError)
