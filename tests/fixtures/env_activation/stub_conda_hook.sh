#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: stub_conda_hook.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


# Stand in for the Conda Shell hook, which 'handle_env' sources. Its 'conda'
# function activates an environment as the drivers need it: it puts the
# fixture's 'tool/' first on 'PATH' and names the environment in
# 'CONDA_DEFAULT_ENV'. Any other call goes to the 'conda' stub.
function conda() {
    local dir_tol

    dir_tol="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../tool" && pwd)"

    case "${1:-}" in
        activate)
            PATH="${dir_tol}:${PATH}"
            export CONDA_DEFAULT_ENV="${2:-}"
            ;;

        *) command conda "$@" ;;
    esac
}
