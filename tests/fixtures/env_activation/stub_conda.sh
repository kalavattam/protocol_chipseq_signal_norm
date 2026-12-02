#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: stub_conda.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


# Answer the two calls that 'handle_env' makes before it sources the hook: the
# base directory, whose 'etc/profile.d/conda.sh' is the hook stub, and the
# environment list, which names only 'env_protocol'.
case "${1:-}:${2:-}" in
    info:--base) cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd ;;
    env:list)    printf '%s\n' env_protocol ;;

    *)
        echo "error(conda):" \
            "test stub does not handle 'conda $*'." >&2
        exit 1
        ;;
esac
