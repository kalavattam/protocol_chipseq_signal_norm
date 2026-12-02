#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: stub_tool_fail.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


echo "error(${0##*/}):" \
    "test stub called; a dry run must not run it." >&2
exit 1
