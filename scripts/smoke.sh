#!/usr/bin/env bash
# SPDX-License-Identifier: MIT OR Apache-2.0
set -eu
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export FREECAD_USER_HOME="$tmp/" XDG_CONFIG_HOME="$tmp/config" XDG_DATA_HOME="$tmp/data" QT_QPA_PLATFORM=xcb
mkdir -p "$tmp/Mod"
unzip -q "$1" -d "$tmp/Mod"
export PYTHONPATH="${FREECAD_LIB:-/usr/lib/freecad/lib}"
xvfb-run -a timeout 100 python3 scripts/freecad_smoke.py
