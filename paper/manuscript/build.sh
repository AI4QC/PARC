#!/usr/bin/env bash
# Build SI then main with cross-document references for Tectonic.
set -euo pipefail
cd "$(dirname "$0")"
TECTONIC="${TECTONIC:-$(command -v tectonic || echo "$HOME/anaconda3/envs/catdt/bin/tectonic")}"

echo "==> compiling si.tex"
"$TECTONIC" --keep-intermediates si.tex

echo "==> generating si-xr.tex from si.aux"
python3 gen-si-xr.py

echo "==> compiling main.tex (pass 1)"
"$TECTONIC" main.tex

echo "==> compiling main.tex (pass 2)"
"$TECTONIC" main.tex

echo "==> done: main.pdf si.pdf"
