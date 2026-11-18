#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build
if command -v tectonic >/dev/null 2>&1; then
  tectonic --keep-logs --keep-intermediates --outdir build main.tex
  tectonic --keep-logs --keep-intermediates --outdir build si.tex
elif command -v latexmk >/dev/null 2>&1; then
  latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
  latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build si.tex
else
  echo 'Install Tectonic or latexmk with the ACS achemso package.' >&2
  exit 1
fi
cp build/main.pdf main.pdf
cp build/si.pdf si.pdf
