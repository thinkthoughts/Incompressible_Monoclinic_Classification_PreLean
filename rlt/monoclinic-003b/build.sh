#!/usr/bin/env bash
# Build Spherical-Exclusion-Theorem-A2.pdf; fail on overfull boxes or page count != 2.
# Usage: bash build.sh [OUTPUT.pdf]   (default: overwrite the PDF next to this script)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=$(realpath -m "${1:-$here/Spherical-Exclusion-Theorem-A2.pdf}")
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
cp "$here/Spherical-Exclusion-Theorem-A2.tex" "$tmp/note.tex"
cd "$tmp"
export SOURCE_DATE_EPOCH=1797552000 FORCE_SOURCE_DATE=1   # 2026-12-18T00:00:00Z
for _ in 1 2; do pdflatex -interaction=nonstopmode -halt-on-error note.tex >/dev/null; done
if grep -E "Overfull|Underfull \\\\hbox \(badness 10000" note.log; then echo "layout warning"; exit 1; fi
grep -q "(2 pages," note.log || { grep "pages," note.log; echo "page count != 2"; exit 1; }
cp note.pdf "$out"
echo "built: 2 pages, no overfull boxes"
