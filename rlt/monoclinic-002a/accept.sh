#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=5d48ce4b09c7439bac19e8789583754f078e56d2
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-002a/**'
(cd ../monoclinic-001f && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
sha256sum -c EVIDENCE_SHA256SUMS
export MATHLIB_NO_CACHE_ON_UPDATE=1
lake build Cartesian
lake env lean -DwarningAsError=true Checks.lean
python3 audit.py
