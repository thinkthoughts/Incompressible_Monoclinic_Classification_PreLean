#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=57bcda468d2678cd3f6fef3c7cba9f36cef37f4c
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-002c/**'
(cd ../monoclinic-002b && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002a && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
sha256sum -c EVIDENCE_SHA256SUMS
export MATHLIB_NO_CACHE_ON_UPDATE=1
lake build Frame
python3 audit.py
