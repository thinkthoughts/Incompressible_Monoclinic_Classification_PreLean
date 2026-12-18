#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=569eaf33552115afca4ff2d4914eb9723eeb6290
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-002e/**'
(cd ../monoclinic-002d && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002c && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002b && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002a && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
sha256sum -c EVIDENCE_SHA256SUMS
export MATHLIB_NO_CACHE_ON_UPDATE=1
lake build Rigidity
python3 audit.py
