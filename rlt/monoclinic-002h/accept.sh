#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=fd9886395e819163098141167ec18f6e86da957a
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-002h/**'
(cd ../monoclinic-002g && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002f && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002e && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002d && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002c && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002b && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002a && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
sha256sum -c EVIDENCE_SHA256SUMS
export MATHLIB_NO_CACHE_ON_UPDATE=1
lake build Exclusion
python3 audit.py
