#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=20cc9542ead9fb6f8c401c1bdfaad0cff237bf57
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-002i/**'
(cd ../monoclinic-002h && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002g && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002f && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002e && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002d && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002c && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002b && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002a && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
sha256sum -c EVIDENCE_SHA256SUMS
export MATHLIB_NO_CACHE_ON_UPDATE=1
lake build Review
python3 audit.py
python3 check.py
