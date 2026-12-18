#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=ab4d5e4b2e2d61a85a108c7faa2f15373b15a5d3
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-002f/**'
(cd ../monoclinic-002e && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002d && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002c && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002b && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002a && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
sha256sum -c EVIDENCE_SHA256SUMS
export MATHLIB_NO_CACHE_ON_UPDATE=1
lake build Gauss
python3 audit.py
