#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=15c61474c44cbe0e8c7f8635c14c264bdda5d599
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-002d/**'
(cd ../monoclinic-002c && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002b && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
(cd ../monoclinic-002a && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
sha256sum -c EVIDENCE_SHA256SUMS
export MATHLIB_NO_CACHE_ON_UPDATE=1
lake build Families
python3 audit.py
