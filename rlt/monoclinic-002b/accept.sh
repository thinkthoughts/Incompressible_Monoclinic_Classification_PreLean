#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=98bcf2c6cbd7c1ddbca733575af4439e107b765a
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-002b/**'
(cd ../monoclinic-002a && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
sha256sum -c EVIDENCE_SHA256SUMS
export MATHLIB_NO_CACHE_ON_UPDATE=1
lake build Pressure
python3 audit.py
