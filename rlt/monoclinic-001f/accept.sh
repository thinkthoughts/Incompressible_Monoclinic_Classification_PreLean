#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=373ed291451173656019468239b08b3158c6ee3a
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-001f/**'
(cd ../monoclinic-001d && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
sha256sum --quiet -c EVIDENCE_SHA256SUMS
(cd submission && sha256sum -c SHA256SUMS)
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
lean --version | grep 'version 4.19.0'
lean -DwarningAsError=true Evans.lean > "$tmp/axioms"
cmp axioms.txt "$tmp/axioms"
if grep -qw sorryAx "$tmp/axioms"; then exit 1; fi
# Negative control removes the tangency condition from one of the profiles.
sed 's/(hv : ∀ z, v z 2 = 0)/(hv : ∀ z, v z 1 = 0)/' Evans.lean > "$tmp/Invalid.lean"
if lean "$tmp/Invalid.lean" > "$tmp/error" 2>&1; then exit 1; fi
grep -q 'unsolved goals' "$tmp/error"
python3 -c 'import sympy; assert sympy.__version__ == "1.14.0"'
python3 mechanics.py > "$tmp/mechanics.json"
cmp submission/evidence/mechanics.json "$tmp/mechanics.json"
pin=d432ab1b250b84db3f0033a0c0691091ea18a1a0
git init -q "$tmp/rv"
git -C "$tmp/rv" fetch -q --depth 1 https://github.com/thinkthoughts/rlt-rv.git "$pin"
git -C "$tmp/rv" checkout -q --detach "$pin"
PYTHONPATH="$tmp/rv/src" bash rv.sh "$tmp/ws"
cmp matrix.tsv "$tmp/ws/reports/matrix.tsv"
echo 'PASS 001F scoped replay'
