#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base=ad1b2a08ae97b99386fe137b9d7bff0e97853fe7
freeze=fe7aba00b289aee80bb0fc8f00aa31a4cf0684eb
parent=eb9692f341146601b011d0d378c03b9cd9dd2875
test "$(git rev-parse "$freeze^")" = "$parent"
git merge-base --is-ancestor "$base" "$parent"
git merge-base --is-ancestor "$freeze" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-001b/**'
(cd ../monoclinic-001a && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
git diff --exit-code "$freeze" -- assumptions.tsv derivations.md check_identities.py run.py results.json
sha256sum -c EVIDENCE_SHA256SUMS
unset PYTHONOPTIMIZE
python3 run.py
tmp=$(mktemp -d)
git worktree add --quiet --detach "$tmp/source" "$base"
trap 'git worktree remove "$tmp/source" && rmdir "$tmp"' EXIT
test -z "$(git -C "$tmp/source" status --porcelain)"
python3 reconcile.py "$tmp/source"
test -z "$(git -C "$tmp/source" status --porcelain)"
echo 'PASS 001B independent evidence and upstream replay'
