#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
base=ad1b2a08ae97b99386fe137b9d7bff0e97853fe7
parent=aaa5d4e9fa5945159831e5fe479dc4aa2ba3d0ab
freeze=9c2e0b9db295954eb2a880ecea5eddb0c38d6ad4
test "$(git rev-parse "$freeze^")" = "$parent"
git merge-base --is-ancestor "$freeze" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-001c/**'
git diff --exit-code "$freeze" -- TRACE.md independent.py independent.log
sha256sum -c EVIDENCE_SHA256SUMS
tmp=$(mktemp -d)
cleanup() {
    for tree in pinned prior; do
        if test -d "$tmp/$tree"; then git worktree remove "$tmp/$tree"; fi
    done
    rmdir "$tmp"
}
trap cleanup EXIT
git worktree add --quiet --detach "$tmp/prior" "$parent"
bash "$tmp/prior/rlt/monoclinic-001b/accept.sh"
git worktree add --quiet --detach "$tmp/pinned" "$base"
test -z "$(git -C "$tmp/pinned" status --porcelain)"
(cd "$tmp/pinned" && sha256sum --quiet -c "$OLDPWD/INPUT_SHA256SUMS")
python3 replay.py "$tmp/pinned"
test -z "$(git -C "$tmp/pinned" status --porcelain)"
echo 'PASS 001C evidence replay'
