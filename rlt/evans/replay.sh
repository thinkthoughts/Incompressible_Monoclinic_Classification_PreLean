#!/usr/bin/env bash
# Run from a full clone. All checkouts occur in a new, disposable clone.
set -euo pipefail
cd "$(dirname "$0")/../.."
case "${1:-}" in
  "") stages=i ;;
  --all) stages=abcdefghi ;;
  *) echo "Usage: bash rlt/evans/replay.sh [--all]" >&2; exit 2 ;;
esac
pin=33a481ee7f978968c83fe0db9c82b553905501b8
git cat-file -e "$pin^{commit}"
python3 -c 'import sympy, sys; sys.exit(0 if sympy.__version__=="1.14.0" else "Install sympy==1.14.0")'
dir=$(mktemp -d)
echo "Replay directory: $dir"
exec > >(tee "$dir/replay.log") 2>&1
trap 'echo "FAIL at line $LINENO"' ERR
date -u
uname -sm
git clone --quiet --no-checkout --no-local . "$dir/src"
cd "$dir/src"
packages=${EVANS_PACKAGES:-"$dir/packages"}
[[ "$packages" = /* ]]
mkdir -p "$packages"
for ((j=0;j<${#stages};j++)); do
  stage=${stages:j:1}
  project="rlt/monoclinic-002$stage"
  rev=$(git log -1 --format=%H "$pin" -- "$project")
  git switch --quiet --detach "$rev"
  echo "002$stage $rev"
  mkdir -p "$project/.lake"
  ln -s "$packages" "$project/.lake/packages"
  bash "$project/accept.sh"
  git diff --exit-code HEAD
done
test "$(git rev-parse HEAD)" = "$pin"
python3 - <<'PY'
import json, pathlib
files=sorted(pathlib.Path("rlt").glob("monoclinic-002?/results.json"))
counts=[]
for f in files:
    records=json.loads(f.read_text())["records"]
    if any(r["status"]!="PASS" for r in records):
        raise SystemExit(str(f))
    counts.append(sum(r["kind"]=="Lean" for r in records))
if counts != [18,25,14,16,24,26,23,37,7]:
    raise SystemExit(str(counts))
print("Recorded declarations across 002A–I:",sum(counts))
PY
echo "PASS acceptance stages $stages at $pin"
