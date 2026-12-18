#!/usr/bin/env bash
# RLT-MONOCLINIC-003A independent Lean controls.
# Usage: bash lean_controls.sh <built rlt/monoclinic-002i directory at pin 33a481e>
# (for example the src/rlt/monoclinic-002i inside the directory printed by rlt/evans/replay.sh)
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
cd "$1"
lake env lean --version
echo "== T1-T3 positive controls (must compile, standard axioms only)"
lake env lean -DwarningAsError=true "$here/lean/AuditTests.lean"
echo "== Hypothesis mutations of appendix_A (each must FAIL to compile)"
tmp=$(mktemp -d)
mutate () {
  label=$1; old=$2; new=$3
  python3 - "$old" "$new" "$tmp/$label.lean" <<'PY'
import sys
src=open('Review.lean').read()
old,new,out=sys.argv[1:]
assert src.count(old)==1, old
open(out,'w').write(src.replace(old,new))
PY
  if lake env lean "$tmp/$label.lean" > "$tmp/$label.log" 2>&1; then
    echo "FAIL $label: mutated statement still compiled"; exit 1
  fi
  grep -q "error" "$tmp/$label.log"
  echo "PASS $label rejected: $(grep -m1 -o 'error: .*' "$tmp/$label.log" | cut -c1-90)"
}
mutate constantNormal '(fr : CompleteOn U u v (outward c))' '(fr : CompleteOn U u v (fun _ => axis 2))'
mutate dropSumTest 'LocalPressure U (dyad v) ∧ LocalPressure U (dyad (u+v)))' 'LocalPressure U (dyad v) ∧ LocalPressure U (dyad v))'
mutate dropSecondMark 'LocalPressure U (dyad v) ∧ LocalPressure U (dyad (u+v)))' 'LocalPressure U (dyad (u+v)) ∧ LocalPressure U (dyad (u+v)))'
mutate signedPositive '(hk : K ≠ 0)
    (h : 2*C^2 + 2*K*S - K^2 = 0)' '(hk : K ≠ 0)
    (h : 2*C^2 - 2*K*S - K^2 = 0)'
echo "PASS all 003A Lean controls"
