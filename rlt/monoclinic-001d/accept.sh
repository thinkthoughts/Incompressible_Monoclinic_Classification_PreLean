#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
case "${1:-}" in ""|--external) ;; *) exit 2 ;; esac
parent=0162fdfc81b9f61b2cc553702eeddc17061664b7
git merge-base --is-ancestor "$parent" HEAD
git diff --exit-code "$parent" -- ../.. ':(top,exclude)rlt/monoclinic-001d/**'
for stage in a b c; do
  (cd "../monoclinic-001$stage" && sha256sum --quiet -c EVIDENCE_SHA256SUMS)
done
(cd ../.. && sha256sum --quiet -c rlt/monoclinic-001c/INPUT_SHA256SUMS)
sha256sum -c EVIDENCE_SHA256SUMS
python3 -B - "${1:-}" <<'PY'
import hashlib, json, subprocess, sys
rows = json.load(open('results.json'))['records']
for rec, cmd in zip(rows,['python3 -B freeze.py','python3 -B check.py','bash external.sh'],strict=True):
    if rec['command'] != cmd:
        raise ValueError(cmd)
    if cmd == 'bash external.sh' and sys.argv[1] != '--external':
        print('NOT_RUN online PDF recheck (use --external)')
        continue
    out = subprocess.check_output(cmd.split())
    if out.decode() != rec['output'] or hashlib.sha256(out).hexdigest() != rec['log_sha256']:
        raise ValueError(cmd)
    print(out.decode().strip())
PY
echo 'PASS 001D statement freeze'
