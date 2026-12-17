"""Replay upstream in a disposable clean baseline worktree supplied by accept.sh."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

root = Path(sys.argv[1])
rows = []
for path in ['research/check_force.py', 'verification/E/check_geometry.py',
             'verification/atlas/check_forces.py']:
    inputs = [path]
    if path.startswith('research/'):
        inputs.append('research/laws44.tsv')
    cmd = ['python3', path]
    start = time.monotonic()
    p = subprocess.run(cmd, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    rows.append(dict(id=path, kind='computational', status='PASS' if not p.returncode else 'FAIL',
                     command=' '.join(cmd), exit_code=p.returncode,
                     wall_s=round(time.monotonic()-start,4),
                     input_sha256={f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in inputs},
                     log_sha256=hashlib.sha256(p.stdout).hexdigest(), output=p.stdout.decode()))
    p.check_returncode()
file = Path('upstream.json')
if file.exists():
    old = json.loads(file.read_text())
    for row in old + rows:
        del row['wall_s']
    if old != rows:
        raise ValueError('upstream replay differs')
else:
    file.write_text(json.dumps(rows, indent=2)+'\n')
