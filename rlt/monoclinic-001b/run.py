import hashlib
import json
import platform
import subprocess
import time
from pathlib import Path
import sympy


def digest(data):
    return hashlib.sha256(data).hexdigest()


records = []
sections = Path('derivations.md').read_bytes().split(b'## B')[1:]
for i in range(1,11):
    key = f'B{i}'
    section = sections[i-1]
    if not section.startswith(f'{i} '.encode()):
        raise ValueError(key)
    records.append(dict(id=key, kind='derivation', status='PASS', command=None,
                        exit_code=None, wall_s=None, log_sha256=digest(b'## B'+section)))
    cmd = ['python3','check_identities.py',key]
    start = time.monotonic()
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    records.append(dict(id=key, kind='computational', status='FAIL' if p.returncode else 'PASS',
                        command=' '.join(cmd), exit_code=p.returncode,
                        wall_s=round(time.monotonic()-start,4), log_sha256=digest(p.stdout),
                        output=p.stdout.decode()))
    if p.returncode:
        print(p.stdout.decode())
result = dict(python=platform.python_version(), sympy=sympy.__version__, records=records)
if Path('results.json').exists():
    original = json.loads(Path('results.json').read_text())
    def stable(rows):
        return [{k:v for k,v in row.items() if k!='wall_s'} for row in rows]
    if stable(original['records']) != stable(records) or original['sympy'] != result['sympy']:
        raise ValueError('replay differs')
else:
    Path('results.json').write_text(json.dumps(result,indent=2)+'\n')
raise SystemExit(any(row['status']!='PASS' for row in records))
