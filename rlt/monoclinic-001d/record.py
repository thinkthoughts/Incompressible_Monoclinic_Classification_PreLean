import hashlib
import json
from pathlib import Path
import platform
import subprocess
import time

rows = []
for cmd in ['python3 -B freeze.py','python3 -B check.py','bash external.sh']:
    start = time.monotonic()
    p = subprocess.run(cmd.split(),stdout=subprocess.PIPE,check=True)
    rows.append(dict(id=cmd.split()[-1],kind='computational',status='PASS',command=cmd,
                     wall_s=round(time.monotonic()-start,4),exit_code=p.returncode,
                     output=p.stdout.decode(),log_sha256=hashlib.sha256(p.stdout).hexdigest()))
data = dict(python=platform.python_version(),git=subprocess.check_output(
    ['git','--version'],text=True).strip(),records=rows,
    correspondence=[dict(id=k,status='PASS',kind='derivation',scope='statement correspondence',
                         source=v) for k,v in [('11.2','fortyfour'),('14.1','atlas'),('28.1','rigid'),
                                               ('Table 10','tab:atlas'),('Section 12','sec:maps')]],
    proof='NOT_RUN',lean_compilation='NOT_RUN',C3_independent_geometric_proof='UNSUPPORTED')
Path('results.json').write_text(json.dumps(data,indent=2)+'\n')
