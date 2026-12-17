import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import sympy

root = Path(sys.argv[1]).resolve()
tasks = ['C/audit_moving_center.py','atlas/assessor_fibre.py','C/verify_radial_rotation.py','C/verify_leaf_obstructions.py',
         'C/verify_rotation_center.py','C/affine_radial_certificate.py','N/verify.py','O/verify.py','U/verify.py']


def sha(data):
    return hashlib.sha256(data).hexdigest()


def run(path):
    with tempfile.TemporaryDirectory() as temp:
        local = path == 'independent.py'
        group = path.split('/')[0]
        if local:
            cwd = Path.cwd()
        else:
            cwd = shutil.copytree(root/'verification'/group, Path(temp)/group)
        script = Path(path).name
        cmd = ['python3','-B',script]
        before = time.monotonic()
        p = subprocess.run(cmd,cwd=cwd,env=dict(os.environ,PYTHONHASHSEED='0'),
                           stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        elapsed = round(time.monotonic()-before,3)
        if p.returncode or (local and p.stdout != Path('independent.log').read_bytes()):
            raise RuntimeError(path,p.stdout[-1000:])
        if script == 'affine_radial_certificate.py':
            name = 'affine_radial_certificate.json'
            if json.loads((cwd/name).read_text()) != json.loads((root/'verification/C'/name).read_text()):
                raise ValueError(name)
        print(path,elapsed,flush=True)
        return dict(id=path,kind='computational',status='PASS',command=' '.join(cmd),
                    exit_code=p.returncode,wall_s=elapsed,log_sha256=sha(p.stdout),
                    output=p.stdout.decode())


with concurrent.futures.ThreadPoolExecutor(4) as pool:
    results = list(pool.map(run,['independent.py']+tasks[::-1]))
target = Path('results.json')
if '--record' in sys.argv:
    target.write_text(json.dumps(dict(python=platform.python_version(),sympy=sympy.__version__,
        compiler=subprocess.check_output(['g++','-dumpfullversion'],text=True).strip(),
        records=results),indent=2)+'\n')
else:
    old = json.loads(target.read_text())
    if old['sympy'] != sympy.__version__:
        raise ValueError('SymPy version')
    for row in old['records']+results:
        del row['wall_s']
    if results != old['records']:
        raise ValueError('output differs')
