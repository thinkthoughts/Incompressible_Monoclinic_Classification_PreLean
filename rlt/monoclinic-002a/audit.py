"""Run from this directory after lake build. Verify from source, then audit every theorem."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def require(condition, detail):
    if not condition:
        raise SystemExit(detail)


def command(*cmd):
    return subprocess.check_output(cmd, text=True).strip()


def sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


version = command('lake', 'env', 'lean', '--version')
require('version 4.19.0' in version, version)
packages = json.loads(Path('lake-manifest.json').read_text())['packages']
for package in packages:
    root = Path('.lake/packages') / package['name']
    git = ['git', '-C', str(root)]
    require(command(*git, 'rev-parse', 'HEAD') == package['rev'], str(root))
    require(not command(*git, 'status', '--porcelain', '--untracked-files=no'),
            f'modified dependency: {root}')

lib = Path('Cartesian.lean').read_text()
examples = Path('Checks.lean').read_text()
names = re.findall(r'^(?:@\[simp\] )?theorem (\w+)', lib+'\n'+examples, re.M)
require(len(names) == len(set(names)) >= 18, 'incomplete theorem list')
require(not re.search(r'\b(sorry|admit|axiom|unsafe)\b', lib+examples), 'forbidden token')
prefix = 'Evans.Cartesian.'
prints = '\n'.join('#print axioms '+prefix+name for name in names)
records = []
lean = ['lake', 'env', 'lean', '-DwarningAsError=true']
with tempfile.TemporaryDirectory(dir='.') as scratch:
    # Re-elaborate the library and examples together so their audit cannot
    # depend on an old Cartesian.olean in the build directory.
    path = Path(scratch)/'Audit.lean'
    path.write_text(lib+'\n'+examples.removeprefix('import Cartesian')+'\n'+prints+'\n')
    out = command(*lean, str(path))
    for name in names:
        match = re.search(re.escape("'"+prefix+name+"'") +
                          r' (?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])', out)
        require(match, out)
        axioms = sorted((match.group(1) or '').replace(',',' ').split())
        require(set(axioms) <= {'propext','Classical.choice','Quot.sound'}, name)
        records.append(dict(id=name, status='PASS', kind='Lean', axioms=axioms))

    mutations = [
        ('tangency', '(hv : ∀ t, v t 2 = 0)', '(hv : ∀ t, v t 1 = 0)'),
        ('mixedFactor', 'outer a b + outer b a', 'outer a b + outer b a + outer b a'),
        ('omitTerm', 'advect a a x + divV a x • a x', 'advect a a x'),
    ]
    for label, old, new in mutations:
        require(old in lib, label)
        changed = lib.replace(old,new,1)
        path.write_text(changed)
        p = subprocess.run([*lean,str(path)], text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT)
        require(p.returncode == 1 and 'error:' in p.stdout and
                any(m in p.stdout.lower() for m in ('unsolved goals','type mismatch')),
                label+' unexpected result: '+p.stdout)
        records.append(dict(id=label, kind='negative', status='PASS',
                            exit_code=p.returncode, input_sha256=sha(changed)))

result = dict(lean=version, packages={p['name']:p['rev'] for p in packages},
              output_sha256=sha(out+'\n'), records=records)
outputs = {'axioms.txt':out+'\n','results.json':json.dumps(result,indent=2)+'\n'}
for file,content in outputs.items():
    if sys.argv[1:] == ['--record']:
        Path(file).write_text(content)
    else:
        require(Path(file).read_text()==content, 'replay mismatch: '+file)
print(f'PASS {len(names)} declarations, {len(mutations)} rejected mutations')
