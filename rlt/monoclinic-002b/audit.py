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
require(packages[0]['dir'] == './../monoclinic-002a', 'unexpected local dependency')
packages = packages[1:]
for package in packages:
    root = Path('.lake/packages') / package['name']
    git = ['git', '-C', str(root)]
    require(command(*git, 'rev-parse', 'HEAD') == package['rev'], str(root))
    require(not command(*git, 'status', '--porcelain', '--untracked-files=no'),
            f'modified dependency: {root}')

sources = [Path('Pressure')/(m+'.lean') for m in ['Coordinates','Ray','Vortex','Poincare']]
sources.append(Path('Pressure.lean'))
lines = [line for src in sources for line in src.read_text().splitlines()]
imports = sorted({line for line in lines if line.startswith('import ') and
                  not line.startswith('import Pressure.')})
lib = '\n'.join(imports+[line for line in lines if not line.startswith('import ')])+'\n'
names = re.findall(r'^(?:@\[simp\] )?theorem (\w+)', lib, re.M)
require(len(names) == len(set(names)) >= 25, 'incomplete theorem list')
require(not re.search(r'\b(sorry|admit|axiom|unsafe)\b', lib), 'forbidden token')
prefix = 'Evans.Cartesian.'
prints = '\n'.join('#print axioms '+prefix+name for name in names)
records = []
lean = ['lake', 'env', 'lean', '-DwarningAsError=true']
with tempfile.TemporaryDirectory(dir='.') as scratch:
    # Re-elaborate the library in dependency order so the audit cannot
    # depend on an old Pressure.olean in the build directory.
    path = Path(scratch)/'Audit.lean'
    path.write_text(lib+'\n'+prints+'\n')
    out = command(*lean, str(path))
    for name in names:
        match = re.search(re.escape("'"+prefix+name+"'") +
                          r' (?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])', out)
        require(match, out)
        axioms = sorted((match.group(1) or '').replace(',',' ').split())
        require(set(axioms) <= {'propext','Classical.choice','Quot.sound'}, name)
        records.append(dict(id=name, status='PASS', kind='Lean', axioms=axioms))

    mutations = [
        ('workSign', 'F x i • (ContinuousLinearMap.proj', '(-F x i) • (ContinuousLinearMap.proj'),
        ('edgeRate', '(1 / (1 + t^2)) t', '(2 / (1 + t^2)) t'),
        ('missingDiagonal', 'ClosedOn U (divT (dyad (a+b))) := by', 'ClosedOn U (divT (dyad a)) := by'),
    ]
    for label, old, new in mutations:
        require(old in lib, label)
        changed = lib.replace(old,new,1)
        path.write_text(changed)
        p = subprocess.run([*lean,str(path)], text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT)
        expected = 'ring expressions not equal' if label == 'edgeRate' else 'unsolved goals'
        require(p.returncode == 1 and 'error:' in p.stdout and
                expected in p.stdout.lower(),
                label+' unexpected result: '+p.stdout)
        records.append(dict(id=label, kind='negative', status='PASS',
                            exit_code=p.returncode, diagnostic=expected, input_sha256=sha(changed)))

result = dict(lean=version, packages={p['name']:p['rev'] for p in packages},
              output_sha256=sha(out+'\n'), records=records)
outputs = {'axioms.txt':out+'\n','results.json':json.dumps(result,indent=2)+'\n'}
for file,content in outputs.items():
    if sys.argv[1:] == ['--record']:
        Path(file).write_text(content)
    else:
        require(Path(file).read_text()==content, 'replay mismatch: '+file)
print(f'PASS {len(names)} declarations, {len(mutations)} rejected mutations')
