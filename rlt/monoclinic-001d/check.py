"""Guard the frozen quantifier patterns and exercise negative controls."""
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
import json
from freeze import result
import subprocess


def validate(data, lean):
    if data != result:
        raise ValueError('source or structure changed')
    for phrase in [
        '∀ W : M.Law D, ∃ p : M.Pressure D, M.balance D W p',
        '∀ i : Fin 44, ∃ p : M.Pressure D, M.balance D (M.experiment D i) p',
        'M.small D → (Universal M D ↔ M.atlas D)',
        '∀ W : I.Energy D, ∃ p : I.Pressure D, I.balance D W p',
        'F.curlDivUZero ∧ F.curlDivVZero ∧ F.curlDivMixedZero',
        '∀ x : F.Domain, F.plane x ∨ F.polar x ∨ F.shell x',
        'Tests F → F.twistZero ∧ F.straight ∧ F.leaves ∧ LocalRows F',
        'LocalRows F → Tests F',
    ]:
        if phrase not in lean:
            raise ValueError(phrase)


def reject(data, lean):
    try:
        validate(data, lean)
    except ValueError:
        return
    raise RuntimeError('negative control accepted')


expected = json.loads(Path('freeze.json').read_text())
lean = Path('Targets.lean').read_text()
validate(expected, lean)
for row in expected['sources'].values():
    blob = subprocess.check_output(['git','show',expected['baseline']+':'+row['path']])
    chunk = b''.join(blob.splitlines(True)[row['first']-1:row['last']])
    if chunk != row['tex'].encode() or sha256(chunk).hexdigest() != row['sha256']:
        raise ValueError(row['path'])
bad = deepcopy(expected)
bad['table10'].pop(4)
reject(bad, lean)
bad = deepcopy(expected)
bad['laws'][-1][-1] = 0
reject(bad, lean)
reject(expected, lean.replace('∀ W : M.Law D, ∃ p : M.Pressure D',
                              '∃ p : M.Pressure D, ∀ W : M.Law D'))
reject(expected, lean.replace(' ∧ F.curlDivMixedZero',''))
reject(expected, lean.replace('LocalRows F → Tests F','True'))
print('PASS literal ranges, signature patterns and 5 negative controls')
