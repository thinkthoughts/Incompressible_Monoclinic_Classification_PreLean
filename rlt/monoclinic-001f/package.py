import hashlib
import json
import subprocess
from pathlib import Path

sub = Path('submission')
titles = {'pressure':'Polar constants, quadratic cylinder and diagonal plane pressure identities',
          'obstructions':'Nonzero Cartesian curls for the specified Q and sheared F5 examples'}
requirements, claims, checks = [], [], {}
for key,title in titles.items():
    requirements.append(dict(id=key,title=title,mandatory=True,verification='semantic'))
    claims.append(dict(requirement=key,status='PASS',basis='READ',evidence=['evidence/mechanics.json']))
    checks[key] = [dict(engine='command',argv=['{python}','-I','{assets}/alternate.py',key],
                        timeout=60,expect_exit=0,expect_stdout='^RESULT PASS$')]
for file,doc in [('requirements',dict(requirements=requirements)),
                 ('checks',dict(assets=['alternate.py'],checks=checks)),
                 ('submission/compliance',dict(claims=claims))]:
    doc['schema']='rlt-rv/'+file.split('/')[-1]+'/v1'
    Path(file+'.json').write_text(json.dumps(doc,indent=2)+'\n')
(sub/'evidence/mechanics.json').write_bytes(subprocess.check_output(['python3','mechanics.py']))
(sub/'SHA256SUMS').write_text(''.join(hashlib.sha256((sub/f).read_bytes()).hexdigest()+'  '+f+'\n'
                                      for f in ['compliance.json','evidence/mechanics.json']))
