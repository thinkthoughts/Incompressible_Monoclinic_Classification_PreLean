"""Check the two-motion calculations and both rotation charts."""
import sys,subprocess as sp
from pathlib import Path
here=Path(__file__).resolve().parent
if not __debug__:raise SystemExit("Enable assertions")
jobs={'E':'check_geometry','E2':'frames cylinder',
      'E3':'geometry pole_stress pole_elimination','E4':'check'}
for k,items in jobs.items():
    for name in items.split():
        print('RUN',k,name,flush=True)
        sp.run([sys.executable,'-B',name+'.py'],cwd=here/k,check=True)
        print('PASS',k,name,flush=True)
print('Symmetry tests passed.')
