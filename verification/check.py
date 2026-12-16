"""Selected independent finite checks. Each script runs in its own working directory."""
from pathlib import Path
import os,subprocess as sp,sys
base=Path(__file__).resolve().parent
jobs=['atlas/check_radii','atlas/check_forces','atlas/check_axis','B/verify','C/verify_radial_rotation','C/verify_leaf_obstructions','C/verify_rotation_center','E/check_geometry','E4/check','F/verify','G/verify','U/audit']
if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):raise SystemExit('Enable assertions.')
for job in jobs:
    path=base/(job+'.py')
    extra=['../T','../M'] if job=='U/audit' else []
    print('RUN',job,flush=True)
    sp.run([sys.executable,'-B',path.name,*extra],check=True,cwd=path.parent)
    print('PASS',job,flush=True)
print('Selected symbolic checks passed. No smooth argument is automated.')
