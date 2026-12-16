"""Run additional local identities in an isolated copy to avoid changing any inputs."""
from pathlib import Path
import subprocess as sp, sys, shutil, tempfile
root=Path(__file__).resolve().parent
jobs={'A':'mono_normal_pressure_check shearfree_normal_small_check check_azimuthal_normal check_spherical_normal screw_basic_scaled_algebra check_screw_nonbasic',
      'C':'audit_moving_center affine_radial_certificate'}
if not __debug__: raise SystemExit('Enable assertions.')
failed=[]
with tempfile.TemporaryDirectory() as t:
    for code,items in jobs.items():
        directory=Path(t)/code
        shutil.copytree(root/code,directory)
        for name in items.split():
            print('RUN',code+'/'+name,flush=True)
            result=sp.run([sys.executable,'-B',name+'.py'],cwd=directory)
            if result.returncode:failed.append(name)
            else: print('PASS',code+'/'+name,flush=True)
if failed:raise SystemExit('Failed: '+', '.join(failed))
print('Additional checks passed.')
