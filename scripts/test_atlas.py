"""Replay the six nonrigid and foundational calculations. Does not write to verification/."""
import hashlib,sys,subprocess
from pathlib import Path
if not __debug__:raise SystemExit('Assertions must be enabled')
root=Path(__file__).resolve().parents[1]
parts=['verification/atlas/'+key+'.py' for key in ('check_radii','check_forces','check_axis','assessor_fibre')]+['scripts/check_common.py','scripts/check_opening.py']
result=b''
for key in parts:
 p=subprocess.run([sys.executable,'-B',key],cwd=root,stdout=subprocess.PIPE,check=True)
 result+=('=== '+key+'\n').encode()+p.stdout
print(result.decode(),end='')
assert result==(root/'docs/checks/targeted.txt').read_bytes()
assert hashlib.sha256(result).hexdigest()=='e059781bd5b6f21cfb4dafdfe864d8930582a025a9413899c2141d65b75c54b4'
# The only change from the previous receipt removes two obsolete figure numbers.
assert hashlib.sha256(result.replace(b'Flat layers. All eight readings',b'Figures 2 and 4: all eight readings')).hexdigest()=='926a6724b071d05e5fb90a5fda1ed3b0a2e3d4f6588e8375d04bc841a572a2bd'
print('All six programs matched the supplied transcript.')

