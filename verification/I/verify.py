"""Run from a clean interpreter. Only Python 3 and SymPy are needed."""
from pathlib import Path
import sys,subprocess,os
if not __debug__: raise SystemExit("Leave assertions enabled.")
wd=Path(__file__).resolve().parent
env=os.environ.copy()
env.pop("PYTHONOPTIMIZE",None)
for args in (["audit.py","b"],["audit.py","c"],["exact.py"],["relative.py"],["triangular.py"]):
    print("Checking"," ".join(args),flush=True)
    subprocess.run([sys.executable,"-B",*args],env=env,cwd=wd,check=True)
print("All stated symbolic checks passed.")
