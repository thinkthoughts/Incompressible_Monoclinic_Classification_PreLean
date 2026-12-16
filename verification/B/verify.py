"""Run the finite checks in a clean interpreter each time."""
from pathlib import Path
import subprocess
import sys
import os
if not __debug__:
    raise SystemExit("Assertions must be enabled.")
root = Path(__file__).resolve().parent
env = os.environ.copy()
env.pop("PYTHONOPTIMIZE",None)
for name in ("pressure", "fibre", "constant", "geometry"):
    print(f"Checking {name}.py", flush=True)
    subprocess.run([sys.executable, "-B", name+".py"], cwd=root, check=True, env=env)
print("All stated symbolic checks passed.",flush=True)
