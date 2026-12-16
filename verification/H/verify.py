"""Build in a temporary directory. No precomputed circuit is read."""
import os,sys,subprocess,tempfile
from pathlib import Path
from sympy import isprime
root=Path(__file__).resolve().parent
env=os.environ.copy()
env.pop("PYTHONOPTIMIZE",None)
if not __debug__:raise SystemExit("Keep assertions enabled.")
with tempfile.TemporaryDirectory(dir=root) as wd:
    def run(*args):
        subprocess.run(args,cwd=wd,env=env,check=True)
    run(sys.executable,"-B",root/"input.py")
    for prime in (1009,1013):
        assert isprime(prime)
        run("g++","-std=c++17","-O3","-DPRIME="+str(prime),root/"local.cpp","-o","local")
        run("./local")
    run(sys.executable,"-B",root/"charts.py")
print("All stated symbolic checks passed.")
