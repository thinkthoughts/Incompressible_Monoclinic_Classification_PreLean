"""Run checks in separate clean writable trees. Results refer to these particular invocations."""
from pathlib import Path
import os, sys, time, subprocess as sp, concurrent.futures as cf, tempfile, shutil
root=Path(__file__).resolve().parents[1]
out=root/'verification/replays'
jobs={k:[(k,"verify.py")] for k in "HIJKLMNOPQRSTU"}
jobs["K"] += [("K","trial.py"),("K","division.py")]
jobs["O"] += [("O","tables.py")]
jobs["T"] += [("T","center.py"),("T","last_mark.py")]
jobs['fibre']=[('atlas','assessor_fibre.py')]
for s in ["check","supplement","lines"]: jobs[s]=[(".",s+".py")]
for k,cmd in [("P","rebuild.py ../O/equations.txt"),("Q","rebuild.py ../O"),("R","rebuild.py ../O"),("S","rebuild.py ../M"),("T","source.py ../O"),("T","contact_source.py ../M"),("U","audit.py ../T ../M")]:jobs.setdefault(k+"-sources",[]).append((k,cmd))
jobs['Q-sources'].append(('Q','verify.py ../O'))
def run(k):
 with tempfile.TemporaryDirectory() as temp, (out/(k+".txt")).open('w') as log:
  base=Path(temp)/"verification"
  shutil.copytree(root/"verification",base,ignore=shutil.ignore_patterns('logs','replays','__pycache__'))
  for sub,cmd in jobs[k]:
   print(sub,"python -Bu",cmd,file=log,flush=True)
   t=time.monotonic()
   v=sp.run([sys.executable,'-Bu',*cmd.split()],cwd=base/sub,stdout=log,stderr=sp.STDOUT,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
   print('Exit',v.returncode,'seconds',round(time.monotonic()-t,2),file=log,flush=True)
   if v.returncode:return k,False
  return k,True
if __name__=='__main__':
 out.mkdir(exist_ok=True)
 assert __debug__ and not os.environ.get('PYTHONOPTIMIZE')
 ok=True
 with cf.ThreadPoolExecutor(3) as pool:
  for fu in cf.as_completed([pool.submit(run,k) for k in sys.argv[1:] or jobs]):
   k,result=fu.result(); print(k,result,flush=True);ok=ok and result
 if not ok:raise SystemExit(1)
