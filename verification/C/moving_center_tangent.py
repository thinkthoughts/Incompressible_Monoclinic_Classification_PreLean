"""Exact infinitesimal determinantal obstruction at a fixed pressure center.

This is one piece of the exponential-polynomial separation argument.  The
root note gives the separate high-jet-kernel and coefficient-continuation
lemmas needed to turn it into a theorem about arbitrary center motion.
"""
import sys,json
from pathlib import Path
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parent))
from probe_moving_center import matrix

def dense(rows,n):
    return s.MutableSparseMatrix(len(rows),n,{(i,j):v for i,r in enumerate(rows) for j,v in r.items()})

rows,jets=matrix();M0=dense(rows,len(jets))
Ma=dense(matrix(aa=[0,1])[0],len(jets))-M0
Mb=dense(matrix(bb=[0,1])[0],len(jets))-M0
x,y=s.symbols('x y',real=True)
f=1/s.sqrt(x*x+y*y)
kv=s.Matrix([s.simplify(s.sqrt(13)*s.diff(f,x,i,y,j).subs({x:2,y:3})) if k==0 else 0 for i,j,k in jets])
assert M0*kv==s.zeros(M0.rows,1)
print('matrix and physical kernel constructed',flush=True)
L=s.Matrix.hstack(*M0.T.nullspace()).T
print('left nullspace constructed',L.shape,flush=True)
T=L*s.Matrix.hstack(Ma*kv,Mb*kv)
print('tangent obstruction rank',T.rank(),flush=True)
assert T.rank()==2
out={'matrix_shape':list(M0.shape),'left_kernel_dimension':L.rows,
     'physical_kernel_value':str(kv[0]),'tangent_obstruction':[[str(a) for a in T.row(i)] for i in range(T.rows)],
     'tangent_rank':T.rank()}
Path('moving_center_tangent.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2),flush=True)
