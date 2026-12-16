from mult import *
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
A,*g=ring('a e b s Z d U',QQ)
FD=[[A.from_expr(f) for f in w] for w in DP]
def deriv(f,H):
 return sum((f.diff(z)*v for z,v in zip(g,H)),A.zero)
def weight(f):
 if f==0:return 0
 ws=set(sum(i*j for i,j in zip(m,wt)) for m in f.keys())
 assert len(ws)==1
 return ws.pop()
def add(B,f):
 f=f.copy()
 while f:
    m=max(f)
    if m not in B:
        B[m]=f/f[m]
        return
    f-=f[m]*B[m]
def test(F,n):
 B=[{} for i in range(n+1)]
 for f in F:
    if f and weight(f)<=n:add(B[weight(f)],f)
 for d in range(1,n+1):
    for v,w in zip(g,wt):
        if d>w:
            for f in B[d-w].values():add(B[d],v*f)
    for v,w in zip(FD,[1,3]):
        if d>w:
            for f in B[d-w].values():add(B[d],deriv(f,v))
    print("Weight",d,"rank",len(B[d]),flush=True)
 return B
if __name__=="__main__":
    B=test([A.from_expr(f) for f in eq],12)
    assert [len(B[i]) for i in range(6,13)]==[1,4,11,28,60,122,220]
    assert g[-1]**4 in B[12].values()
    print("The pure fourth power of U is an actual rational row.")
