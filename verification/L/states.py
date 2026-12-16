"""Construct the horizontal 24-state system and 16 equations from the stresses."""
from pole import *
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix as DM
Mat=sp.Matrix
stack=Mat.vstack
def ex(A):return A.applyfunc(sp.expand)
def check(A):assert not any(ex(A))
# Reuse the last formal slot as w. It is absent in the polynomial coefficients.
w=coords[-1]
hor=[h+[G0[i]+w*L0[i]] for i,h in enumerate([h0,h1])]
pairs0=[-P0[i]+w*M[i] for i in [2,3,4,5,6,8,9,10,11,12]]
c0=brackets[0,1]
assert c0[2]==t
hh=[f-c0[0]*h0[k]-c0[1]*h1[k]-t*n0[k]-base*V[k] for k,f in enumerate(comm(h0,h1)) if 18<=k<=22]
eqs=pairs0+[base-t*w]+hh
ph=[0,1,1,1,0,0,1,0,0]+[1,0,0,0,1,1,0,1,1]+[0,1,0,1,0]+[0]
weights=[1]*9+[2]*9+[3]*6
I=sp.I
def rephase(f,k):
    out=[]
    for powers,c in f.items():
        ids=tuple(j for j,u0 in enumerate(powers) for _ in range(u0))
        v=(sum(ph[i] for i in ids)-k)%4
        assert v%2==0
        out.append((ids,sp.Rational(c)*(-1 if v==2 else 1)))
    return out
def signs(f):
    return sum(e*k for e,k in zip(next(iter(f)),ph))%2
ff=[rephase(f,signs(f)) for f in eqs]
walk=[]
for k in (1,-1):
    row=[]
    for h,f,g in zip(ph,*hor):
        row.append(rephase(f,h)+[(m,k*c) for m,c in rephase(g,h-1)])
    walk.append(row)
E=sp.diag(*weights)
s,y,W0=sp.symbols('s y W')
def centre(i):
    if i==1:
        return Mat([0,-2,0,0,0,0,0,0,s,0,4,0,0,2*s,0,0,0,y,0,4*s*s,-8*s-2*y,0,0,W0])
    assert i==5
    return Mat([0,-3,0,1,0,1,0,2,s,0,9,s,-3,2*s,3,2*s,6,y,-2*s,4*s*s-18,-12*s-2*y,12*s+2*y,-2*s*s-36,W0])
def point(i):
    return centre(i).subs({y:(2 if i==1 else 3)*s,W0:(-8 if i==1 else -18)*s})
def alpha(i):return 0 if i==1 else 2
# Rapid evaluation in QQ[s,y,W]. Expand each monomial once.
def evaluate(H,p,v=None):
    A,*ss=ring("s y W",QQ)
    raw=[A.from_expr(sp.sympify(f)) for f in p]
    extra=[A.from_expr(sp.sympify(f)) for f in v] if v is not None else None
    @lru_cache(None)
    def ev(m,k):
        if not m:return A.one if k==0 else A.zero
        z=raw[m[0]]*ev(m[1:],k)
        if k:z+=extra[m[0]]*ev(m[1:],k-1)
        return z
    def row(r):
        return sum((ev(m,2 if v is not None else 0)*QQ.convert(c) for m,c in r),A.zero).as_expr()
    return Mat([row(f) for f in H])
def jac(H,p):
    deriv=[[[] for j in range(24)] for f in H]
    for row,f in zip(deriv,H):
        for m,c in f:
            for j,k in enumerate(m):row[k].append((m[:j]+m[j+1:],c))
    return evaluate(sum(deriv,[]),p).reshape(len(H),24)
def shape(i):
    h=centre(i)
    check(evaluate(ff,h))
    for f in walk:check(evaluate(f,h)-alpha(i)*E*h)
    # Full unsliced normal contact, N=i*n with character generator -i*P.
    q=point(i)
    an,bn=(-2,-s) if i==1 else (-3,-s)
    normal=[rephase(f+w*g,h-1) for h,f,g in zip(ph,n0,V)]
    rotation=[rephase(-f,h-1) for h,f in zip(ph,P)]
    check(evaluate(normal,q)-an*(E*q)[:23,:]-bn*evaluate(rotation,q))
    assert q[23]==2*an*q[17]
    print("Horizontal centre and normal mark verified",i)
@lru_cache(None)
def system(i):
    p=point(i)
    return [jac(h,p)-alpha(i)*E for h in walk],jac(ff,p),p
def specialize(i,value):
    fs,r,p=system(i)
    return [f.subs(s,value) for f in fs],r.subs(s,value),p.subs(s,value)
def null(A):return DM.from_Matrix(A).nullspace().to_Matrix().T
def basis(R):return R[list(R.T.rref()[1]),:]
def close(R,F):
    R=basis(R)
    while True:
        B=basis(stack(R,*[R*f for f in F]))
        if B.rows==R.rows:return R
        R=B
def ker(A):return Mat.hstack(*A.nullspace())
def observ(fs,r):return stack(r,r*fs[0],r*fs[1])
if __name__=='__main__':
    for i in (1,5):
        shape(i)
        fs,r,p=specialize(i,0)
        print(i,observ(fs,r).rank(),close(r,fs).rows)
