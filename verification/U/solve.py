from functools import lru_cache
from pathlib import Path
import sympy as sp
from sympy import QQ, Matrix as Mat
from sympy.polys.rings import ring
import json
raw=json.load(open('zero.json'))
def read(label):return [[(tuple(mm),QQ(n,d)) for n,d,*mm in row] for row in raw[label]]
H,G,T,Z,ff=map(read,('H','G','N','Z','eq'))
r=sp.S.Half
s=Mat([r,-r,0,-r,-r,0,0,0,1, 0,-1,0,-1,1,0,0,0,0, 0,2,2,0,0,0])
weights=[1]*9+[2]*9+[3]*6
def const(f):return Mat([sp.Rational(dict(h).get((),0)) for h in f])
def jac(f):return Mat([[sp.Rational(dict(h).get((i,),0)) for i in range(24)] for h in f])
def ker(f):return Mat.hstack(*f.nullspace())
one=sp.eye(24);stack=Mat.vstack
J=one[[0,8],:]
orb=Mat.hstack(sp.diag(*weights)*s,const(Z))
pr=one-orb*(J*orb).inv()*J
R=jac(ff)
def basis(B):return B[list(B.T.rref()[1]),:]
P=basis(stack(R,R*jac(H),R*jac(H)**2,R*jac(H)**3,R*jac(H)**4))
assert P.rows==11
U=ker(stack(P,J))
varnames="b x h y u p L d w j r"
wg=[1,2,2,2,3,3,4,4,2,5,5]
b,x,h,y,u,p,l,d,w,j,o=sp.symbols(varnames)
a=one
slots=stack(a[2,:],a[1,:]-a[3,:],a[9,:],a[17,:],a[5,:]-a[2,:],2*a[2,:]+2*a[5,:]-a[6,:]-a[7,:],a[1,:]+a[3,:]+a[4,:],a[4,:],a[23,:],-2*a[2,:]+2*a[5,:]+a[6,:]-a[7,:],jac(G)[23,:]/2)
U=U*(slots*U).inv()
assert (slots*pr*jac(H)*U)**11==sp.zeros(11)
A=stack(jac(H),R,J,slots).row_join(stack(orb.row_join(-U),sp.zeros(29,13)))
assert A.shape==(53,37) and A.rank()==37
ix=list(A.T.rref()[1])
inv=A[ix,:].inv()*sp.eye(A.rows)[ix,:]
def build():
 rows=[q[:] for q in H+ff]+[[] for _ in range(12)]+[[(mm,z/QQ(2)) for mm,z in G[-1]]]
 for i in range(24):
    rows[i].append(((i,24),QQ(weights[i])))
    for mm,cc in Z[i]:rows[i].append(((25,)+mm,cc))
 return rows
def calcrows(f,ns,deg,mindeg=0):
 @lru_cache(None)
 def calc(mm,k):
    if not mm:return A0.one if k==0 else A0.zero
    if k<len(mm):return A0.zero
    if len(mm)==1:return ns[k][mm[0]] if k<len(ns) else A0.zero
    return sum((ns[i][mm[0]]*calc(mm[1:],k-i) for i in range(1,min(k-len(mm)+2,len(ns))) if ns[i][mm[0]]),A0.zero)
 return [sum((c*calc(mm,deg) for mm,c in row if mindeg<=len(mm)<=deg),A0.zero) for row in f]
A0,*xs=ring(varnames,QQ)
def mv(B,x):
 return [sum((w*QQ.convert(q) for q,w in zip(row,x) if w and q),A0.zero) for row in B.tolist()]
def dr(v,f):return sum((t*f.diff(i) for i,t in enumerate(v) if t),A0.zero)
def show(row):
 return {i:sp.factor(t.as_expr()) for i,t in enumerate(row) if t}
def cal(end):
 hh=build()
 Y=[None]
 rel=[]
 for n in range(1,end+1):
    rhs=calcrows(hh,Y,n,2)
    for i,k in enumerate(wg):
        if k==n:rhs[42+i]-=xs[i]
    for i0 in range(1,n):
        for j0 in range(11):
            if Y[i0][26+j0]:
                if wg[j0]>=i0:raise ValueError("early velocity")
                for h0 in range(24):
                    if n-i0+wg[j0]<len(Y) and n-i0>0:
                        rhs[h0]-=Y[i0][26+j0]*Y[n-i0+wg[j0]][h0].diff(j0)
    sol=mv(-inv,rhs)
    rem=[h0+v0 for h0,v0 in zip(mv(A,sol),rhs)]
    rel.append(rem)
    print('degree',n,'res',len(list(filter(bool,rem))),flush=True)
    Y.append(sol)
 return Y,rel

def other(Y,F):
 Z0=[const(Z)]+[calcrows(Z,Y,n) for n in range(1,len(Y))]
 V=[[A0.zero]*13]; out=[]
 for n in range(1,len(Y)):
    rhs=calcrows(F,Y,n)
    if F==T:rhs=[q+t for q,t in zip(rhs,Z0[n])]
    for i0 in range(1,n):
        rhs=[q+v0*V[i0][0]*w0+t*V[i0][1] for q,v0,w0,t in zip(rhs,Y[n-i0],weights,Z0[n-i0])]
    corr=mv(-(J*orb).inv(),[rhs[0],rhs[8]])
    rhs=[q+t for q,t in zip(rhs,mv(orb,corr))]
    out.append(rhs)
    sol=mv(slots[:10,:len(F)],rhs)
    if F==T:sol[8]=A0.zero
    V.append([*corr,*sol])
 return V,out
def full(Y,F):
 V,out=other(Y,F)
 nmax=len(Y)-1
 rel=[[] for q in range(nmax+1)]
 X=[None]+[v0[2:] for v0 in V[1:]]
 for n in range(1,nmax+1):
    rhs=out[n-1][:]
    for i0 in range(1,n):
        for k,t in enumerate(X[i0]):
            if not t:continue
            assert wg[k]<i0
            rhs=[a0-t*q.diff(k) for a0,q in zip(rhs,Y[n-i0+wg[k]])]
    u= [A0.zero if k0 in [0,8] else t for k0,t in enumerate(rhs)]
    u=[t-a0 for t,a0 in zip(u,mv(U[:len(u),:10],X[n]))]
    X[n].append(mv(slots[10,:len(u)],u)[0])
    u=[t-a0 for t,a0 in zip(u,mv(U[:len(u),10:],X[n][-1:]))]
    rel[n]=u
 return X,rel

def normal(Y):
    V,O=other(Y[:6],T)
    assert const(T)+const(Z)[:23,:]==sp.zeros(23,1)
    for n in range(1,6):
        rhs=O[n-1][:]
        for k,t in enumerate(V[n][2:]):
            assert n>wg[k] or t==({3:xs[8],9:xs[10]-3*xs[4]*xs[8]}.get(k,0) if n==wg[k] else 0)
        for i in range(1,n+1):
            for k,t in enumerate(V[i][2:]):
                if t:rhs=[a-t*q.diff(k) for a,q in zip(rhs,Y[n-i+wg[k]])]
        assert all(not t.diff(10) and not t.diff(8) for t in Y[n][:23]) if n<5 else True
        if n<5:assert not any(rhs)
        else:
            B=sp.zeros(23,1)
            for i,q in zip([11,14,15,16,21,22],[3,-1,12,-4,-16,-32]):B[i]=sp.Rational(q,2)
            B=B.applyfunc(sp.nsimplify)
            R=U[:23,10]
            assert R.row_join(B).rank()==2
            assert rhs==mv(B,[xs[10]-3*xs[4]*xs[8]])
            assert [t.diff(10) for t in Y[5][:23]]==mv(R,[A0.one])
            assert [t.diff(8) for t in Y[5][:23]]==mv(R.row_join(B),[xs[5]-3*xs[4],-xs[5]/QQ(2)])
    print('Two normal rows checked.')
def compute():

    for f in [H,G,ff]:assert not any(const(f))
    Y,F=cal(10)
    X,D=full(Y,G)
    normal(Y)
    for k in range(1,11):
        for i,t in enumerate(wg):
            assert k>t or not Y[k][26+i]
            assert k>=t+3 or not X[k][i]
    def expr(v):return [q.as_expr() for q in v]
    f0=[Y[t+1][26+i].as_expr() for i,t in enumerate(wg)]
    g0=[X[t+3][i].as_expr() for i,t in enumerate(wg)]
    rows=[None]+[expr(F[k-1]+D[k]) for k in range(1,11)]
    assert all(not any(v) for v in rows[1:7])
    assert all(not any(rows[k][i] for k in [7,9]) or not any(rows[k][i] for k in [8,10]) for i in range(len(rows[7])))
    return f0,g0,rows

def examples():
 # signed X via a^2=k/(1-k^2); k=m^2; alpha=m/(1-m^4); beta=m^3/(1-m^4)
 K,m,Y0,W0=sp.symbols("K m Y0 W0")
 B,*vars0=ring('K m Y0 W0',QQ)
 def convert(h):return B.from_expr(sp.sympify(h))
 def fun(f,o):
    return [sum((c*sp.prod(o[i] for i in mm) for mm,c in row),B.zero) for row in f]
 for t in (0,1):
    a=(1+t)*m**2*K
    X=[0,-a-m**4*K,t*m*(1-m**2)*K/2,a-m**4*K,0,t*m*(1+m**2)*K/2,t*m*(1-m**2)*K,t*m*(1+m**2)*K,0]
    # L = -2m^4 K 
    o=list(map(convert,X+[0]*8+[Y0]+[0]*5+[W0]))
    vel=[convert(2*t*m**i*K) for i in [1,3]]
    def vec(n):return [z-rate*weights[k]*(o[k]+QQ.convert(s[k])) for rate,field in zip(vel,(H,G)) for k,z in enumerate(fun(field[:n],o))]
    for left,right in [(9,17),(18,23)]:
        D=stack(jac(H)[:left,left:right],jac(G)[:left,left:right])
        ixs=list(D.T.rref()[1])
        rhs=vec(left)
        o[left:right]=[sum((QQ.convert(q)*rhs[i] for q,i in zip(row,ixs)),B.zero) for row in (-D[ixs,:].inv()).tolist()]

    rel=convert(K-K*m**4-1)
    assert not (o[9]+convert(t*K*m**2/2)).rem(rel)
    assert all(not q.rem(rel) for q in vec(24)+fun(ff,o))
    assert all(not q.as_expr().subs({m:0,Y0:0,W0:0,K:1}) for q in o)
 print('Both stationary comparisons checked.')

def riccati_family():
    B,a,z,y,w=ring('a z y w',QQ)
    b0=1+z/4
    v=2+z-y
    def sc(f):return f if isinstance(f,type(a)) else B(QQ.convert(f))
    model=list(map(sc,[r,-r,a/2,-r,-r,a/2,a,a,1,(z-6*a*a)/8,-b0,a/2,-b0,b0,-a/2,a,-a,y,
                       (z-6*a*a)/4,v,v,a*(y-1),a*(y-1),w]))
    delta=[t-QQ.convert(q) for t,q in zip(model,s)]
    def evaluate(f):return [sum((c*sp.prod(delta[i] for i in mm) for mm,c in row),B.zero) for row in f]
    assert not any(evaluate(G+ff))
    for i,(t,q) in enumerate(zip(model,evaluate(H))):
        assert q==2*a*weights[i]*t+(a*a-z/2)*t.diff(0)
    print('The moving family and its stationary subfamily checked.')
