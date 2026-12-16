"""Rational polynomial calculation in the first pressure chart."""
import linear as l
from linear import *
from sympy.polys.rings import ring
from sympy import QQ
P,a,t,k,v,b,c,d,y,e,m,n,z=ring("a t k v b c d y e m n z",QQ)
zz=P.zero
one=P.one
free={2:([0,1,3],[t,k,v]),3:([0,1,2,10],[b,c,d,y]),4:([0,3],[e,m]),5:([0,10],[n,z])}
def init(data):
    l.init(data)
    global B,H,G,D,R,det
    g=2*(eye(10)[:,8]+eye(10)[:,9])-first[:,0]/(2*(q-1))
    assert not any((l.B*stack(g,Mat([1,0]))).applyfunc(s.cancel))
    B=l.B[:,[*range(10),11]]
    H,G,D,R,det=[[[ (mm,QQ.convert(cc)) for mm,cc in row] for row in h] for h in [l.H,l.G,l.D,l.R,l.det]]
def add(x,y):return [a+b for a,b in zip(x,y)]
def sub(x,y):return [a-b for a,b in zip(x,y)]
def mul(c,x):return [c*a for a in x]
def dot(A,X):
    return [sum((QQ.convert(c)*x for c,x in zip(row,X) if c and x),zz) for row in A.tolist()]
def part(rows,V,r):
    idx=[[(n,X[i]) for n,X in V.items() if n<=r and X[i]] for i in range(22)]
    @lru_cache(None)
    def val(m,n):
        if not m:return one if n==0 else zz
        if len(m)>n:return zz
        return sum((x*h for k,x in idx[m[0]] if k<=n and (h:=val(m[1:],n-k))),zz)
    return [sum((c*f for m,c in row if len(m)<=r and (f:=val(m,r))),zz) for row in rows]
def ind(rows):
    A={}
    out=[]
    for f in rows:
        u=f
        while u:
            j=max(u)
            if j not in A:
                A[j]=u/u[j]
                out.append(f)
                break
            u=u-u[j]*A[j]
    return out
def factor(x):return s.factor(x.as_expr())
def lin(x,i):
    h=x.diff(i)
    assert h.is_ground and h
    return i-x/next(iter(h.values()))
def swap(F,sub):
    return [x.compose(sub) for x in F]
def act(h,op):
    return sum((h.diff(xx)*f for xx,f in op.items() if f),zz)
def apply(F,op):return [act(x,op) for x in F]
def normal(r,V):
    w=part(D,V,r)
    for i,u in V.items():
        if i<r:w=sub(w,mul(part(det,V,r-i)[0]*i,u[:21]))
    return w
def solve(r,F):
    # P(q) A=F, with q equal to r plus a locally nilpotent operator
    idx,xs=free.get(r,([],[]))
    odd=r%2
    B0=B if odd else stack(q*eye(10)-l.Fe,l.Re)
    C0=B0.diff(q)
    A=B0.subs(q,r)
    K=ker(A)
    assert K.cols==len(idx)
    if idx:K=K*K[idx,:].inv()
    M0=join(A[:,[i for i in range(A.cols) if i not in idx]],C0*K)
    assert rk(M0)==A.cols
    U=piv(M0.T)
    Q=M0[U,:].inv()*eye(M0.rows)[U,:]
    residual=ind(dot(eye(M0.rows)-M0*Q,F))
    nu=dot(Q[A.cols-len(idx):,:],F) if idx else []
    assert len(ind(residual+nu))==len(residual)
    # All generalized terms vanish. Solve with the readings in idx prescribed.
    M1=stack(A,eye(A.cols)[idx,:])
    I=piv(M1.T)
    Y=dot(M1[I,:].inv()*eye(M1.rows)[I,:],F+xs)
    assert len(ind(residual+sub(dot(A,Y),F)))==len(residual)
    return Y,residual
def go(V,r):
    odd=r%2
    ix=list(l.O if odd else l.E)
    if odd:V[r-1][21]=normal(r-1,V)[20]
    w=normal(r,V)
    rhs=[w[i] for i in ix]+mul(-1,part(R,V,r))
    X,eq=solve(r,rhs)
    if odd:
        # correct co-ordinates of the tangent after gauge removal
        u=X[-1]
        V[r-1][20]=u
        V[r-1][21]+=(9-r)*u
        g=2*(eye(10)[:,8]+eye(10)[:,9])-first[:,0]/(2*(r-1))
        X=add(X[:-1],dot(g,[a*u]))
        if r in free:
            pos,syms=free[r]
            X=swap(X,{f:f+f-X[i] for i,f in zip(pos[:-1],syms[:-1])})
    V[r]=[zz]*22
    for i,t0 in zip(ix,X):V[r][i]=t0
    return eq
def setup():
    return {1:dot(first,[a,one])+[zz]*12}
def repl(V,sub):
    for i in V:V[i]=swap(V[i],sub)
