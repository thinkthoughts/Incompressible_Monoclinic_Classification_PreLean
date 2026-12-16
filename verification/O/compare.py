"""Comparison arrays. The translated model is the one verified in The exit from type B."""
from derive import *
A0,d0,r0=sp.symbols("A d R")
pars=[A0,d0,s,r0]
def model(A,d,s,r):
    u=A/2-(A-d)*s;v=A/2+(A-d)*s
    q=-(u-v)/2-(v-d)*s
    y=-2*r*s
    b=-2*s*s-y+4*r*s
    aa=(-u*u-2*u*u*s+u*d+2*u*d*s+v*v-2*v*v*s-v*d+2*v*d*s-4*d*d*s-2*s*s+2*r*s)/2
    return Mat([half,-half,u,-half,-half,v,d,d,s,(2*u*v-A*d-d*d-s+r)/2,-r,q,-r,r,(u-v)*s-q,d*s,-d*s,y,
              aa,b,b,d*(y-s*s),d*(y-s*s),4*s**3-12*r*s*s])
def tangency():
    A,d,s,r=pars
    M=model(*pars)
    B,*xs=ring("A d s R",QQ)
    vals=[B.from_expr(sp.expand(q)) for q in M]
    @lru_cache(None)
    def mon(m):
        if not m:return B.one
        return mon(m[1:])*vals[m[0]]
    def ev(rows):
        return Mat([sum((mon(m)*QQ.convert(n) for m,n in row),B.zero).as_expr() for row in rows])
    check(ev(ff))
    ZZ=ev(Z)
    speeds=[[2*(d*d+s-r),2*(A*d+s-r),2*s*(2*d-A),2*(-A*s+d*r+d*s)],
          [0,0,4*s*s*(d-A),4*s*s*(d-A)],[-A*(r-s),-d*(r-s),2*r*s,-2*(r*r-3*r*s+s*s)]]
    for H0,speed in zip([*walk,normal],speeds):
        vec=ev(H0)
        check(vec+vec[0]*ZZ[:len(vec),:]-(M.jacobian(pars)*Mat(speed))[:len(vec),:])
    check(2*E*M+ZZ-M.jacobian(pars)*Mat([A,d,2*s,2*r]))
    print("Comparison family on c=1 verified including both horizontal w rows and 23 normal rows")

def verify(V0,rows):
    import motion as mm
    import linear as lin
    family()
    tangency()
    Q=lin.F[:20,:20]
    b0=T.subs({a:0,s:1,z0:0,y:-2,W0:-8})
    check(b0-S)
    tangent=red*T.jacobian([a,z0]).subs({a:0,s:1,y:-2,W0:-8})
    K=lin.ker(lin.closure(lin.mat(rows[3],range(20)),Q))
    spec=sp.factor(lin.rep(Q,K).charpoly().as_expr())
    print("Unshifted normal system",spec)
    assert all(e0 in range(1,6) for e0 in lin.rep(Q,K).eigenvals())
    assert not any(lin.mat(rows[3],range(20))*tangent[:20,:])
    lin.rep(Q,tangent[:20,:])
    x=sp.Symbol("X")
    def rec(pressure,sub):
        sel={xx:sub.get(xx,0) for xx in mm.xx}
        X=S
        for j in range(1,6):
            tmp=[(f if pressure else mm.top(f,j)).as_expr().xreplace(sel) for f in V0[j]]
            X=X+x**j*xb*Mat(tmp)
        return X.applyfunc(sp.expand)
    for ai,vi in [(-sp.Rational(1,4),-sp.Rational(3,16)),(-sp.Rational(3,8),-sp.Rational(15,64))]:
        X=rec(1,{mm.A:ai,mm.V:vi})
        check(X-model((2*ai+1)*x,(2*ai+half)*x,sp.S.One,sp.S.One))
    print('P=1 lines matched through order five')
    aa,yy,zz=mm.A,mm.Y,mm.Z0
    u=aa**3-aa*yy/4
    for values,kind in [({aa:half,mm.V:-3*half/2},0),
                         ({aa:aa,yy:yy,zz:zz,mm.V:-2*aa**2,mm.B:u,mm.C:u,mm.D:2*u,mm.M:-4*aa*u},2)]:
        X=rec(0,values)
        def trunc(q):return sp.Poly(q,x).rem(sp.Poly(x**6,x)).as_expr().expand()
        Q0=T.subs({a:2*X[2],z0:kind*4*X[2]**2,s:1,y:X[17],W0:X[23]},simultaneous=True)
        assert not any((X-Q0).applyfunc(trunc))
    print('P=0 families matched through order five')

