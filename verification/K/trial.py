"""Diagnostic only. Necessary resonant formal arc, through order eleven."""
from nullfamily import *
def trial():
    c=family().subs(s,-1)
    H=jac(walk[0],c)-2*E
    G=jac(walk[1],c)
    R=jac(ff,c)
    v=Mat([26,-26,111,-26,-26,-39,-3,-3,-52,18,77,-137,77,-77,-13,-49,49,
           -154,16,306,306,-252,-252,612])
    check((H+3*one)*v)
    check(R*v)
    N=jac(normal,c)+E[:23,:]
    O=close(R[:,:23],[H[:23,:23],G[:23,:23],N[:23,:23]])
    check(O*v[:23,:])
    pressure=lambda z:2*z[5]-z[7]-z[6]+2*z[2]
    assert pressure(v)==150 and 2*v[5]-v[7]+v[6]-2*v[2]==-300
    assert not pressure(G*v) and not pressure(N*v)
    assert not v[0]+v[4]
    print("C0 spin -1, candidate pressure pair (-300,150) and rates (-3,0,0)")
    B,X=ring("x",QQ)
    g=[B(QQ.convert(e))+QQ.convert(z)*X for e,z in zip(c,v)]
    for k in range(2,12):
        @lru_cache(None)
        def val(m):
            if not m:return B.one
            return B.from_dict({d:a for d,a in (val(m[1:])*g[m[0]]).items() if d[0]<=k})
        def ev(L):
            return Mat([sum(sp.Rational(val(m).get((k,),0))*a for m,a in f) for f in L])
        L=stack(H+3*k*one,R)
        J=ev(walk[0]+ff)
        ids=list(L.T.rref()[1])
        assert len(ids)==24
        V=-L[ids,:].inv()*J[ids,:]
        check(L*V+J)
        assert V[0]+V[4]==0
        g=[h+QQ.convert(z)*X**k for h,z in zip(g,V)]
    print("F and h consistent on trial curve to degree 11, twist zero to that order only")
if __name__=='__main__':trial()
