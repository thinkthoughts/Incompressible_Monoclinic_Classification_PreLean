"""The -2 contact, including the actual lowest relative generators."""
from cone import *
def verify():
    at={y:-2,W0:-8}
    r,f,g,m=[q[:23,:23].subs(at) for q in (R,F,G,M)]
    L0=close(r,[f,g,m])
    V0=ker(L0)
    ii=list(V0.T.rref()[1])
    B=V0[ii,:].inv()*(m*V0)[ii,:]
    check(V0*B-m*V0)
    x=sp.Symbol('x')
    assert sp.expand(B.charpoly(x).as_expr()-x*(x+1)**2*(x+2)**4*(x+3)**3*(x+4)**3*(x+5))==0
    q=U[:23,[0,2,4]].subs(at)
    check(L0*q)
    i=list(q.T.rref()[1])
    C=q[i,:].inv()*(m*q)[i,:]
    check(m*q-q*C)
    assert sp.expand(C.charpoly(x).as_expr()-x*(x+2)*(x+4))==0
    print('Endpoint normal kernel and three family tangents checked')
    R0=pi.subs(at)
    aa=((one-Y.diff(y)*one[17,:])*R0)[:23,:23]
    ids=[i for i in range(23) if i not in [0,8,17]]
    A0=aa[ids,:]*m[:,ids]
    K0=ker(L0[:,ids])
    i=list(K0.T.rref()[1])
    D=K0[i,:].inv()*(A0*K0)[i,:]
    check(A0*K0-K0*D)
    check(stack(r,f,g)*Y.diff(y)[:23,:])
    assert sp.expand(D.charpoly(x).as_expr()-(x+1)**2*(x+2)**3*(x+3)**3*(x+4)**2*(x+5))==0
    assert len(D.eigenvects())==5 and sum(len(v) for k,n,v in D.eigenvects())==11
    e1=K0*ker(D+sp.eye(11))
    e2=K0*ker(D+2*sp.eye(11))
    assert len((stack(one[2,:],p)[:,ids]*e1).rref()[1])==2
    check((j-2*p)[:,ids]*e1)
    assert any(trow[:,ids]*e2)
    print('Relative rates 1,2,3,4,5 for -M, multiplicities 2,3,3,2,1')
    print('Semisimple linear bound. Lowest coordinates a,p with j=2p. Twist seen at 2.')
if __name__=='__main__':verify()
