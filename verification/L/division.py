"""Linearize the divided equations on the J+ chart of the blow-up."""
from station import *
v=Mat([26,-26,111,-26,-26,-39,-3,-3,-52,18,77,-137,77,-77,-13,-49,49,
       -154,16,306,306,-252,-252,612])/150
def calc():
    c=family().subs(s,-1)
    H=jac(walk[0],c)-2*E
    G=jac(walk[1],c)
    R=jac(ff,c)
    N=jac(normal,c)+E[:23,:]
    P=2*one[5,:]-one[7,:]-one[6,:]+2*one[2,:]
    ll=sp.Symbol("rho")
    Y=Mat([ll**wt*T[i] if i<23 else W0 for i,wt in enumerate(weights)])
    par=[ll,a,s,z0,y,W0]
    sub=dict(zip(par,[1,1,-1,2,-1,2]))
    check(Y.subs(sub)-c)
    U0=Y.jacobian(par)
    U=U0.subs(sub)
    J=one[[0,2,8,10,17,23],:]
    B=(J*U).inv()*J
    T1=one-U*B
    n=T1*v
    assert (P*n)[0]==1
    Q=T1-n*P
    L=ker(stack(J,P))
    T2=L.row_join(n).row_join(U)
    L0=T2.inv()[:17,:]
    check(L*L0-Q)
    rows=ff+walk[0]+walk[1]+normal
    ev=lambda v:evaluate(rows,c,v)
    base2=ev(n)
    mixed=Mat.hstack(*[ev(n+u)-ev(u)-base2 for u in U.columnspace()])
    def mm(i,k):return mixed[i:i+k,:].row_join(base2[i:i+k,:])
    V=mm(0,16).row_join(R*L)
    check(R*n)
    assert V[0,5]==-half
    ids=[i for i in range(16) if V[i,5]]
    J1=U.row_join(n).row_join(sp.zeros(24,17))
    A=[]
    for ix,D,k,l in [(0,H,16,-3),(1,G,40,0),(2,N,64,0)]:
        if ix==2:D=stack(D,sp.zeros(1,24))
        b=B*D*n
        check(Q*D*n)
        assert (P*D*n)[0]==l
        tr=B*D*J1
        adj=(U0*b).jacobian(par).subs(sub)
        J2=mm(k,24 if ix!=2 else 23)
        if ix==2:J2=stack(J2,sp.zeros(1,7))
        J2[:,:6]-=adj
        D2=stack(tr,l*one[6,:],L0*J2.row_join((D-l*one)*L))
        if ix==2:
            i=ids[0];D2[5,:]=-(V*D2)[i,:]/V[i,5]
        A.append(D2)
    S=close(V,A)
    assert S.rows==16
    K=ker(S)
    check((one[0,:]+one[4,:])*L*K[7:,:])
    assert K[:7,:].rank()==7
    assert (A[1]*K).rank()==1
    check((A[1]*K)[:6,:]-Mat([2,-1,0,-4,-2,24])*K[6,:])
    print("Divided graph, dh[0]/dw = -1/2, row rank 16, d(t/p) vanishes on kernel")
    x=sp.Symbol("x")
    for D,target in zip(A,[x**5*(x-2)**2*(x+3), x**8, x**3*(x-2)*(x-1)*(x+1)**2*(x+2)]):
        k=list(K.T.rref()[1])
        M=K[k,:].inv()*(D*K)[k,:]
        check(D*K-K*M)
        assert not sp.expand(M.charpoly(x).as_expr()-target)
        print("Available characteristic polynomial",sp.factor(target))
    print("Rank-one action of G checked")
if __name__=='__main__':calc()
