"""Horizontal and relative tests at spin -1/2 and the rank curve."""
from station import *
def char(V,D):
    ix=list(V.T.rref()[1])
    M=V[ix,:].inv()*(D*V)[ix,:]
    check(V*M-D*V)
    return sp.factor(M.charpoly(sp.Symbol('x')).as_expr())
def obs(F,G,R):
    # Common reduced choice of rows at -1/2.
    C=stack(R[:9,:],R[:2,:]*F)
    return stack(C,C*F,C*G)
def curve(F,G,R):
    f,g,r,_=initial()
    dom=sp.QQ.poly_ring(s)
    def dm(x):return DM.from_Matrix(x.subs({y:-2*s*s,W0:-8*s**3})).convert_to(dom)
    A,B,H=map(dm,[f,g,r])
    C=H.extract(range(9),range(24)).vstack(H.extract(range(2),range(24))*A)
    assert len(C.vstack(C*A,C*B).transpose().rref()[1])==11
    print("Q has generic rank 11 along the parameterized curve")
    t0={s:-half,y:-half,W0:1}
    Q=obs(F,G,R)
    O=close(R,[F,G])
    assert O.rows==len(Q.rref()[1])==11
    check(Q*ker(O))
    left=ker(Q.T).T
    dd=[]
    for z in [y,W0]:
        dF,dG,dR=[A.diff(z).subs(t0) for A in [f,g,r]]
        C=Q[:11,:]
        dC=stack(dR[:9,:],dR[:2,:]*F+R[:2,:]*dF)
        dd.append(stack(dC,dC*F+C*dF,dC*G+C*dG))
    for l in [1,2]:
        U=ker(stack(Q,(F-l*one)**8))
        D=Mat.hstack(*[left*h*U for h in dd])
        assert U.cols==2*l and len(D.rref()[1])==4
        print("Eigenvalue",l,"full positive block",U.cols,"two transverse derivative blocks have rank 4")
def helpers(o):
    f,g,r,n=initial()
    t0={s:o,y:o,W0:-2*o}
    F,G,R,N,S=[q.subs(t0) for q in [f,g,r,n+E[:23,:]+(1+s)*jac(rotation,c),c]]
    O=close(R,[F,G])
    rel=close(R[:,:23],[F[:23,:23],G[:23,:23],N[:23,:23]])
    U=Mat.hstack(E*T,*[T.diff(t) for t in (a,s,z0,y,W0)]).subs({a:1,z0:2}).subs(t0)
    check(O*U)
    check(rel*U[:23,:])
    B=stack(O,rel.row_join(sp.zeros(rel.rows,1)))
    return F,G,R,N,S,O,rel,U,B
def square(data,l,projected,show=False):
    F,G,R,N,S,O,rel,U,B=data
    Z=Mat.hstack(E*S,evaluate(rotation+[[]],S))
    pick=list(Z.T.rref()[1])
    P=Z[pick,:].inv()*one[pick,:] if projected else sp.zeros(2,24)
    Q=one-Z*P
    V=stack(B,P,Q*(F-l*one)).nullspace()
    M=stack(Q*(F-2*l*one),R,R*G,P)
    def q(v):
        a0=evaluate(walk[0]+ff+walk[1],S,v)
        alpha,beta=P*F*v
        qh=lambda u:evaluate(ff,S,u)
        # gh is formed before projecting the field to the slice.
        return stack(Q*(a0[:24,:]-alpha*E*v-beta*jac(rotation+[[]],S)*v),
                     a0[24:40,:],qh(G*v+v)-qh(G*v)-a0[24:40,:]+R*a0[40:,:],sp.zeros(2,1))
    X=Mat.hstack(*[q(v) for v in V])
    assert len(V)<=2
    if len(V)==2:X=X.row_join(q(V[0]+V[1])-X[:,0]-X[:,1])
    W=basis(ker(M.T).T*X).rref()[0]
    print("square test",l,"projected",projected,"dimension",len(V),"residual",W)
    if show:print(stack(p,j,trow)*Mat.hstack(*V))
    return V,W
def test():
    d=helpers(-half)
    F,G,R,N,S,O,rel,U,B=d
    x=sp.Symbol('x')
    assert char(ker(O),F)==x**4*(x-2)**4*(x-1)**2*(x+2)*(x+3)**2
    assert char(U,F)==x**4*(x-2)**2
    assert rel.rows==12
    # N maps surviving conormal directions by the identity modulo T.
    K=ker(rel)
    assert len(U[:23,:5].row_join((N[:,:23]-sp.eye(23))*K).rref()[1])==5
    print("Spectra, tangent comparison and relative normal identity checked")
    curve(F,G,R)
    for l in [-3,-2,1,2]:
        V,W=square(d,l,l>0)
        if l!=2:assert W==sp.eye(1)
        else:
            assert W==Mat([[1,sp.Rational(1,4),1]])
            check(p*Mat.hstack(*V)-Mat([[2,1]]))
            assert len(U.row_join(V[0]-2*V[1]).rref()[1])==6
            print("Only a tangent to the null family passes the rate-two test.")
if __name__=='__main__':test()
