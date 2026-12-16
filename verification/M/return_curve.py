"""At C(0), work with spectral clusters of the entire ambient horizontal matrix."""
from station import *
def verify():
    f,g,r,n=initial()
    sig={y:-2*s*s,W0:-8*s**3}
    t={s:0,y:0,W0:0}
    F,G,R,N=[v.subs(t) for v in [f,g,r,n+E[:23,:]+jac(rotation,c)]]
    lam=sp.Symbol("lambda")
    assert sp.factor(F.charpoly().as_expr())==lam**4*(lam-2)**4*(lam-1)**2*(lam+1)**2*(lam+2)**3*(lam+3)**3*(lam+4)*(lam+5)*(lam+6)**3*(lam+9)
    V=Mat.hstack(E*T,*[T.diff(o) for o in (a,s,z0,y,W0)]).subs({a:1,z0:2}).subs(t)
    rel=close(R[:,:23],[q[:23,:23] for q in [F,G,N]])
    O=close(R,[F,G])
    assert rel.rows==11 and O.rows==9 and len(F.nullspace())==4
    assert len(V.row_join(ker(F)).rref()[1])==6
    dom=sp.QQ.poly_ring(s)
    for l0 in (1,2):
        B=(F-l0*one)**2
        H=ker(B)
        C=Mat.hstack(*B.columnspace())
        Z=H.row_join(C).inv()[H.cols:,:]
        def der(z):
            a0,b0=[M.diff(z).subs(t) for M in [f,r]]
            return b0*H-R*C*(Z*B*C).inv()*Z*(a0*(F-l0*one)+(F-l0*one)*a0)*H
        assert H.cols==2*l0 and len(der(y).row_join(der(W0)).rref()[1])==4
        assert len(V.row_join(H).rref()[1])==8
        check(O*H)
        check(rel*H[:23,:])
        assert len(V[:23,:5].row_join((N-one[:23,:])*H).rref()[1])==5
        A=DM.from_Matrix(f.subs(sig)-l0*one).convert_to(dom)
        W=(A**2).nullspace().to_Matrix().T
        assert W.cols==2*l0
        check(r.subs(sig)*W)
        print("C rate",l0,"ambient cluster size",W.cols,"conormal derivative rank 4, normal action verified")
    Y=c.subs(sig)
    v=evaluate(normal,Y)+(E*Y)[:23,:]+(1+s)*evaluate(rotation,Y)
    check(v-(s+2*s*s)*Y.diff(s)[:23,:])
    print("C stationary curve, normal polynomial motion verified")
if __name__=='__main__':verify()
