"""Stationary restriction at spin minus one. All vectors are hatted."""
from direction import *
params=[s,b,k,e]
origin={s:-1,b:1,k:-2,e:0}
sub={y:Y,W0:W}
sigma={s:-1,y:-1,W0:2}
br=one[2,:]-one[5,:]
er=one[3,:]-one[1,:]
def test():
    f,g,r,m=initial()
    assert not v.atoms(sp.Float)
    X=c.subs(sub)
    A0,B0,R0=[A.subs(sigma) for A in [f,g,r]]
    O=close(R0,[A0,B0])
    assert O.rows==16
    U=Mat.hstack(E*T,*[T.diff(q) for q in (a,s,z0,y,W0)]).subs({a:1,z0:2})
    check(r*U)
    check(g*U)
    J=one[[0,2,8,10,17,23],:]
    L=(J*U).inv()*J
    check(f*U-U*L*f*U)
    assert U.subs(sigma).rank()==6
    check(stack(p,j,br,er,trow)*v-Mat([1,k,b,e,0]))
    check((f.subs(sub)+3*one)*v)
    check(r.subs(sub)*v)
    gv=ex(g.subs(sub)*v)
    check(gv-U.subs(sub)*L.subs(sub)*gv)
    J0=Mat([s,Y,W,k]).jacobian(params).subs(origin)
    assert J0.det()==-sp.Rational(2055,2)
    print("Horizontal kernel and polynomial direction checked. Parameter Jacobian",J0.det())
    base=X.subs(origin);q=v.subs(origin)
    check(base-c.subs(sigma))
    check(q-Mat([26,-26,111,-26,-26,-39,-3,-3,-52,18,77,-137,77,-77,-13,-49,49,
       -154,16,306,306,-252,-252,612])/150)
    D0=m+E[:23,:]+(s+1)*jac(rotation,c)
    nv=stack(ex(D0.subs(sub)*v),Mat([0]))
    P=(p*nv)[0]
    flow=ex(Mat([s-Y,(br*nv)[0]-b*P,(j*nv)[0]-k*P,(er*nv)[0]-e*P]))
    check(Mat([2*P+8*b-e+2*k+4*s]))
    check(2*flow-Mat([2*(s-Y),8*b*b-b*e+2*b*k+4*b*s+4*b-2*k*s,
            k*(8*b-e+2*k+8*s+4),8*b*e-8*b-e*e+2*e*k+4*e*s+2*e-4*k]))
    check(flow.subs(origin))
    check(Mat([Y]).jacobian(params)*flow-Mat([W+2*Y]))
    Jm=flow.jacobian(params).subs(origin)
    assert Jm==Mat([[-5,-17,-7,13],[4,6,2,-half],[-8,-8,-2,1],[0,-4,-2,1]])
    print("Normal linearization",Jm)
    # Reconstruct the single square equation indexed by row 27.
    A=stack(A0+6*one,R0)
    H=walk[0]+ff
    Q=evaluate(H,base,q)
    rows=list(A.T.rref()[1])
    assert len(rows)==24
    z=-A[rows,:].inv()*Q[rows,:]
    check(A*z+Q)
    diff=[]
    for t0 in params:
        dx=X.diff(t0).subs(origin)
        dq=v.diff(t0).subs(origin)
        D=stack(f,r)
        dA=sum((D.diff(t).subs(sigma)*dx[i] for i,t in [(8,s),(17,y),(23,W0)]),sp.zeros(40,24))
        dQ=evaluate(H,base+s*dx,q+s*dq).applyfunc(lambda t:t.coeff(s,1))
        diff.append(dA*z+dQ)
    diff=Mat.hstack(*diff)
    residual=diff-A*A[rows,:].inv()*diff[rows,:]
    h=residual[27,:]
    assert h[0]
    h=h/h[0]
    assert h==Mat([[3291640,729746,-1280947,3812759]])/3291640
    print("Pivot rows",rows,"normalized row 27",h)
    for l in [1,2]:
        m1=stack(Jm-l*sp.eye(4),h)
        assert m1.rank()==4
        print("Excluded normal rate",l)
if __name__=="__main__":test()
