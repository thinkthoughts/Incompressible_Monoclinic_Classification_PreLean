"""Use the action on the ideal of the entire null family at C_0."""
from modes import *
a,z0=sp.symbols("a z")
half=sp.S.Half
u=s+z0/4
v0=2*s**2+s*z0-y
T=Mat([half,-half,a/2,-half,-half,a/2,a,a,s,(z0-6*a*a)/8,-u,a*s/2,-u,u,-a*s/2,
        a*s,-a*s,y,s*(z0-6*a*a)/4,v0,v0,a*(y-s*s),a*(y-s*s),W0])
normal=[rephase(f+w*g,h-1) for h,f,g in zip(ph,n0,V)]
rotation=[rephase(-f,h-1) for h,f in zip(ph,P)]
def family():
    A,*raw=ring("a s z y W",QQ)
    point=[A.from_expr(t0) for t0 in T]
    @lru_cache(None)
    def val(m):
        if not m:return A.one
        return val(m[1:])*point[m[0]]
    def ev(rows):
        return Mat([sum((val(m)*QQ.convert(c) for m,c in f),A.zero).as_expr() for f in rows])
    check(ev(ff))
    check(ev(walk[0])-2*a*E*T-(a*a-z0/2)*T.diff(a))
    check(ev(walk[1]))
    U=Mat.hstack(E*T,*[T.diff(v) for v in (a,s,z0,y)])
    n=Mat([(z0+4*s)/2,-a*(z0+2*s)/2,-(z0*s+4*s*s+2*y)/2,-z0*(z0+2*s),W0-y*(z0+4*s)])
    check(ev(normal)-(U*n)[:23,:])
    # Scale, a, s, z, y and w are independent.
    assert U[[0,2,8,10,17],:].det()!=0
    c=T.subs({a:1,z0:2,y:s,W0:-2*s})
    check(evaluate(rotation,c)-(U*Mat([-2,a,2*s,2*z0,4*y])).subs({a:1,z0:2,y:s,W0:-2*s})[:23,:])
    check(evaluate(normal,c)+(E*c)[:23,:]+(s+1)*evaluate(rotation,c))
    print("Null family and C0 motion verified")
    return c
def matrices():
    c=family()
    H,G=[jac(h,c) for h in walk]
    H-=2*E
    R=jac(ff,c)
    N=jac(normal,c)+(E[:23,:])+(s+1)*jac(rotation,c)
    D=[ex(h[:23,:23]) for h in [H,G,N]]
    check(R[:,23])
    r=R[:,:23]
    dom=sp.QQ.poly_ring(s)
    d=[DM.from_Matrix(h).convert_to(dom) for h in D]
    q=DM.from_Matrix(r).convert_to(dom)
    L=q.vstack(*[q*h for h in d],*[q*h*k for h in d for k in d])
    return c,H,G,R,L

def test():
    c,H,G,R,L=matrices()
    cols=list(range(16))+[19,21]
    rows=[[0,1,2,3,4,5,6,7,8,16,17,18,19,32,48,49,67,192],
          [43,195,100,159,46,183,188,160,206,144,17,187,51,169,58,26,192,76]]
    f,g=[L.extract(row,cols).det() for row in rows]
    gcd=sp.Poly(f.gcd(g).as_expr(),s).monic()
    expected=s**19*(s+1)**2*(2*s-1)**3*(2*s+1)**6*(2*s+3)*(6*s+7)*(48*s+25)
    assert gcd==sp.Poly(expected,s).monic()
    print("Relative minors",f.degree(),g.degree(),"gcd up to a constant",expected)
    L=L.to_Matrix()
    TT=Mat.hstack(E*T,*[T.diff(v) for v in (a,s,z0,y,W0)]).subs({a:1,z0:2,y:s,W0:-2*s})
    check(L*TT[:23,:])
    for o in [-1,half,-3*half,-sp.Rational(7,6),-sp.Rational(25,48)]:
        l,f,h,r,q,tan=[e.subs(s,o) for e in [L,H,G,R,c,TT]]
        O=close(r,[f,h])
        V=ker(O)
        ids=list(V.T.rref()[1])
        char=(V[ids,:].inv()*(f*V)[ids,:]).charpoly(x).as_expr()
        assert not sp.expand(char-x**4*(x-2)**2*(x+3)**2)
        check(O*tan)
        check(f**4*(f-2*one)**2*tan)
        assert tan.rank()==6
        A=close(l,[f[:23,:23],h[:23,:23]])
        assert A.rows==17
        vecs=stack(O,A.row_join(sp.zeros(A.rows,1)),f+3*one).nullspace()
        assert len(vecs)==1
        v=vecs[0]
        a1=stack(f+6*one,r)
        assert len(a1.rref()[1])==24
        obstructed=any(ker(a1.T).T*evaluate(walk[0]+ff,q,v))
        assert obstructed==(o!=-1)
        print("C0 spin",o,"rank 17, one candidate at -3, quadratic obstruction",obstructed)
    N=jac(normal,c)+E[:23,:]+(s+1)*jac(rotation,c)
    for o,rank in [(0,11),(-half,12),(-1,17)]:
        assert close(R[:,:23].subs(s,o),[k[:23,:23].subs(s,o) for k in [H,G,N]]).rows==rank
        print("Remaining relative rank",o,rank)
if __name__=="__main__":test()
