"""Uniform rank certificates and the weight-doubling obstruction."""
from states import *
x=sp.Symbol('x')
one=sp.eye(24)
pivots={
1:[([0,17,33,46,2,24,20,45,1,7,22,47,39,21,29,43,10],
    [6,7,8,16,18,19,11,4,10,13,15,3,5,14,9,22,21]),
   ([44,35,8,34,20,3,16,9,38,13,14,45,26,23,27,43,7],
    [15,19,5,13,7,17,21,11,10,6,16,2,14,18,4,9,3])],
5:[([0,17,33,46,2,24,20,45,1,7,22,47,39,21,29,43,35,10],
    [6,7,8,16,18,19,11,4,10,13,20,15,3,17,5,12,9,0]),
   ([44,35,8,34,20,3,16,9,38,13,14,45,26,23,32,27,43,7],
    [15,19,5,13,7,17,21,11,10,6,16,8,2,14,18,4,0,9])]}
def vectors(i):
    if i==1:
        v=Mat([-s-2,-2,-2,0,s,-s,-2,-2*s,-s*(s-1),0,2*(s**2-s+4),
            8-s*s,2*s*(s+1),-2*s*(s-3),-2*s,-2*(s-2)*(s+2),-6*s,-2*s*(3*s-2),
            2*s*s,-4*s*(2*s*s-6*s-5),-4*s*(s*s-6*s+11),-6*(3*s*s-8),
            2*s*(s*s+14),4*s*(11*s-6)])
        return [(2,v),(-2,turn*v)]
    return [(-2,Mat([0,1,0,1,0,1,0,2,-s,0,-14,0,-6,-4*s,6,0,12,-10*s,2*s,
                   -6*(2*s*s+9),78*s,-2*s,2*(s*s-54),122*s]))]
turn=sp.diag(*[-1 if i in [2,5,6,7,11,14,15,16,21,22] else 1 for i in range(24)])
def square(F,R,p,l,vecs):
    # Necessity of H z + q(v) = 0 on a weighted formal arc.
    H=stack(F-2*l*one,R)
    def q(v):return evaluate(walk[0]+ff,p,v)
    Q=Mat.hstack(*[q(v) for v in vecs])
    if len(vecs)==2:
        Q=Q.row_join(q(vecs[0]+vecs[1])-Q[:,0]-Q[:,1])
    if s not in p.free_symbols:
        left=ker(H.T).T
        assert len((left*Q).rref()[1])==Q.cols
        print("Special square test",l,"independent columns",Q.cols)
    else:
        # Fraction-free left syzygies over QQ[s]. No division at special spins.
        left=null(H.T).T
        check(left*H)
        out=ex(left*Q)
        assert Q.cols==1
        g=sp.Poly(sp.gcd(list(out)),s)
        assert g.degree()==0
        print("Uniform square test",l,"unit gcd for",len(out),"residuals")
def test(i):
    shape(i)
    fs,R,p=system(i)
    O=observ(fs,R)
    minors=[O[r,c].det(method='domain-ge') for r,c in pivots[i]]
    g=sp.Poly(sp.gcd(*minors),s).monic().as_expr()
    assert g==s**(4 if i==1 else 3)
    print("Ranks away from s = 0 by minors of degrees",[sp.degree(f,s) for f in minors],"monic gcd",g)
    F=fs[0]
    # The three parameters within the shear slice. The two orbit vectors
    # are E and -i times the infinitesimal rotation.
    C=centre(i)
    rot=[rephase(-f,h-1) for h,f in zip(ph,P)]+[[]]
    orb=Mat.hstack(E*p,evaluate(rot,p))
    centreT=orb.row_join(C.jacobian([s,y,W0]).subs({y:(2 if i==1 else 3)*s,W0:(-8 if i==1 else -18)*s}))
    check(O*centreT)
    check(F*centreT[:,2:])
    check(F*orb[:,0]-alpha(i)*orb[:,0])
    check(F*orb[:,1]+F*orb[:,0])
    for l,v in vectors(i):
        check(O*v)
        check(F*v-l*v)
        assert any(t0!=0 and not t0.free_symbols for t0 in v)
        square(F,R,p,l,[v])
    fs,R,p=specialize(i,0)
    F=fs[0]
    O=observ(fs,R)
    V=ker(O)
    assert V.cols==(9 if i==1 else 8)
    check(O*F*V)
    ids=list(V.T.rref()[1])
    L=V[ids,:].inv()*(F*V)[ids,:]
    pol=sp.factor(L.charpoly(x).as_expr())
    expected=x**7*(x**2-4) if i==1 else x**4*(x-5)*(x-2)*(x+2)**2
    assert not sp.expand(pol-expected)
    print("Special characteristic polynomial",pol)
    if i==5:
        for l,n in [(-2,2),(5,1)]:
            vecs=stack(O,F-l*one).nullspace()
            assert len(vecs)==n
            square(F,R,p,l,vecs)
if __name__=='__main__':
    for i in (1,5):test(i)
