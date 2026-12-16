"""Spin zero. Work in the K+ slice. Test the resonant positive arc through degree three."""
from halfspin import *
from itertools import combinations
d,l,r0=sp.symbols("d l r0")
def mark(l,a,d,r0):
    return Mat([l/2,-l/2,a/2,-l/2,-l/2,a/2,d,d,0,(a*a-2*a*d-2*d*d+2*r0)/4,-r0,0,-r0,r0,0,0,0,0,0,0,0,0,0,0])
U=mark(l,a,d,r0)
@lru_cache(None)
def mono(m):
    if not m:return sp.S.One
    return mono(m[1:])*U[m[0]]
def ev(H):return Mat([sp.expand(sum(z*mono(m) for m,z in f)) for f in H])
def geometry():
    rate=Mat([-2*l*(a-2*d),-a*a+2*a*d+2*d*d-2*r0,a*d+2*d*d-2*r0,2*r0*(3*d-a)])
    check(ev(walk[0])-U.jacobian([l,a,d,r0])*rate)
    check(ev(walk[1]))
    check(ev(normal)-2*r0*U.diff(l)[:23,:])
    check(ev(ff))
    check(ev(rotation)+U.jacobian([l,a,d,r0])[:23,:]*Mat([2*l,a,d,2*r0]))
    A,R=a/d,r0/d**2
    check(Mat([A,R]).jacobian([l,a,d,r0])*rate-2*d*Mat([(A-1)*(R-A-1),R*(1-2*A+2*R)]))
    print("Four-dimensional comparison family, motion and planar reduction checked")
def test():
    geometry()
    F,G,R,N,S,O,rel,Tan,B=helpers(0)
    x=sp.Symbol("x")
    assert char(ker(O),F)==x**4*(x-2)**4*(x-1)**2*(x+1)*(x+2)**2*(x+3)**2
    assert rel.rows==11
    dc=(one[0,:]-one[4,:]-one[1,:]-one[3,:])/2
    P=one-E*S*dc
    A=P*F
    H=F+2*E
    assert char(ker(stack(O,dc)),A)==x**4*(x-2)**3*(x-1)**2*(x+1)*(x+2)**2*(x+3)**2
    def q(v,more=True):
        q0=evaluate(walk[0]+ff,S,v)
        h=stack(P*q0[:24,:]-(dc*H*v)[0]*E*v,q0[24:,:])
        if not more:return h
        qh=lambda w:evaluate(ff,S,w)
        return stack(h,qh(v+G*v)-qh(v)-qh(G*v)+R*evaluate(walk[1],S,v))
    def vecs(u):return stack(B,dc,A-u*one).nullspace()
    assert not vecs(-1)
    for u in [-3,-2,2]:
        vs=vecs(u)
        L=stack(A-2*u*one,R,R*G)
        Q=Mat.hstack(*[q(v) for v in vs])
        if len(vs)==2:Q=Q.row_join(q(vs[0]+vs[1])-Q[:,0]-Q[:,1])
        W=basis(ker(L.T).T*Q).rref()[0]
        print("slice rate",u,"amplitude dimension",len(vs),"quadratic rows",W,"pressure and twist",stack(p,j,trow)*Mat.hstack(*vs))
        if u==-2:assert W==sp.eye(1)
        else:
            assert len(vs)==2 and W.rows==1
            t=sp.Symbol("t")
            row=j if u==-3 else p
            assert any(row*Mat.hstack(*vs))
            shape=sp.expand((row*(vs[0]+t*vs[1]))[0]**2)
            assert sp.cancel((W[0]+t*W[2]+t*t*W[1])/shape).is_Rational
            uu=ker(stack(B,dc,A-u*one,row))
            assert uu.cols==1
            D=U.subs(l,1).jacobian([a,d,r0]).subs({a:1,d:1,r0:half})
            assert len(D.row_join(uu).rref()[1])==3
            if u==2:
                assert len(Tan.row_join(uu).rref()[1])==6
            else:
                assert (uu[2]-uu[6]/2)!=0
    vs=vecs(1)
    assert len(vs)==1
    v=vs[0]/vs[0][8]
    L=stack(A-2*one,R,dc)
    ids=list(L.T.rref()[1]);ix=list(L.rref()[1])
    z0=-one[:,ix]*L[ids,ix].inv()*stack(q(v,False),Mat([0]))[ids,:]
    check(L*z0+stack(q(v,False),Mat([0])))
    assert len(ids)==22
    @lru_cache(None)
    def cube(m):
        return sum(sp.prod(v[i] if z in ids else S[i] for z,i in enumerate(m)) for ids in combinations(range(len(m)),3))
    raw=Mat([sum(x*cube(m) for m,x in f) for f in walk[0]+ff])
    c3=stack(P*raw[:24,:]-(dc*evaluate(walk[0],S,v))[0]*E*v,raw[24:,:])
    W=stack(A-3*one,R)
    D=ker(W.T).T
    def rhs(z):return D*(c3+q(v+z,False)-q(z,False)-q(v,False))
    col=rhs(z0)
    V=Mat.hstack(*[rhs(z0+h)-col for h in L.nullspace()])
    assert len(V.rref()[1])==1 and len(V.row_join(col).rref()[1])==2
    print("Rate one, two free quadratic coefficients. Cubic ranks 1 and 2.")
if __name__=='__main__':test()
