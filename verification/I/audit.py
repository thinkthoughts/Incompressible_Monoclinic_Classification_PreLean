"""Check both charts directly against the state, with explicit complex phases."""
from c import *
assert not r1
zero=alg.zero
# A pair (f,g) denotes f + i g. Never set the real and imaginary parts of a
# complex constraint to zero separately. All free coordinate values are complex.
def split(F):
    f,g=F
    x,y=ev(f);z,w=ev(g)
    return x-w,y+z
def pull(F,i):
    f,g=F
    return diff(f,h0)-i*diff(g,h1),diff(g,h0)+i*diff(f,h1)
def opposite_pair(f):return f,zero
def pure(F,im):
    u=split(F)
    assert not u[1-im]
    return u[im]
def nf(f,g):
    return diff(f,n0),diff(g,n0)
def confirm(rows,phase):
    for F,l in zip(rows,phase):
        if len(F)==1:F=(F[0],zero)
        for G in (F,pull(F,1),pull(F,-1)):pure(G,l)
assert vert(base)==2*(diff(jr,h1)-coords[2]*jr)
assert all(not diff(f,V) for f in M)
assert not vert(vert(base))
assert not vert(vert(P0[2])) and not vert(vert(P0[8]+P0[1]))
assert not vert(diff(M[2],n0)) and not vert(diff(M[8]+M[1],n0))
assert M[2]==dm and M[8]+M[1]==dn
if not cmode:
    from brates import U,T,Z,sm,rr,vals
    assert sm(pure(nf(jr,ji),1))==U
    assert sm(pure(nf(kr,-ki),0))==Z
    assert sm(pure((vert(base),zero),1))==T
    confirm(vals,[1,1,1,1,1,1,0,1,1,0])
    assert rr[1]==[-a*b-e**2/4+T/2,(-6*b*b-6*b*j-j*j+Z)/2]
    assert [rr[2][l]-2*rr[1][l] for l in [0,1]]==[-a*j-2*T,b*j]
    assert rr[5][0]==2*(-4*b-j+U)
    assert rr[6][1]==-2*s*(b+j)
    assert rr[7][1]==T*(4*b-j)/2
    assert rr[8]==[a*U,-b*U-j*j-3*j*U+4*T*s]
    assert rr[9]==[-(4*a*Z+6*b*e**2+12*b*T+3*e**2*j+3*j*T)/2,-Z*(4*b+3*j)]
    L=[M[2],M[8]+M[1]]
    R=[P0[2],P0[8]+P0[1]]
    NN=[sm(pure((diff(F,n0),zero),i)) for i,F in enumerate(L)]
    VP=[sm(pure((vert(F),zero),i)) for i,F in enumerate(R)]
    assert NN==[(-j*Z+2*U)/4,(-j*Z-2*U)/4]
    assert VP[0]+2*NN[0]==(6*a*T+6*b*T+2*j*T+j*Z-2*j)/4
    assert VP[1]+2*NN[1]==-(14*a*T-14*b*T-8*j*T-j*Z-2*j)/4
    z=NN[0]*VP[1]-NN[1]*VP[0]
    assert z.compose(T,A.zero)==j*Z*(U-j)/4
    print("Determinant when T vanishes",pa(z.compose(T,A.zero)))
    print("Single-pressure transport and both multiplier slopes verified.")
else:
    import mult as m
    from aux import *
    assert not r2
    confirm(vals,[1,1,1,1,1,0,1,1,0,0])
    def expr(F):
        v=gp(F)
        return v.as_expr().xreplace({sp.Symbol("q0"):m.U,sp.Symbol("q1"):m.W,
                                      sp.Symbol("q2"):m.Z,sp.Symbol("q5"):m.Y})
    def sc(F):
        v=F.compose(zz,zz+4*s).compose(hh,hh+4*d*s)
        return v.as_expr().xreplace({sp.Symbol("q0"):m.U,sp.Symbol("q1"):m.W,
                                      sp.Symbol("q2"):m.Z,sp.Symbol("q5"):m.Y})
    assert [expr(red(*f)) for f in vals]==[2,-2*m.d,m.a,m.b,m.e,m.s,m.U,m.W,m.Z+4*m.s,m.Y+4*m.d*m.s]
    for i,expected in enumerate([m.hp,m.hm]):
        F=[sc(r[i]) for r in rr]
        l=F[0]/2
        F[1]=-F[1]/2
        F[8]-=4*(l*m.s+F[5])
        F[9]-=4*(F[1]*m.s+m.d*F[5])
        for k,j in enumerate([2,3,1,4,5,6,7,8,9]):
            assert sp.expand(F[j]-(1+(k>=5))*l*m.v[k]-expected[k])==0,(i,k)
    # Constant span over Q of the horizontal third variations.
    def basis(L):
        p=[sp.Poly(f,*m.v,domain=sp.QQ) for f in L]
        mons=sorted(set.union(*(set(f.monoms()) for f in p)))
        C=sp.Matrix([[f.coeff_monomial(u) for u in mons] for f in p])
        return C.rref()[0][:C.rank(),:]
    Q=basis([expr(f) for f in r3])
    assert Q.rows==6 and Q==basis(m.generators)
    print("Nine rates and the full six-dimensional space of third horizontal equations verified.")
    for i in [0,1,2]:
        assert all(not evalc(sw(f),i) for f in P0)
    z=[gp(f) for f in mark]
    print("Remaining null-shear coordinates after the indicated phase factors")
    print([evalc(f,2) for f in z])
    for f in P0:
        F=sw(f)
        assert not evalc(F.diff(a)-F.diff(b)+2*F.diff(e)+4*F.diff(zz)+4*F.diff(hh),1)
    print("All polynomial multipliers vanish at all three families and to first order on the exceptional direction.")


if not cmode:
    # Final T=L=0 subcase. Use unsliced derivatives of the variable scale.
    def terminal(f):
        for v0,v1 in [(b,-j/2),(e,A.zero),(U,-j),(T,A.zero),(Z,A.zero)]:
            f=f.compose(v0,v1)
        return f
    t0=terminal(rr[7][0])
    assert t0==2*(a*s**2-a*qr[8]+qr[13])
    def last(f):
        return terminal(sm(f)).compose(qr[13],qr[13]-t0/2)
    assert last(pure((base,zero),0))==-j**2*s
    assert last(pure((P0[1],zero),0))==j**2*(4*a*s+2*j*s+j)/2
    print("Terminal spin and twist multiplier identities verified.")

