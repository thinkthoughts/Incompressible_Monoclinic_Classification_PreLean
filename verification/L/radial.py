"""Tests on the formal radial curve in the second cone."""
from transfer import *
Z=rotation+[[]]
def forcing(s0):
    point=mark(sp.S.One,sp.S.One,sp.S(s0),sp.S.Zero)
    Z0=jac(Z,point)
    b0=3-2*s0
    F=jac(walk[0],point)-4*E-b0*Z0
    G=jac(walk[1],point)
    R=jac(ff,point)
    L=jac(normal,point)
    M=stack(L,-R[0,:23]*L/R[0,23]) if s0==-1 else stack(L,sp.zeros(1,24))
    O=close(R,[F,G,M] if s0==-1 else [F,G])
    U=Mat.hstack(E*point,evaluate(Z,point))
    J=one[[0,2],:]
    P=(J*U).inv()*J
    Q=one-U*P
    for l in range(1,9):
        A=stack(O,J,Q*F+2*l*one)
        C=stack(A,(Q*(M+G/4))[:(23 if s0==1 else 24),:])
        vs=C.nullspace()
        start,end=(([3,5,4,2,1,0,0,0],[3,2,1,0,1,0,0,0]) if s0==1 else
                   ([0,1,2,1,3,2,1,1],[0,1,2,1,2,1,1,0]))
        assert len(A.nullspace())==start[l-1] and len(vs)==end[l-1]
        if not vs:continue
        def q(v):
            out=evaluate(walk[0]+ff,point,v)
            a,b=-P*F*v
            out[:24,:]+=(a*E+b*Z0)*v-b0*evaluate(Z,point,v)
            return stack(out,sp.zeros(2,1))
        W=stack(F+4*l*one,R,J).row_join(stack(U,sp.zeros(18,2)))
        b=[q(v) for v in vs]
        X=Mat.hstack(*b,*[q(vs[i]+vs[j])-b[i]-b[j] for i,j in combinations(range(len(vs)),2)])
        r=basis(ker(W.T).T*X).rref()[0]
        if (s0,l) in [(1,3),(1,5),(-1,6),(-1,7)]:
            assert r==sp.eye(1)
            print("Combined curve square excludes mark d =",s0,"and weight",l)
        else:
            assert r.rows==0
    print("Mark d =",s0,"direction dimensions",start,"to",end)
def test():
    for sign in [1,-1]:forcing(sign)
if __name__=='__main__':
    for sign in [1,-1]:forcing(sign)
