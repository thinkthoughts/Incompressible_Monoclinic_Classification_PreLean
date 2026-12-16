"""The three endpoint marks and the bracket signs used in the proof."""
from zero import *
def coeff(S):
    X=Mat(3,3,[I**d*x for d,x in zip(ph[:9],S)])
    u,v,n=sp.eye(3).columnspace()
    C=Mat.hstack(u+I*v,u-I*v,I*n)
    def c(i,j):
        a,b=C[:,i],C[:,j]
        return C.inv()*((X.T*a).cross(b)-(X.T*b).cross(a))
    return Mat.hstack(c(0,1),c(0,2),c(1,2)).applyfunc(sp.expand)
def test():
    Z=rotation+[[]]
    target=Mat([[0,-s,0],[-1,1,s],[0,2,0]])
    check(coeff(c)-target)
    for q in [1,-1,0]:
        point=mark(sp.S.One,sp.S.One,sp.S(q),sp.S.Zero)
        b=5 if q==-1 else 1
        check(evaluate(walk[0],point)-4*q**2*E*point-b*evaluate(Z,point))
        check(evaluate(walk[1]+normal+ff,point))
        check(coeff(point)-Mat([[0,0,0],[-1,1,0],[0,2*q,0]]))
        R=jac(ff,point)
        if q==1:
            F=jac(walk[0],point)-4*E-jac(Z,point)
            G=jac(walk[1],point)
            O=close(R,[F,G])
            M=ker(O)
            P=char(M,F)
            x=sp.Symbol("x")
            assert P==x**2*(x-3)*(x-2)*(x+2)**3*(x+4)**5*(x+6)**4*(x+8)**2*(x+10)
            check((F+6*one)*one[:,23])
            print("B spectrum",P,"and w eigenvalue -6 verified")
        else:
            assert R[0,23]==q-1
            print("D(%s) first w coefficient"%(2*q),R[0,23])
            if q==-1:
                F=jac(walk[0],point)-4*E-5*jac(Z,point)
                G=jac(walk[1],point)
                L=jac(normal,point)
                M=stack(L,-R[0,:23]*L/R[0,23])
                O=close(R,[F,G,M])
                U=Mat.hstack(E*point,evaluate(Z,point))
                J=one[[0,2],:]
                Q=one-U*(J*U).inv()*J
                x=sp.Symbol('x')
                K=ker(stack(O,J))
                poly=char(K,Q*F)
                assert O.rows==10
                assert poly==(x+4)*(x+6)**2*(x+8)*(x+10)**4*(x+12)**2*(x+14)*(x+16)
                print("D(-2) slice",poly)
if __name__=="__main__":test()
