"""Independent low-order checks of frame brackets, linear directions and endpoint signs."""
from mark import *
def verify():
    x=sp.symbols('h0:9')
    X=Mat(3,3,[I**h*f for h,f in zip(ph,x)])
    C=Mat([[1,1,0],[I,-I,0],[0,0,I]])
    def bracket(i,j):
        a,b=C[:,i],C[:,j]
        return C.inv()*((X.T*a).cross(b)-(X.T*b).cross(a))
    h,g=bracket(0,2),bracket(0,1)
    w1,w2,r1,r2,al,be=sp.symbols("w1 w2 r1 r2 al be")
    # D=-(H+(al-4)E+(be-1)Z)/2. Convert H back to -2D on the slice.
    values=Mat([h[0]+r1-r2,-(h[2]+al-4)/2,-h[1]/2,
                g[0]+w1-w2,-g[2]/2,-(g[1]+al-4+be-1)/2])
    check(values-Mat([(x[3]-x[1]-x[0]-x[4])/2-x[8]+r1-r2,
                     (4-al-x[6]-x[7])/2,(-x[0]+x[4]+x[1]+x[3])/4,
                     -x[2]+x[5]+w1-w2,x[0]+x[4],(5-al-be+x[2]+x[5])/2]))
    check(Mat.hstack(g,h,bracket(1,2)).subs(dict(zip(x,c)))-Mat([[0,-s,0],[-1,1,s],[0,2,0]]))
    O=close(R,[A,G])
    for k in range(1,6):
        L=stack(O,J,Q*A+2*k*one,(Q*(stack(N,sp.zeros(1,24))+G/4))[:23,:])
        W=L.nullspace()
        assert len(W)==[3,2,1,0,1][k-1]
        if k==2:
            V=Mat.hstack(*W)
            check(stack(j+4*one[8,:],one[17,:],one[10,:])*V)
            assert (stack(j,p)*V).det()!=0
        if k in (3,5):
            v=W[0]
            ca,cb=-P*A*v
            h0=evaluate(walk[0]+ff,S,v)
            h0[:24,:]+=(ca*E+cb*jac(Z,S))*v-evaluate(Z,S,v)
            assert any(ker(mtx(2*k).T).T*stack(h0,sp.zeros(2,1)))
    print("Frame brackets in hatted coordinates and orders 1,2 at B checked")
    for d in [0,-1]:
        V=Mat([half,-half,half,-half,-half,half,d,d,0,(1-2*d-2*d*d)*half/2]+[0]*14)
        check(evaluate(walk[0],V)-4*d*d*E*V-(1-4*d)*evaluate(Z,V))
        check(evaluate(ff+normal+walk[1],V))
        assert jac(ff,V)[0,23]==d-1
    print("Both D endpoints have the required velocities and recover w")
if __name__=='__main__':verify()
