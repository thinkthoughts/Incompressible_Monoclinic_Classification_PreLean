from station import *
Z=rotation+[[]]
Y=T.subs({a:0,s:1,z0:0})
F,G,R,N=map(lambda h:jac(h,Y), [*walk,ff,normal])
M=N+y*E[:23,:]+(1+y/2)*jac(Z,Y)[:23,:]
U=Mat.hstack(E*T,*[T.diff(q) for q in (a,s,z0,y,W0)]).subs({a:0,s:1,z0:0})
idx=[0,2,8,10,17,23]
P=one-U*U[idx,:].inv()*one[idx,:]
Q=stack(R,R*F,R*G)
Q=ex(stack(Q,Q*F,Q*G))
dom=sp.QQ.poly_ring(y,W0)
def dm(x):return DM.from_Matrix(ex(x)).convert_to(dom)

def rat(A):return A.applyfunc(sp.cancel)
def zero(A):assert not any(rat(A)),rat(A)
V=W0+2*y**2
def pressure():
    q0=stack(Q,one[idx,:])
    i=list(q0.subs({y:1,W0:-2}).T.rref()[1])
    l=[1,3,5,6,7]
    C=dm(stack(q0[i,:],one[l,:]))
    A,d=C.solve_den(dm(stack(sp.zeros(19,5),sp.eye(5))))
    fac=sp.factor(d.as_expr())
    print('Pressure minor',fac)
    assert sp.cancel(fac/(y**2*(y-2)*(y+2)**2*(4*y-1)*(W0+y*y-2*y)**3*(W0+y*y+2*y))).is_number
    assert (dm(q0)*A).is_zero_matrix
    v=rat(A.to_Matrix()/d.as_expr())
    w1=sp.Symbol('W1')
    dot=lambda x:V*x.diff(y)+w1*x.diff(W0)
    h=P*(stack(M*v,sp.zeros(1,5))-dot(v))
    motion=rat(h[l,:])
    res=h-v*motion
    pp,jj=p*v,j*v
    k=(V*pp+(y+2)*jj)/(4*y-1)
    zero(stack(pp*motion-3*y*pp/2-jj+2*k,jj*motion-(3*y/2+2)*jj-k,
               k*motion+dot(k)-5*y*k/2+4*res[11,:]/3))
    print('Pressure transport, arbitrary derivative of w checked')
    return v
# Only linear coordinates for the five-parameter part are needed.
a1,u1,L,K,v1=xs=sp.symbols('a1 u1 L K v1')
base=Mat([0,L-K,a1,L+K,0,a1+u1,2*a1,2*(a1+u1),0,
          L+K/2+v1/2,-2*L-v1,a1+5*u1/2,-2*L-v1,v1,-a1-3*u1/2,
          2*a1+5*u1,-2*a1-3*u1,0,3*L/2+K+v1,3*L+4*v1,
          2*L*y+7*L+4*v1,2*a1*(y-1)+2*u1*(y-3),2*a1*(y-1)-8*u1,0])
fix=[0,8]
sel=[2,5,1,3,13,17,23]
ix=[i for i in range(24) if i not in fix+sel]
orb=Mat.hstack(E*Y,evaluate(Z,Y))
pi=one-orb*orb[fix,:].inv()*one[fix,:]
J=Mat.hstack(base.jacobian(xs),Y.diff(y),Y.diff(W0))
read=J[sel,:].inv()*one[sel,:]
proj=one-J*read
def linear():
    check(stack(Q,p,j)*base)
    assert len(dm(stack(Q,p,j,one[fix+[17,23],:])).rref()[1])==19
    fields=[Mat([-5*L/2-K-v1,L,0,4*u1,4*u1]),Mat([L/2,0,0,0,0]),
            Mat([y*a1/2+(3-y)*u1/2,3*y*u1/2,2*y*L,y*K,y*v1-(2*y+1)*L])]
    for A,h in zip([F,G,stack(M,sp.zeros(1,24))],fields):
        value=pi*A*base
        if A.rows==24 and A!=F and A!=G:value-=V*base.diff(y)
        check(proj*value)
        check((read*value)[:5,:]-h)
    print('Five-dimensional linear motion checked')
def mixed(v):
    pp,jj=sp.symbols("pp jj")
    t0=v[:,2:]*stack(p,j,one[5,:])[:,[5,6,7]].inv()*Mat([pp,jj,0])
    t0=rat(t0)
    X=base+t0
    check(stack(p,j)*X-Mat([pp,jj]))
    k=(V*pp+(y+2)*jj)/(4*y-1)
    chk=stack(read[2,:]*pi*F*X-Mat([k]),p*pi*F*X,j*pi*F*X)
    zero(chk)
    motion=rat(stack(read[:5,:],p,j)*pi*stack(M*X,sp.zeros(1,1)))
    par={W0:6*y+4,jj:-2*(y+1)*pp,L:0}
    b=u1-pp
    zero(motion.subs(par)-Mat([y*a1/2+(3-y)*b/2+5*(y+2)*pp/4,
         3*y*b/2-(y+4)*pp/2,0,y*K,y*v1,-(y+4)*pp/2,(y+1)*(y+4)*pp-4*(y+1)*(y+2)*pp]))
    zero(t0.subs(par)-pp*Mat([0,0,0,0,0,0,-y-3*half,y+half,0,0,0,
          7*y/4+1,0,0,y/4+1,3*y+3*half,half-y,0,0,0,0,y**2-5*y/2-half,-y**2-13*y/2-5*half,0]))
    print('Horizontal shear and polynomial coordinates on the exceptional curve checked')
    return X,pp,jj
def obstruction(X,pp,jj):
    # h, Hh, Gh are zero on the graph. Work before projection.
    I=[0,1,2,3,4,5,6,8,9,16,17,19,32]
    J0=[7,20]
    iz=[i for i in ix if i not in [6,7]]
    A=Q[I,:]
    D=dm(A[:,iz].T)
    b,d=D.solve_den(dm(Q[J0,iz].T))
    assert (dm(A.T)*b-dm(Q[J0,:].T)*d).is_zero_matrix
    den=sp.factor(d.as_expr())
    print('Elimination denominator',den)
    rows=b.to_Matrix().T/d.as_expr()
    # X scaled by 4y-1 for polynomial arithmetic.
    X=rat((4*y-1)*X)
    vars0=[*xs,pp,jj]
    # Precompute mixed coefficients by multiplication in a polynomial ring
    T0,*zz=ring('y W a1 u1 L K v1 pp jj',QQ)
    def cv(x):return [T0.from_expr(z) for z in x]
    Y0,X0=cv(Y),cv(X)
    def d2(row,x,z):
        return sum((QQ.convert(c)*sum((x[i]*z[j]*__import__('math').prod(Y0[k] for g,k in enumerate(m) if g!=r and g!=s0)
                  for r,i in enumerate(m) for s0,j in enumerate(m) if r!=s0),T0.zero) for m,c in row),T0.zero)
    def more(h,A,sz):
        # d^2(h' F) on X twice at an equilibrium of F
        dx=cv(ex(A*X))
        return 2*Mat([d2(row,X0,dx).as_expr() for row in ff[:sz]])+R[:sz,:]*Mat([d2(row,X0,X0).as_expr() for row in h])
    jet=stack(Mat([d2(row,X0,X0).as_expr() for row in ff]),more(walk[0],F,5),more(walk[1],G,1))
    val=lambda i:jet[i if i<32 else 21]
    out=(Mat([val(i) for i in J0])-rows*Mat([val(i) for i in I]))/(2*(4*y-1)**2)
    D2=rat(out.diff(L).jacobian([pp,jj]))
    zero(out-L*D2*Mat([pp,jj]))
    det=sp.factor(D2.det())
    print('Two by two minor',det)
    for term in [den,det]:
        for q in sp.fraction(term):
            poly=sp.Poly(q,y,W0)
            lim=max(2*i+3*j for i,j in poly.monoms())
            assert [j for i,j in poly.monoms() if 2*i+3*j==lim]==[0]
    print('Uniform quadratic identities verified including pole order check')
def verify():
    v=pressure()
    linear()
    obstruction(*mixed(v))
if __name__=='__main__':verify()
