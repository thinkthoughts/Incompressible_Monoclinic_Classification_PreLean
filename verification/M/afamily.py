from station import *
Y=T.subs({a:0,s:1,z0:0})
F,G,R,N=[jac(h,Y) for h in [*walk,ff,normal]]
M=N+y*E[:23,:]+(1+y/2)*jac(rotation,Y)
def checkt(v):
 i=[3,4,8,9,16,17,67]
 B=stack(R,R*F,R*G)
 B=stack(B,B*F,B*G)
 B=ex(B)
 t0={y:v,W0:-2*v*v}
 C=B.subs(t0)
 i=list(C.T.rref()[1]);j0=list(C.rref()[1])
 assert len(i)==13
 Q0=B[i,:];dom=sp.QQ.poly_ring(y,W0)
 def dm(x):return DM.from_Matrix(ex(x)).convert_to(dom)
 T0=dm(Q0[:,j0])
 v0,dd=T0.transpose().solve_den(dm(trow[:,j0].T))
 assert (dm(Q0).transpose()*v0-dm(trow.T)*dd).is_zero_matrix
 z=sp.gcd_list([dd.as_expr(),*v0.to_Matrix()])
 d=sp.factor(sp.cancel(dd.as_expr()/z).subs(W0,-2*y**2))
 print('t-test denominator',d)
 return d
def run():
 F0,G0,M0=[ex(q[:23,:23].subs(W0,-2*y*y)) for q in [F,G,M]]
 Q=R[:,:23].subs(W0,-2*y*y)
 dom=sp.QQ.poly_ring(y)
 dm=lambda w:DM.from_Matrix(ex(w)).convert_to(dom)
 for k0 in range(4):
    z=Q.subs(y,1)
    i=list(z.T.rref()[1])
    
    if len(i)==14:break
    B=Q;Q=stack(Q,B*F0,B*G0,B*M0)
 B=ex(Q[i,:])
 C=dm(B)
 v=dm(Q).transpose().rref()[1]
 assert len(v)==14
 minors=[]
 for k in [1,-1]:
    q0=Q.subs(y,k)
    ii=list(q0.T.rref()[1]);jj=list(q0.rref()[1])
    if len(ii)==14:
        minors.append(dm(Q[ii,jj]).det().as_expr())
        assert len(ii)==14
 assert sp.Poly(sp.gcd_list(minors),y,domain=sp.QQ).sqf_part().monic()==sp.Poly(y*(y-2)*(y+2)*(y+8)*(y-sp.Rational(5,2)),y,domain=sp.QQ)
 print("A rank 14 off five candidate parameters by two minors")
 V0=C.nullspace().to_Matrix().T
 V=Mat.hstack(*[v.applyfunc(lambda w:sp.cancel(w/z)) for v in V0.columnspace() for z in [sp.gcd_list(list(v))]])
 assert V.cols==9
 ix=list(V.T.rref()[1])
 D,den=dm(V[ix,:]).solve_den(dm((M0*V)[ix,:]))
 assert (dm(V)*D-dm(M0*V)*den).is_zero_matrix
 x=sp.Symbol('x')
 P=(x*sp.eye(V.cols)*den.as_expr()-D.to_Matrix())

 char=x*(x-2*y)**2*(x-y)**3*(x-3*y/2)**2*(x-y/2)
 assert sp.cancel(P.det(method="domain-ge")/den.as_expr()**9-char)==0
 Tan=Mat.hstack(E*T,*[T.diff(k) for k in [a,s,z0,y]]).subs({a:0,z0:0,s:1,W0:-2*y*y})[:23,:]
 check(Q*Tan)
 ii=[0,2,8,10,17]
 A0=Tan[ii,:].inv()*(M0*Tan)[ii,:]
 check(Tan*A0-M0*Tan)
 assert sp.expand(A0.charpoly(x).as_expr()-x*(x-2*y)*(x-y)**2*(x-y/2))==0
 for k in [2,-8,sp.Rational(5,2)]:
    h0=[q.subs(y,k) for q in [F0,G0,M0]]
    L=close(R[:,:23].subs({W0:-2*k*k,y:k}),h0)
    K=ker(L)
    ii=list(K.T.rref()[1])
    out=K[ii,:].inv()*(h0[2]*K)[ii,:]
    extra=x-5*k/2 if k==sp.Rational(5,2) else 1
    assert sp.expand(out.charpoly(x).as_expr()-extra*char.subs(y,k))==0
    print("A special parameter",k,"relative dimension",K.cols-5)
 print("A relative normal spectrum verified")
def verify():
 run()
 d=sp.gcd(checkt(2),checkt(1))
 assert sp.Poly(d,y,domain=sp.QQ).monic().as_expr()==sp.expand(y**3*(y+2)**3)
 assert not any(evaluate(walk[0]+walk[1]+ff,Y))
 check(evaluate(normal,Y)+y*(E*Y)[:23,:]+(1+y/2)*evaluate(rotation,Y)-(W0+2*y*y)*Y.diff(y)[:23,:])
 print("A uniform twist identity and normal equation verified")
if __name__=='__main__':verify()
