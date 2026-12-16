"""Exact checks for The return to B. Run with assertions enabled."""
from pathlib import Path
import json
import sympy as s
from sympy import Rational as R, Matrix as M

data=json.loads(Path(__file__).with_name("field.json").read_text())
assert data['names']=='P a t k v y b c d m z'.split()
w=data['weights']
assert w==[1,1,2,2,2,2,3,3,3,4,4]
X=s.symbols(' '.join(data['names']))
P,a,t,k,v,y,b,c,d,m,z=X
r,L=s.symbols('r L')
def unpack(key,weight):
    f=0
    seen=set()
    for top,bot,*powers in data["rows"][key]:
        assert bot>0 and top and len(powers)==11 and min(powers)>=0
        assert tuple(powers) not in seen
        seen.add(tuple(powers))
        assert sum(i*j for i,j in zip(powers,w))==weight
        f+=R(top,bot)*s.prod(x**i for x,i in zip(X,powers))
    return f
U=M([unpack("U_"+str(x),j+1) for x,j in zip(X,w)])
E=M([j*x for x,j in zip(X,w)])
f6,f7=[unpack('f'+str(j),j) for j in [6,7]]
assert U[0]==2*(t+k)-6*a*P-P**2
q=dict.fromkeys(X,s.S.Zero)
q.update({a:R(1,2),v:-R(3,4)})
J=[0]+list(range(2,11))
xi=[X[i] for i in J]
def angular():
    assert U.xreplace(q)==E.xreplace(q)
    assert f6.xreplace(q)==f7.xreplace(q)==0
    # Differentiate the chart equations. Cross-check by conjugating the whole V' matrix.
    W=(U-2*U[1]*E).xreplace({a:R(1,2)})[J,:]
    Q=W.jacobian(xi).xreplace(q)
    linear=(U-E).jacobian(X).xreplace(q)
    change=E.xreplace(q).row_join(s.eye(11)[:,J])
    transformed=change.inv()*linear*change
    assert transformed[:,0]==s.eye(11)[:,0] and transformed[1:,1:]==Q
    assert transformed[0,1:]==M([2*U[1]]).jacobian(xi).xreplace(q)
    print("Angular linearization in order",xi)
    for row in Q.tolist():print(" ",*row)
    print("characteristic polynomial",s.factor(Q.charpoly(L).as_expr()))
    for j,n in [(2,1),(0,1),(-2,3),(-4,3),(-6,2)]:
        B=M.hstack(*(Q-j*s.eye(10)).nullspace())
        assert B.cols==n
        print("eigenvalue",j,"geometric multiplicity",n)
        if j==-2:
            assert B[:5,:].rank()==3
            print("projection onto coordinates of cost <=2 has rank",B[:5,:].rank())
        if j>=0:
            assert not any(M([f6]).jacobian(xi).xreplace(q))
            u=B[:,0]
            value=(u.T*s.hessian(f6,xi).xreplace(q)*u)[0]/2
            line={x:q[x]+r*ui for x,ui in zip(xi,u)}
            f=s.Poly(f6.xreplace({a:R(1,2),**line}),r)
            assert f.nth(0)==f.nth(1)==0 and f.nth(2)==value
            assert value=={2:-R(10240,3),0:-2}[j]
            print("  eigenvector",list(u),"quadratic coefficient",value)
    print("The two Jacobians agree, including the radial shear.")
def stationary(i):
    eq=dict(zip(X,(U-L*E).xreplace({P:i})))
    cuts=[f6,f7] if i else [f6]
    sol={}
    for col,row in [(k,P),(v,a),(b,k),(d,t),(c,v),(m,b)]+([(z,m)] if i else []):
        f=s.expand(eq.pop(row).xreplace(sol))
        scale=f.diff(col)
        assert scale.is_Rational and scale!=0
        expr=s.expand(col-f/scale)
        assert not expr.has(col)
        sol={j:s.expand(h.xreplace({col:expr})) for j,h in sol.items()}
        sol[col]=expr
    e=[s.factor(g.xreplace(sol)) for g in [*eq.values(),*[h.xreplace({P:i}) for h in cuts]]]
    print("P =",i,"constant pivots for",list(sol))
    def basis(spec,gens):
        F=[s.expand(g.xreplace(spec)) for g in e]
        assert all(h.free_symbols<=set(gens) for h in F)
        G=s.groebner(F,*gens,order="grevlex",domain=s.QQ)
        return G.fglm("lex") if G.is_zero_dimensional else G
    if i:
        fac=(2*L+1)*(8*a**2-4*a*L+10*a-L+4*t+2*y+2)
        assert s.cancel(e[0]/fac).is_Rational and e[0]!=0
        assert list(basis({L:-R(1,2)},[t,y,a]))==[1]
        G=basis({y:s.solve(fac,y)[0]},[t,a,L])
        assert s.factor(G[-1]-(L-R(1,2))**3*(L-R(5,4)))==0
        print("P = 1 last polynomial",s.factor(G[-1]))
        for l,A,V in [(R(1,2),-R(1,4),-R(3,16)),(R(5,4),-R(3,8),-R(15,64))]:
            G=basis({L:l},[t,y,a])
            for j in (t,y,a-A):assert G.reduce(j**6)[1]==0
            point={**q,P:1,a:A,v:V,L:l}
            assert all(h.xreplace(point)==point[j] for j,h in sol.items())
            assert not any((U-L*E).xreplace(point)) and f6.xreplace(point)==f7.xreplace(point)==0
    else:
        G=basis({L:1},[t,y,z,a])
        assert s.factor(G[-1]-a*(a-R(1,2)))==0
        print("P = 0, L = 1 last polynomial",s.factor(G[-1]))
        for A in [0,R(1,2)]:
            assert list(basis({L:1,a:A},[t,y,z]))==[t,y,z]
            pt={**q,L:1} if A else {**dict.fromkeys(X,0),L:1}
            assert all(h.xreplace(pt)==pt[j] for j,h in sol.items())
        f=e[list(eq).index(c)].subs(L,0)
        assert s.cancel(f/(t*(6*a**2+t))).is_Rational and f!=0
        assert list(basis({L:0,a:1,t:-6},[y,z]))==[1]
        assert all(s.expand(h.xreplace({L:0,t:0}))==0 for h in e)
        B=a**3-a*y/4
        assert all(s.expand(sol[j].xreplace({L:0,t:0})-val)==0
                   for j,val in {k:0,v:-2*a*a,b:B,c:B,d:2*B,m:-4*a*B}.items())
        print("P = L = 0, c row",s.factor(f),". The nonzero t branch is empty.")
def selected_ray():
    # y,z below are PM weights two and four. Scale y to one.
    h=s.Symbol("h")
    alpha=h+z*h**2
    wf=s.expand(-2*h*alpha.diff(h)-2*(alpha-2)**2)
    assert s.expand(wf-6*(alpha-2)-4+2*(1+z)*alpha**2).coeff(h,2)==0
    assert s.Poly(wf-6*(alpha-2)-4+2*(1+z)*alpha**2,h).as_dict().keys()=={(3,),(4,)}
    at=dict.fromkeys(X,0)
    at.update({y:1,z:z})
    assert not any(U.xreplace(at))
    assert f6.xreplace(at)==f7.xreplace(at)==0
    B=U.jacobian(X).xreplace(at)
    C=3*M([f6,f7]).jacobian(X).xreplace(at)
    I=s.eye(11)
    T=I[2,:]+I[3,:]
    N=I[4,:]+2*I[9,:]
    L0=M.vstack(C[0,:],C[1,:]*B).applyfunc(s.expand)
    L1=M([[6+8*z,-8],[-(1+2*z),4*(1+2*z)]])
    assert L0==(L1*M.vstack(T,N)).applyfunc(s.expand)
    assert s.factor(L1.det())==16*(1+2*z)**2
    print("Equilibrium linear rows on (delta(t+k), delta(v+2m))",L1)
    def nilpotent(A,C,ids,k0):
        S=C[:,ids]
        assert S.det().is_number and S.det()!=0
        proj=I-I[:,ids]*S.inv()*C
        assert not any((C*proj).applyfunc(s.expand))
        assert not any((A**k0*proj).applyfunc(s.expand))
        print("  constant minor",S.det(),"power",k0,"kills the kernel")
    nilpotent(B,M.vstack(T,N,T*B,N*B),[2,9,1,6],3)
    A=B.subs(z,-R(1,2))
    row=T-4*N
    nilpotent(A,M.vstack(row,row*A),[2,1],5)
def cover():
    u,R0,cp=s.symbols("u R0 cp")
    Y=(u*u-1)/cp
    base=Y-2
    wf=-8+Y*(7-R0/2+(R0-2)*u/2)
    V=s.factor(wf+2*base**2)
    assert s.simplify((V/Y).subs(u,0)+2/cp+1+R0/2)==0
    sub0={cp:-4/(R0+2)}
    base,wf,V=[s.factor(f.subs(sub0)) for f in (base,wf,V)]
    speed=(u*u-1)*((R0-2)-(R0+2)*u)/4
    assert s.factor(base.diff(u)*speed-V)==0
    pts=[1,-1,(R0-2)/(R0+2)]
    rates=[s.factor((speed.diff(u)/base).subs(u,pt)) for pt in pts]
    vals=[s.factor(base.subs(u,pt)) for pt in pts]
    assert rates==[1,R0/2,-R0/2] and vals==[-2,-2,-4/(R0+2)]
    assert s.cancel(sum(1/l for l in rates))==1
    assert s.cancel(sum(1/(l*val) for l,val in zip(rates,vals)))==0
    bend=s.factor((wf-6*base-4)/(base+2)**2).subs(u,1)
    assert s.factor(bend+(R0-2)/(R0+2))==0
    print("Double cover rates",rates,"marks",vals,"quadratic coefficient",s.factor(bend))
def b_endpoint():
    # The symbols here are the B-end ones, independent of PM.
    a0,j0=s.symbols('a0 j0')
    b1,d1=1/a0,j0/a0
    g4=s.cancel(a0**2*(-4*b1*d1-2*b1-3*d1-7))
    l4=s.cancel(a0**3*(-8*b1**2*d1-4*b1**2-4*b1*d1**2-16*b1*d1+2*b1-3*d1**2-7*d1+26))
    assert s.expand(g4+(4+3*a0)*j0+2*a0+7*a0**2)==0
    assert s.expand(l4+8*j0+4*a0+4*j0**2+16*a0*j0-2*a0**2+3*a0*j0**2+7*a0**2*j0-26*a0**3)==0
    assert s.expand((l4-2*g4+g4**2/4).subs(a0,0))==0
    assert [f.subs({a0:0,j0:2})/4 for f in (g4,l4)]==[-2,-8]
    print("B endpoint, a = 0, b = 1, j = 2 gives g = -2, ell = -8.")
if __name__=="__main__":
    angular()
    stationary(0)
    stationary(1)
    selected_ray()
    cover()
    b_endpoint()
    print("All stated symbolic checks passed.")
