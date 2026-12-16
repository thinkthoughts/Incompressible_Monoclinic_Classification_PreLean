"""Test the component of horizontal equilibria with z=2A^2, A nonzero."""
from linear import *
from sympy.polys.matrices import DomainMatrix as DM
import station as ct
from sympy import QQ
x,Y,W=ct.s,ct.y,ct.W0
I=eye(24)
dc=Mat([[1,-1,0,-1,-1]+[0]*19])/2
F,G,R,_=ct.initial()
base=ct.c
wt=ct.E
pr=I-wt*base*dc
f=pr*F
r=R
g=G
delta=60*x*x-158*x+58*Y+525
pairs=[
([40, 35, 25, 46, 43, 3, 32, 12, 7, 20, 37, 23, 21, 75, 71, 70], [6, 8, 11, 15, 18, 5, 1, 19, 13, 2, 20, 22, 4, 16, 7, 14]),
([13, 35, 20, 9, 26, 19, 8, 42, 0, 39, 24, 16, 23, 91, 71, 72], [3, 8, 16, 6, 19, 13, 0, 7, 17, 20, 2, 15, 11, 18, 21, 14]),
([29, 21, 20, 2, 3, 31, 11, 45, 35, 28, 19, 23, 32, 92, 65, 77], [10, 8, 22, 19, 13, 0, 17, 4, 1, 16, 18, 2, 12, 11, 15, 7]),
([6, 25, 21, 5, 37, 38, 15, 39, 9, 0, 43, 24, 18, 92, 75, 65], [9, 16, 7, 20, 8, 21, 10, 5, 13, 17, 11, 1, 22, 14, 3, 0]),
([47, 4, 25, 31, 1, 13, 3, 44, 29, 19, 34, 21, 22, 66, 65, 72], [15, 12, 2, 13, 6, 18, 5, 10, 16, 7, 22, 14, 17, 19, 3, 4]),
([15,3,12,7,5,2,8,25,32,37,23,21,225,199,217,209],[0,1,2,3,5,6,7,8,10,11,12,14,15,16,19,21])]
def minor_check():
    dom=QQ.poly_ring(Y,W)
    def dm0(M):return DM.from_Matrix(M.subs(x,0).applyfunc(s.expand)).convert_to(dom)
    M,N,L=map(dm0,(f,g,r))
    for i in range(3):L=L.vstack(L*M,L*N)
    Lw=L.to_Matrix().subs(Y,0)
    L0=Lw.subs(W,0)
    assert rk(L0)==9 and rk(join(L0,Lw.diff(W).subs(W,0)*ker(L0)))==16
    print("Leading pure w direction adds seven ranks at the origin")
    ls=[]
    for ix,jx in pairs:
        v=s.Poly(L.extract(ix,jx).det().as_expr(),W,Y)
        j=min(j for _,j in v.monoms())
        ls.append(v.exquo(s.Poly(Y**j,W,Y)))
    assert j==0 and s.cancel(v.eval(Y,0).as_expr()/W**10).is_number
    h=s.Poly(0,Y,domain=QQ)
    for i,j in [(0,2),(1,3),(1,4),(2,4),(5,2)]:
        h=h.gcd(ls[i].resultant(ls[j]))
    assert h.monic().as_expr()==Y**36
    print('Six minors at s=0, gcd y^36, last minor at y=0',v.eval(Y,0).as_expr())
minor_check()
D=s.QQ.poly_ring(x,Y,W)
def dm(M):return DM.from_Matrix(M.applyfunc(s.expand)).convert_to(D)
at={x:1,Y:2,W:4}
def solve(A,B):
 i=piv(A.subs(at).T)
 print('piv',i)
 assert len(i)==A.cols
 X,d=dm(A[i,:]).solve_den(dm(B[i,:]))
 assert d
 out=dm(A)*X-dm(B)*d
 return X.to_Matrix(),d.as_expr(),out.to_Matrix()
A=stack(f+3*I,r,dc)
AP=Mat([[0,0,2,0,0,2,-1,-1]+[0]*16,[0,0,-2,0,0,2,1,-1]+[0]*16])
V,den,j1=solve(stack(A,AP),stack(Z(A.rows,2),eye(2)))
print('res',not any(j1))
h0=s.gcd_list(list(V))
V=V.applyfunc(lambda z:s.cancel(z/h0))
q=stack(f+6*I,r,dc,r*g)
i=piv(q.subs(at).T)
def ev2(rows,u,t):
 from sympy.polys.rings import ring
 P,*x0=ring("s y W",s.QQ)
 u,t=[[P.from_expr(s.expand(y)) for y in col] for col in (u,t)]
 @lru_cache(None)
 def ev(m,i):
    if not m:return P.one if i==0 else P.zero
    return u[m[0]]*ev(m[1:],i)+(t[m[0]]*ev(m[1:],i-1) if i else P.zero)
 return Mat([sum((ev(mm,2)*s.QQ.convert(c) for mm,c in row),P.zero).as_expr() for row in rows])
def qv(v):
    z=ev2(ct.walk[0],base,v)
    return stack(-pr*(z-(dc*F*v)[0]*wt*v),-ev2(ct.ff,base,v),Z(1,1),-r*ev2(ct.walk[1],base,v)-ev2(ct.ff,base,v+g*v)+ev2(ct.ff,base,v)+ev2(ct.ff,base,g*v))
b1=qv(V[:,0]);b2=qv(V[:,1])
U0,d0,out=solve(q,join(b1,b2,qv(V[:,0]+V[:,1])-b1-b2))

assert not any(j1) and s.cancel(den/delta).is_number and h0.is_number
K=join(wt*base,ct.T.diff(ct.a).subs({ct.a:1,ct.z0:2})+4*ct.T.diff(ct.z0).subs({ct.a:1,ct.z0:2}),base.diff(x),base.diff(Y),base.diff(W))
idx=[0,2,8,17,23]
def check(M):assert not any(M.applyfunc(s.expand))
check(f*K)
check(G*K)
check(R*K)
zdir=ct.T.diff(ct.z0).subs({ct.a:1,ct.z0:2})
check(stack(R*zdir,G*zdir,f*zdir+K[:,1]/2-2*zdir))
check(stack(R*V,dc*V,f*V+3*V))
check(AP*join(K,zdir))
assert K[idx,:].det().is_nonzero
GV=K[idx,:].inv()*(G*V)[idx,:]
check(G*V-K*GV)
J=GV[2:,:]-Mat([2*x,4*Y,6*W])*GV[1,:]
L=((x-Y)*J[1,:]-(W+2*Y)*J[0,:]).applyfunc(s.factor)
u=Mat([L[0,1],-L[0,0]])
print('L',L)
H0=(Y-x)*(Y+2*x**2)
C=s.cancel(s.resultant(L[0],L[1],W)/(216000*x*H0*delta))
C=s.Poly(C,Y,x,domain=QQ)
assert C.degree(Y)==3 and C.is_irreducible
assert C.LC()!=0 and s.Poly(C.as_expr(),Y).LC()==32*x+1848
print('C',C.as_expr())
assert s.gcd(s.Poly(L[1].diff(W),Y,x),s.Poly(H0*C.as_expr(),Y,x)).total_degree()==0
a0,b0=[D.from_sympy(h) for h in u]
def num(h):
    return sum(D.from_sympy(c)*q for c,q in zip(h,[a0**2,b0**2,a0*b0]))
def residual(i):
    h=num(out[i,:])
    k=D.from_sympy(delta**2)
    assert h%k==0
    return s.Poly((h//k).as_expr(),x,Y,W).clear_denoms(convert=True)[1].primitive()[1]
p0,p1=map(residual,[27,41])
assert [p.degree(W) for p in (p0,p1)]==[5,6]
print("quadratic rows applied to the slope kernel",p0.degree_list(),p1.degree_list())
Y0=-2*x**2-x
w0=(x-Y0)*Y0.diff(x)-2*Y0
assert all(s.expand(h.as_expr().subs({Y:Y0,W:w0}))==0 for h in (p0,p1))
def der(h):return h.diff(x)*s.Poly(x-Y,x,Y,W)+h.diff(Y)*s.Poly(W+2*Y,x,Y,W)
def spec(h):return s.Poly(h.eval(x,1).as_expr(),W,Y,domain=QQ)
p2=der(p0)*p1.diff(W)-der(p1)*p0.diff(W)
a1,b1,c1=map(spec,[p0,p1,p2])
assert a1.degree()==5 and b1.degree()==6
result=a1.resultant(b1)
fact=s.Poly((H0.subs(x,1)*C.eval(x,1).as_expr())**4*(Y+3),Y,domain=QQ)
remain=result.exquo(fact)
assert result.degree()==66 and remain.degree()==45
assert remain.gcd(fact).degree()==0
assert remain.gcd(a1.resultant(c1)).degree()==0
print("s=1 resultant degree 66, residual degree 45 coprime to tangent test")

# A surface would have a monic relation in W dividing this binary resultant.
U=dm(out[[27,41],:].subs(Y,1))
d1,d2,d3=[U.extract([0,1],ij).det() for ij in ([1,2],[2,0],[0,1])]
surf=s.Poly((d1*d2-d3*d3).as_expr(),W,x,domain=QQ)
fl=surf.factor_list()[1]
assert surf.degree(W)==10
for h,j in fl:
    assert s.degree(s.Poly(h.as_expr(),W).LC(),x)>0
print('At y=1 the surface test has (degrees, multiplicity)',[(v.degree_list(),j) for v,j in fl])
