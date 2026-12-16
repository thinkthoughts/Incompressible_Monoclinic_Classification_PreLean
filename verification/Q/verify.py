"""Quadratic normal-cone identities. Only SymPy and this packet's data are used."""
import json
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy import Matrix as Mat
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.rings import ring

if not __debug__:
    raise RuntimeError("Assertions required")
Dct={name:[] for name in ['H','G','D','R','det']}
for line in Path(__file__).with_name('transverse.jsonl').read_text().splitlines():
    name,index,row=json.loads(line)
    assert index==len(Dct[name])
    assert all(sum(i<20 for i in ids)<=2 and all(0<=i<22 for i in ids) for n,b,*ids in row)
    Dct[name].append([(tuple(ids),s.Rational(n,b)) for n,b,*ids in row])
H,G,D,R,det=Dct.values()
assert list(map(len,Dct.values()))==[22,22,21,16,1]
a,u,L,K,v,p,j,y,w,c=s.symbols("a u L K v p j y w c")
xs=[a,u,L,K,v,p,j]
W=y**2-2*y+w
V=2*y**2+w
m=4*y-1
E=s.eye(22)
stack=Mat.vstack
F=stack(E[0,:],E[1,:]-E[0,:],(E[10,:]+E[11,:])/2,
        (E[11,:]-E[10,:])/2,E[16,:],
        2*E[1,:]-E[3,:]+2*E[0,:]-E[2,:],
        2*E[1,:]-E[3,:]-2*E[0,:]+E[2,:])
fixed=stack(F,E[20:,:])
B=s.zeros(22,1)
B[20],B[21]=y+2,w+8

def ev(rows,at):
    return Mat([sum(k*s.prod(at[i] for i in ids) for ids,k in row) for row in rows]).applyfunc(s.expand)

def jac(rows):
    def part(row,i):
        return sum(k*ids.count(i)*s.prod(B[jj] for t0,jj in enumerate(ids) if t0!=ids.index(i))
                   for ids,k in row if i in ids)
    return Mat([[part(row,i) for i in range(22)] for row in rows]).applyfunc(s.expand)
def check(M):
    for el in M:
        assert s.cancel(el)==0,s.factor(el)
def sub(M,at):
    return M.xreplace(at).applyfunc(s.cancel)

h,g,d,r=map(jac,(H,G,D,R))
check(stack(ev(H,B),ev(G,B),ev(R,B),ev(D,B)[:20,:]))
assert ev(D,B)[20]==-V
assert ev(det,B)[0]==1 and jac(det)==-E[10,:]-E[11,:]
# The entire D twist numerator is proportional to t. Check the restriction
# of this identity through transverse degree two.
assert all(12 in ids for ids,k in D[12]) and d[12,12]==-y
Q=stack(r,r*h,r*g).applyfunc(s.expand)
keep=[0,1,2,3,4,5,6,8,9,16,17,19,32]
C=stack(Q[keep,:],fixed)
domain=s.QQ.poly_ring(y,w)
Cdm=DM.from_Matrix(C).convert_to(domain)
num,den=Cdm.inv_den()
assert (Cdm*num-DM.eye(22,domain)*den).is_zero_matrix
num=num.to_Matrix()
den=den.as_expr()
det0=-188743680*y*V*(y-2)*(y+2)*m*W**3*(w+y**2+2*y)
assert s.expand(Cdm.det().as_expr()-det0)==0
print("Pivot determinant",s.factor(det0))
X=(num[:,13:20]/den).applyfunc(s.cancel)*Mat(xs)
X=X.applyfunc(s.cancel)
check(Q*X)
assert X[12]==0
check(fixed*X-Mat(xs+[0,0]))
hat=-F[:,:21]*d*X
k=(V*p+(y+2)*j)/m
HX=fixed*h*X
GX=fixed*g*X
check(Mat([hat[5]-3*y*p/2-j+2*k,hat[6]-(3*y/2+2)*j-k,HX[2]-k,HX[5],HX[6]]))
check(GX[:7,:]-Mat([L/2,0,0,-k,k/2,0,0]))
# H,G take a column of ker Q to another column of ker Q.
check(Q*h*X)
check(Q*g*X)
print("Relative rank 13, pressure system and horizontal rows checked")

straight={L:0,j:-2*(y+1)*p,w:6*y+4}
silent={p:0,j:0,L:0}
check(sub(hat,straight)[:6,:]-Mat([
    y*a/2+(3-y)*(u-p)/2+5*(y+2)*p/4,3*y*u/2-2*(y+1)*p,
    0,y*K,y*v,-(y+4)*p/2]))
check(sub(GX,straight)[7:,:]+Mat([2*p*(y+1)*(y+2),12*p*(y+1)*(y+2)]))
check(sub(hat,silent)-Mat([y*a/2+(3-y)*u/2,3*y*u/2,0,y*K,y*v,0,0]))
survive={**silent,u:0}
col=Mat([a,a,2*a,2*a,a,-a,2*a,-2*a,2*(y-1)*a,2*(y-1)*a,
         -K,K,0,(K+v)/2,-v,-v,v,K+v,4*v,4*v,0,0])
check(sub(X,survive)-col)
check(h*col+col.diff(a)*(K+v))
check(g*col)
check(-d[:20,:]*col-V*col[:20,:].diff(y)-col[:20,:].jacobian([a,K,v])*Mat([y*a/2,y*K,y*v]))
print("Surviving column and all three motions checked")

# Polynomial arithmetic for the second Taylor coefficient.
A,*generators=ring('a u L K v p j y w',s.QQ)
def cv(M):return [A.from_expr(x) for x in M]
def mat(M):return [cv(row) for row in M.tolist()]
def dot(A0,X0):return [sum((b*v for b,v in zip(row,X0) if b and v),A.zero) for row in A0]
def add(X0,Y0):return [x+y for x,y in zip(X0,Y0)]
center=cv(B)
def second(rows,x0):
    @lru_cache(None)
    def mon(ids,i):
        if i<0 or i>len(ids):return A.zero
        if not ids:return A.one
        return center[ids[0]]*mon(ids[1:],i)+x0[ids[0]]*mon(ids[1:],i-1)
    return [sum((s.QQ.convert(k)*v for ids,k in row if (v:=mon(ids,2))),A.zero) for row in rows]
def compose(field,J,x0):
    vel=dot(mat(J),x0)
    # Polarized part of R' applied to the first-order field.
    res=second(R,add(x0,vel))
    res=add(res,[-z for z in second(R,x0)])
    res=add(res,[-z for z in second(R,vel)])
    return add(res,dot(mat(r),second(field,x0)))

dx=cv((m*X).applyfunc(s.cancel))
b2=second(R,dx)+compose(H,h,dx)+compose(G,g,dx)
v2=dot(mat(-num[:,:13]),[b2[i] for i in keep])
res=add(dot(mat(Q),v2),[A.from_expr(den)*b for b in b2])
den2=den*m**2
def value(f,at={}):
    return s.cancel(f.as_expr().xreplace(at)/den2.xreplace(at))
rp=Mat([value(res[i]) for i in [7,20]])
piv=rp.diff(L).jacobian([p,j])
check(rp-L*piv*Mat([p,j]))
zpoly=(13*y+14)*w**2+(33*y**3+200*y**2-44*y)*w+6*y**5+184*y**4+256*y**3-176*y**2
ds=s.factor(piv.det())
val=s.cancel(ds*m*(w+y**2+2*y)/(2*V*zpoly))
print("Quadratic pressure minor",ds)
assert val==1
assert value(res[18],{p:0,j:0})==3*L**2/2
print("Row 18 on p = j = 0 is 3 L^2/2")
for d0 in [det0, *s.fraction(ds)]:
    pol=s.Poly(d0,y,w)
    hi=max(2*i+3*j0 for i,j0 in pol.monoms())
    assert [j0 for i,j0 in pol.monoms() if 2*i+3*j0==hi]==[0]

# Divided G field. Only the readings u,p have to be known to second order.
for i in [1,5]:
    check(F[i,:]*g*X)
g2=add(dot(mat(g),v2),[A.from_expr(den)*q for q in second(G,dx)])
gu,gp=[value(q,straight) for q in dot(mat(F[[1,5],:]),g2)]
assert s.expand(4*gu+33*p**2*y**2+52*p**2*y+20*p**2+90*p*u*y+76*p*u+52*u**2)==0
assert s.expand(2*gp+p*(5*p*y+2*p+6*u))==0
T=value(v2[12],straight)
T0=(p*p*(23*y**3-68*y**2-192*y-120)+p*u*(54*y**2-172*y-176)+32*u*u*(y-4))/(4*(y+2)**2)
assert s.cancel(T-T0)==0
def Mstraight(expr):
    return (2*(y+1)*(y+2)*expr.diff(y)-(y+4)*p*expr.diff(p)/2
            +(3*y*u/2-2*(y+1)*p)*expr.diff(u))
ratio=(u/p-1)/(y+2)
assert s.cancel(Mstraight(ratio))==0
mu={u:p*(1+c*(y+2))}
fn=s.factor(((Mstraight(T)-y*T)/p**2).subs(mu)*2/(y+2))
gc=gu/p*ratio.diff(u)+gp/p*ratio.diff(p)-2*(y+1)*(y+2)*ratio.diff(y)
fg=s.factor(gc.subs(mu)*(-4)/(y+2))
assert fn==160*c**2+270*c+129 and fg==40*c**2+72*c+33
assert s.resultant(fn,fg,c)==286560
print("Straight graph normal and horizontal polynomials",fn,fg,"resultant 286560")

Tn=value(v2[12],silent)
assert s.cancel(Tn-8*u**2*(y-4)/W)==0
print("Remaining quadratic twist",s.factor(Tn))
N,Y,Z,A0,der=s.symbols('N Y Z A0 der')
# N=(w+y^2-2y)/(y-4), M N=2yN. Treat N as the independent variable.
assert s.cancel(V.subs(w,N*(y-4)-y*y+2*y)-((y-4)*N+y*(y+2)))==0
raw=2*y*N*der-(y-4)*N-y*(y+2)
# At finite y and N tending to infinity set Z=-1/N, y=4+A0.
pole=s.expand((raw.subs({y:4+A0,N:-1/Z,der:Z**2*der}))*Z)
assert s.expand(pole-(A0-24*Z-10*Z*A0-Z*A0**2-8*Z**2*der-2*Z**2*A0*der))==0
# At y=N=0 set y=N(2+A0).
small=s.cancel(raw.subs({y:N*(2+A0),der:2+A0+N*der})/(2*N))
assert s.expand(small+(A0-(1+A0/2)*(N*(1+A0)+2*N**2*der)))==0
print("Both singular differential equations checked")
# Direct independent tests on the two earlier models.
assert s.simplify(((w+y*y-2*y)/(y-4)).subs({w:-2,y:-1})+s.Rational(1,5))==0
t,b0=s.symbols("t b0")
yt=(b0+2)*(1-t*t)/4-2
wt=(yt+2)*(7-b0/2+(b0-2)*t/2)-8
speed=(t*t-1)*(b0-2-(b0+2)*t)/4
q0=(b0-2)/(b0+2)
assert s.expand(yt.diff(t)*speed-wt-2*yt**2)==0
Y0=-4/(b0+2)
assert s.cancel(yt.subs(t,q0)-Y0)==0 and s.cancel(speed.subs(t,q0))==0
assert s.cancel((wt+yt**2-2*yt).subs(t,q0)+Y0*(Y0+2))==0
assert s.cancel(yt/(2*speed)-1/(2*(t-1))-1/(b0*(t+1))+1/(b0*(t-q0)))==0
assert s.cancel(y/(4*(y+1)*(y+2))-1/(2*(y+2))+1/(4*(y+1)))==0
print("Stationary points and logarithmic differentials checked on both models")
# Relative tangent representation at the positive mark. All coordinates
# in this calculation are columns in the twenty deviation slots.
mark={y:-2,w:-8}
lh,lg,ld,cr=[x0[:,:20].subs(mark) for x0 in (h[:20,:],g[:20,:],d[:20,:],r)]
Q0=cr
while True:
    before=Q0.rank()
    Q0=stack(Q0,Q0*lh,Q0*lg,Q0*ld)
    Q0=Q0[Q0.T.rref()[1],:]
    if before==Q0.rows:break
assert Q0.rank()==9
assert [20-stack(Q0,ld-i*s.eye(20)).rank() for i in range(1,6)]==[2,3,3,2,1]

def fiber_columns():
    P,A,T0,K0,V0,b,c,l,mu=fs=s.symbols("P A T0 K0 V0 b c l mu")
    B0=2*A+P/2
    z0=-2*b+2*c+l
    v1=[A,A+P,B0,B0,A,-A-P,B0,-B0,-3*B0,-3*B0]
    v3=[b,c,l,z0,-b,c,-l,z0,l,z0]
    W0=T0+2*V0
    v2=[T0,K0,T0+K0,V0,-W0,-W0,W0,2*V0,4*W0,4*W0]
    v4=[0,0,0,mu,-2*mu,-2*mu,2*mu,0,4*mu,4*mu]
    U=Mat([q+r for q,r in zip(v1+v2,v3+v4)]).jacobian(fs)
    Y=Mat([2*(T0+K0),-2*(T0+K0+V0),-6*b+6*c+4*l,
           -4*b+4*c,10*b-6*c-6*l,-2*mu,-2*mu,-4*mu,0]).jacobian(fs)
    assert U.rank()==9
    check(stack(Q0*U,cr*U,ld*U-U*s.diag(1,1,2,2,2,3,3,3,4),lg*U,lh*U-U*Y))
    assert [(Y**i).rank() for i in range(5)]==[9,6,3,1,0]
    assert list((Y**3)[:,8])==[-32]+[0]*8
    check(Y*s.eye(9)[:,0])
    check(Y*s.eye(9)[:,1])
    check(Y*(s.eye(9)[:,3]-s.eye(9)[:,2]))
    check(U[:,1]-col[:20,:].diff(a).subs(mark))
    check(U[:,3]-U[:,2]-(col[:20,:].diff(K)-col[:20,:].diff(v)).subs(mark))
    assert F[[5,0],:20]*U[:,:2]==s.eye(2)
    print("Endpoint eigenspaces 2 3 3 2 1, positive restriction 2 3 3 1")
    print("Horizontal ranks 9 6 3 1 0, G zero, fixed plane checked")
    return U
Uend=fiber_columns()
if __name__=="__main__":
    import sys
    if len(sys.argv)>1:
        from rebuild import check_table
        check_table(Path(sys.argv[1]),Uend)
print("All stated symbolic checks passed.")
