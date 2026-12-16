"""Exact B-chart transport and order tests. Python 3.12 and SymPy 1.14."""
import json
from pathlib import Path
import sympy as s
if not __debug__:raise ValueError("Enable assertions")
M=s.Matrix
data=json.loads(Path(__file__).with_name('columns.json').read_text())
vs=s.symbols(data['vars'])
x,B,F,e,g,l,i,j,m,n,o=vs
p=s.Symbol("p")
def ck(f):
    q=s.cancel(f)
    assert q==0,s.factor(q)
def dec(terms):
    return sum((s.Rational(a,b)*s.prod(vs[t] for t in ids) for a,b,*ids in terms),s.S.Zero)
def col(key):
    return [None]+[M(list(map(dec,v))) for v in data[key]]
S,U,G=map(col,['S','U','G'])
assert len(S)==len(U)==len(G)==7
def readings(q):
    return (q[8],q[10],2*q[5]-q[7]+2*q[2]-q[6],q[17],q[0]+q[4],2*q[5]-q[7]-2*q[2]+q[6])
def vel(r):
    return U[r+1]-r*U[2][8]*S[r][:23,:]
Y=vel(1)[10]
E0,gg=readings(vel(2))[2:4]
I,J=readings(vel(3))[4:]
M0,N=readings(vel(4))[4:]
O=readings(vel(5))[4]
Z=vel(2)[10]-(4*x-2)*Y
A=2*vel(3)[8]-16*x*Y-4*Z+E0
D0=dict(zip(vs[:10],[Y,Z,A,E0,gg,None,I,J,M0,N]))
def D(f):
    assert not f.has(l,o)
    return s.expand(sum(f.diff(h)*w for h,w in D0.items() if w is not None))
assert not any(G[1]) and not any(G[2].applyfunc(s.expand)) and not any(G[3].applyfunc(s.expand))
ck(G[4][0]);ck(G[5][0]);ck(G[6][0])
L=M([dec(data["Q5"]),D(S[4][1])+4*U[2][8]*S[4][1]-U[5][1],G[4][4]])
C=L.jacobian([m,n]).row_join(L.diff(e).diff(l))
ck(C.det()+375*(2*x-1)/11767)
coef=C.inv()*(-L.subs({m:0,n:0})+C[:,2]*e*l)
ms,ns,el=map(s.cancel,coef)
Q=s.cancel(s.Rational(3,82)*(e*l-el))
def ev(f):return s.cancel(f.xreplace({m:ms,n:ns}))
for t in L:
    assert s.cancel(ev(t)/Q).free_symbols<={x}
q6=ev(dec(data['Q6']))
ck(q6.diff(o)-1)
os=s.cancel(o-q6)
def substitute(f):return s.cancel(f.xreplace({m:ms,n:ns,o:os}))
D1={w:substitute(h) for w,h in D0.items() if w not in (l,m,n)}
def diff(h):
    assert not h.has(l,m,n,o)
    return s.cancel(sum(h.diff(t)*v for t,v in D1.items()))
# Q6 has eliminated the slot o also in T.
# T is W(i)+3*r3*i. It is retained in the equations.
T=substitute(G[6][4])
N0=s.cancel(diff(ns)-substitute(N))
O0=s.cancel(diff(os)-substitute(O))
ck(D1[x]-g*x-2*x*x+6*B);ck(2*D1[B]-4*g*B+5*F+i)
ck(D1[i]-i*(3*g+4*x));ck(D1[g]-2*g*g-l)
print('B chart. Three pivots and all four transport rows constructed.')
r3=G[4][8]
Wx=G[4][10]-(x-1)*r3
f1=(-S[1][24]-S[1][25]-S[1][2]+S[1][5])/2
ck(f1-3*x)
# [D_b,G] at degree four determines the fourth motion on S_1.
d4=G[5][8]-2*Wx-4*x*r3-i*U[2][8]-f1*r3
G2=G[5][:23,:]-d4*S[1][:23,:]-i*U[2]-f1*G[4][:23,:]-2*r3*S[2][:23,:]
ck(G2[8]-2*Wx)
Wx,Wb,Wg=map(substitute,[Wx,G2[10]-(4*x-2)*Wx,G2[17]])
print('Corrected weight-five projection checked.')
d=g*g-2*g+l
K=g+2
X0=[x,B,F,e,j,i]
orig=dict.fromkeys(X0,0)
def lin(h0):
    return s.factor(sum(h0.diff(t).xreplace(orig)*t for t in X0))
ck(lin(N0)-d*i)
ck(lin(Q).subs(i,0)-s.Rational(3,82)*(8*F*(g+1)+e*(l-6*g-4)+K*j))
ck(lin(T).subs(i,0)-K*(e*K-4*F)/176)
H=s.cancel(O0-(21*g*g+276*g-32*l+212)*N0/(960*K)+41*K*Q/960+(11*g*g-12*g+11*l+20)*T/(40*K))
ck(lin(H))
print('Linear transverse equations and cancellation verified.')


V=2*g*g+l
# Exact vanishing on the comparison graph, and variation at fixed x.
base={v:0 for v in (B,F,e,i,j,m,n,o)}
for f in [N0,Q,T,H,Wx,Wb,Wg,ms,ns,os,D1[B],D1[F],D1[e],D1[j]]:
    ck(f.subs(base))
u=K*K-12*g*x*x-16*g*x+3*l*x+24*x**3-32*x*x-8*x
direct={B:s.S.One,F:-4*x/5,i:0,
        e:-8*x*(49*g*x+2*g+366*x**3-146*x*x+106*x+4)/(5*u),
        j:-8*x*(-4*g*g+366*g*x*x+350*g*x-61*l*x-2*l+684*x*x+228*x)/(5*u)}
for f in (N0,Q,T,H,Wb):
    ck(sum(f.diff(v).subs(base)*vv for v,vv in direct.items()))
print("All powers of x in the linear variation checked.")
# Exact transport for the shifted variable.
ps={F:p-4*B*x/5}
Dp=(D1[F]+4*(D1[B]*x+B*D1[x])/5).subs(ps)
ck(15*(2*x-1)*Dp-(252*B**2+540*B*p+108*B*i+90*p*g*x-45*p*g+60*p*x**2+120*p*x+20*g*i-12*i*x**2+36*i*x+40*i))
# Linear laws up to (x,B,F)*(F,B^2,Bx^2) and the B^2,Bx^2 coefficients.
def weight(z,wt,n0):
    a0,b0=s.fraction(s.cancel(z))
    assert not b0.has(B,F,e,j,i) and b0.subs(x,0)!=0
    pol=s.Poly(a0,*X0)
    return sum((coef*s.prod(u0**k0 for u0,k0 in zip(X0,mon))
                for mon,coef in pol.terms() if sum(t*w for t,w in zip(mon,wt))==n0),s.S.Zero)/b0.subs(x,0)
def through(z,wt,degree):
    for k0 in range(degree):ck(weight(z,wt,k0))
    return s.factor(weight(z,wt,degree))
w4=[1,2,4,4,4,5]
ck(through(Q,w4,4)-3*(48*B**2+32*B*x**2+8*F*(g+1)+e*(l-6*g-4)+K*j)/82)
ck(through(T,w4,4)-K*(-300*B**2-68*B*x**2-4*F+K*e)/176)
ck(through(D1[F],w4,4)+12*B**2+8*B*x**2-3*F*g)
ck(through(D1[j],w4,4)-84*B**2-40*B*x**2-j*(3*g+2))
print("Pressure and twist elimination checked.")
# The edge of the monomial support, with weights 1,2,3.
w5=[1,2,3,3,3,5]

sub1={e:4*F/K,j:-4*V*F/K**2}
M2=M([Q,T]).jacobian([e,j]).subs(orig)
co4=-M2.inv()*M([weight(a0,w5,4).subs(sub1) for a0 in (Q,T)])
co4=co4.applyfunc(s.factor)
d4={e:co4[0],j:co4[1]}
def fac5(f):
    f4=weight(f,w5,4)
    ck(f4.subs(sub1))
    for k0 in range(4):ck(weight(f,w5,k0))
    return s.factor((weight(f,w5,5)+sum(f4.diff(h)*v for h,v in d4.items())).subs(sub1))
ck(through(N0,w5,5)-d*i-(g-4)*(234*B**2*x+60*B*x**3+135*B*F+75*F*x*x)/5)
ck(fac5(H)-3*d*(48*B**2*x+20*B*x**3+2*B*F+25*F*x*x)/(16*K))
ck(through(Wx,w5,4).subs(sub1)-60*B**2-24*B*x*x-(34-4*V/K**2)*F*x)
ck(fac5(Wb)-s.Rational(256,5)*B**2*x-s.Rational(64,3)*B*x**3
   +4*B*F*(g*g-12*g+2*l-12)/K**2-s.Rational(80,3)*F*x*x)
through(Wg,w5,3)
through(Wg,w4,4)
print("Transport terms of weights three through five verified.")
w2=[1,1,1,1,1,2]
ck(through(N0,w2,2)-d*i-27*(g-4)*B*F+s.Rational(135,2)*F**2)
h2=s.cancel(through(H,w2,2).subs(sub1))
ck(h2-h2.diff(F,2)*F**2/2-3*d*B*F/(8*K))
ck(h2.subs(l,6*g+4)-3*F*(4*B*K-(28*g+69)*F)/32)
through(Wx,w2,2)
ck(through(Wb,w2,2).subs(sub1)+4*B*F*(g*g-12*g+2*l-12)/K**2)
print("Ordinary quadratic terms verified.")


# Data outside the displayed weight ranges and comparisons to all B orders.
assert not N0.has(e,j)
ck(U[2][8]+2*x+g)
ck(N0.subs({i:0,F:-4*B*x/5}).diff(B).subs(B,0))
assert not Wx.has(e)
ck(Wx.subs({B:0,F:0,i:0,x:0}))
ck(substitute(r3).subs(base))
for w in (M0,N,O):ck(w.subs({**base,x:0}))
ck(lin(Wx)-4*K*i)
ck(lin(Wg).subs({j:0,i:0}))
# The b=1 formal comparison with arbitrary x,g,l.
r=s.Symbol("r")
s0=r/(1-2*x*r)
z0=-4*x*s0
q0=(z0-6)/8
b0=s0+z0/4
v0=2*s0**2+s0*z0-g*s0**2
tt=[s.S.Half,-s.S.Half,s.S.Half,-s.S.Half,-s.S.Half,s.S.Half,1,1,s0,
    q0,-b0,s0/2,-b0,b0,-s0/2,s0,-s0,g*s0**2,2*s0*q0,v0,v0,(g-1)*s0**2,(g-1)*s0**2,l*s0**3]
for k0,u0 in enumerate(tt):
    pol=s.sympify(u0).series(r,0,6).removeO().expand()
    for r0 in range(1,6):
        ck(S[r0][k0].subs(base)-pol.coeff(r,r0))
print("Straight set invariant under U. All 120 comparison entries checked.")
# Consequences of the two transports in the valuation argument.
alpha=6*g+4
dg=2*(g+1)*(g+2)
H0=(28*g+69)/K
ck(dg*H0.diff(g)+g*H0+10-(28*g**2+53*g-6)/K)
f=(g-4)/K**2
assert s.factor(dg*f.diff(g)+2*g*f).subs(g,4)!=0
c,u=s.symbols('c u')
p1=48*c*c+20*c+(2*c+25)*u
p2=234*c*c+60*c+(135*c+75)*u
p3=-120*c**3+16*c*c/5+64*c/3+(-56*c+s.Rational(80,3))*u
ck(s.resultant(p1,p2,u)+6*c*c*(1002*c+55))
assert s.groebner([p1,p2,p3],u,c,domain=s.QQ).reduce(c*c)[1]==0
assert p3.subs({c:-s.Rational(5,12),u:0})!=0
assert (-56*c+s.Rational(80,3)).subs(c,-s.Rational(25,2))!=0
ck(s.Rational(126,5)-15*s.Rational(232,125)+s.Rational(66,25))
print("Order comparisons and exceptional ratios checked.")
print("All exact checks passed.")

