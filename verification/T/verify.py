"""Four common rates on the chart P=1. All arithmetic is exact."""
from pathlib import Path
import json
import sympy as s
if not __debug__: raise ValueError("Enable assertions")
xs=s.symbols('a T k v y S c d m z')
a,T,k,v,y,S,c,d,m,z=xs
r,g,q,p,l=s.symbols('r g q p l')
def read(row):
    return sum(s.Rational(n,h)*s.prod(t**i for t,i in zip(xs,mm)) for n,h,*mm in row)
X,W,(f6,f7)=[[read(row) for row in group] for group in json.loads(Path(__file__).with_name('curve.json').read_text())]
def ck(f):
    u=s.cancel(f)
    assert not u,s.factor(u)
def der(f,vars0,mot):
    return s.expand(sum(f.diff(j)*u for j,u in zip(vars0,mot)))
def lin(f,t):
    b=s.expand(f).diff(t)
    assert b and not b.free_symbols,(b,t)
    return s.expand(t-f/b)
def gb(F,vs):
    return s.groebner(F,*vs,domain=s.QQ,order='grevlex')
def unit(F,vs):
    assert list(gb(F,vs))==[1]
R=[s.expand(u-r*w) for u,w in zip(W,X)]
sigma=3+12*a-6*T
G=-4*S+4*T*r+T+12*a**2-8*a*r+6*a-2*k-2*r+4*v+2*y+s.Rational(3,2)
Q=-2*S+T+6*a**2-4*a*r+3*a-r+2*v+3*y/2+s.Rational(3,4)
P0=2*S+4*T*r+2*T+12*a**2-12*a*r+6*a+8*c-4*d-2*k-2*r+4*v+y+s.Rational(3,2)
for f,u in [(G,8*R[0]-4*R[1]),(Q,4*R[0]),(P0,12*R[0]-4*R[1])]:
    ck(der(f,xs+(r,),X+[sigma*r])-sigma*f-u)
print("All three additional common-rate identities checked before any substitution.")
sol={}
for f,x0 in [(G-g,S),(Q-q,y),(R[0],c),(P0-p,d),(R[3],m),(R[4],z)]:
    val=lin(f.xreplace(sol),x0)
    sol={j:s.expand(w.subs(x0,val)) for j,w in sol.items()}|{x0:val}
for f in (G-g,Q-q,R[0],P0-p,R[3],R[4]):
    ck(f.xreplace(sol))
ck(sol[y]-4*T*r+T+g+2*k-2*q)
ck(8*sol[S]-24*T*r+2*T-24*a**2+16*a*r-12*a+6*g+12*k-8*q+4*r-8*v-3)
A,B,F,H=[s.expand(f.xreplace(sol)) for f in (R[1],R[2],f6,f7)]
mot=[s.expand(f.xreplace(sol)) for f in X[:4]]
def wt(f):
    return max(i+j+k0+2*l0 for i,j,k0,l0 in s.Poly(f,a,T,k,v).monoms())
assert list(map(wt,[A,B,F,H]+mot))==[2,2,4,5,2,2,2,3]
print("Six constant pivots and the weighted degree bounds checked.")
zero={r:0,g:0,q:0,p:0}
v0=lin(A.xreplace(zero),v)
ck(v0+T+3*a*a+3*a/2-k+s.Rational(3,8))
def at0(f):return s.expand(f.xreplace(zero).subs(v,v0))
B0,F0,H0=map(at0,[B,F,H])
V0=list(map(at0,mot[:3]))
ck(4*V0[0]-(-8*T*a+32*a**2+20*a-8*k+3))
ck(V0[1]+2*(3*T**2-10*T*a-4*T+4*a*k-k**2+4*k))
ck(V0[2]-(4*T*a-4*T*k+3*T+8*a*k-2*k))
def top3(f):
    return s.Poly(f,a,T,k).homogenize(l).as_expr().subs(l,0)
A1,B1,C1=map(top3,V0)
bk=top3(B0)
ck(bk+2*(T**2-T*a-3*T*k+2*a*k+k**2))
tests=[bk,T*A1-a*B1,k*A1-a*C1,k*B1-T*C1]
for j,vs in [(T,(a,k)),(k,(a,T))]:
    unit([u.subs(j,1) for u in tests],vs)
print("Only the a-axis can support a pole over a zero of the common scale.")
b0=gb([B0,F0,H0,der(B0,(a,T,k),V0)],(T,k,a))
assert not b0.reduce(T**3)[1]
u0=a+s.Rational(1,4)
assert list(b0)==list(map(s.expand,[u0**2*(T-2*k),T**2+4*u0*(T-2*k),T*k+2*u0*(T-2*k),k**2+u0*(T-2*k)]))
ck(-2*B0-(4*T**2-4*T*a-12*T*k-T+8*a*k+4*k*k+2*k))
print("With all four quantities zero, the three-variable ideal contains T cubed.")
half=s.S.Half
chart={T:2*a+half}
def dot(f):return s.expand(f.xreplace(chart))
D=mot[1]-2*mot[0]
def top(f,n):
    return sum(c0*a**i*k**j*v**u for (i,j,u),c0 in s.Poly(dot(f),a,k,v).terms() if i+j+2*u==n)
P1,P2,P3=top(D,2),top(A,2),top(B,2)
ck(P1-2*(12*a*a*r+a*a-4*a*k+k*k+4*r*v-v))
ck(P2-(-24*a*a*r**2+10*a*a*r-3*a*a+8*a*k*r-2*k*k*r-8*r**2*v+6*r*v-v))
ck(P3-2*(2*a*a*r-5*a*a+4*a*k-k*k+2*r*v-v))
for j,vs in [(k,(v,r)),(v,(k,r))]:
    unit([f.subs({a:0,j:1}) for f in [P1,P2,P3]],vs)
u=gb([f.subs(a,1) for f in [P1,P2,P3]],(v,k,r))
for f in (v+8*r-1,(k-2)**2,(4*r-1)*(2*r-1)):
    assert not u.reduce(f)[1]
ck(top(F,4).subs({a:1,k:2,r:s.Rational(1,4),v:-1})-s.Rational(384,1))
print("The constant-scale pole tests leave r=1/2.")
hf={**chart,k:2*a+l,r:half,g:g/2,q:q/2,p:p/2}
val=lin(D.xreplace(hf),v)
ck(val-(-3*a*a+a*g/2-a*q-a/2-3*g/4-l*l+l+p/4-s.Rational(5,8)))
def hr(f):return s.expand(f.xreplace(hf).subs(v,val))
ck(hr(A)+(g+4*l*l-8*l+q+3)/4)
ck(hr(mot[2]-2*mot[0])-g/2)
ss={g:0,q:-4*l**2+8*l-3}
def last(f):return s.expand(hr(f).xreplace(ss))
turn=s.expand((hr(mot[3])-val.diff(a)*hr(mot[0])).xreplace(ss))
pv=lin(turn.coeff(a,1),p)
ck(pv+2*(16*l**4-64*l**3+94*l**2-64*l+17))
j1=s.expand(turn.subs(p,pv))
j2=s.expand(last(F).subs(p,pv)).coeff(a,2)
ck(j1+(4*l**2-8*l+5)*(32*l**4-128*l**3+188*l**2-124*l+31)/2)
ck(j2-(4608*l**4-15360*l**3+20160*l**2-12480*l+3216)/3)
assert s.gcd(s.Poly(j1,l,domain=s.QQ),s.Poly(j2,l,domain=s.QQ)).degree()==0
print("The last two univariate equations are coprime. All curve checks passed.")

# Independent stationary test on the specialized X rows
rows=X+[f6,f7]
subs={}
for x0,i in [(v,0),(S,2),(d,1),(c,3),(m,7),(z,8)]:
    val=lin(rows[i],x0)
    subs={x:s.expand(f.subs(x0,val)) for x,f in subs.items()}|{x0:val}
    rows=[s.expand(f.subs(x0,val)) for f in rows]
c1=-4*T+12*a+1
c2=-8*T*a+2*T+32*a**2+20*a-4*k+2*y+3
ck(2*rows[4]-c1*c2)
unit([f.subs(T,lin(c1,T)) for f in rows],(a,k,y))
ys=lin(c2,y)
sb=gb([f.subs(y,ys) for f in rows],(a,k,T))
for f in (k**3,T**3):
    assert not sb.reduce(f)[1]
assert all(not f.subs({k:0,T:0}) or s.rem(f.subs({k:0,T:0}),(4*a+1)**2*(8*a+3),a)==0 for f in sb)
assert not gb([*list(sb),k,T],(a,k,T)).reduce((4*a+1)**2*(8*a+3))[1]
for aa,vv in [(s.Rational(-1,4),s.Rational(-3,16)),(s.Rational(-3,8),s.Rational(-15,64))]:
    base={a:aa,T:0,k:0}
    assert ys.subs(base)==0
    base[y]=0
    assert all(f.subs(base)==(vv if u==v else 0) for u,f in subs.items())
    assert all(not f.subs(dict.fromkeys(xs,0)|{a:aa,v:vv}) for f in X+[f6,f7])
print("The two stationary values on the finite chart checked independently.")
