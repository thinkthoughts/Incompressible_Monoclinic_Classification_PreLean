from relative import *
C1,C3,G1,G3,D4=sp.symbols('C1 C3 G1 G3 D4')
change={t:0,k:2,d:D4+1,g:(G1+G3)/2,h:(G1-G3)/2,p:(C1+C3)/2,l:(C1-C3)/2}
V=[a[0],b[0],C1,G1,e,s,a[1],b[1],C3,G3,D4]
wts=[1]*4+[2]*2+[3]*4+[4]
xx=M.subs(change)
nn=sp.symbols('n:9')
K=sp.Matrix.vstack(*[(a[j]*xx-I*b[j]*phase(xx)).reshape(1,9) for j in range(2)],sp.Matrix(1,9,nn))
rates=B.T.inv()*K
R=(L*sp.Matrix(list(rates))-rhs.subs(dict(zip(x,list(xx))))).applyfunc(sp.expand)
A,u0=sp.linear_eq_to_matrix(R,nn)
El=sp.Matrix.vstack(*[z.T for z in A.T.nullspace()])
raw=list(El*u0)+[eq.subs(change) for eq in EQ[18:20]]
def grade(E,V,wts):
 mon=sorted(set(sum([sp.Poly(f,*V).monoms() for f in E],[])),key=lambda m:(sum(i*j for i,j in zip(wts,m)),sum(m),m))
 poly=[sp.Poly(f,*V) for f in E]
 A=sp.Matrix([[f.coeff_monomial(m) for m in mon] for f in poly])
 t0,piv=A.rref()
 return [(sum(i*j for i,j in zip(wts,mon[j])),sp.factor(sum(k*sp.prod(x**n for x,n in zip(V,m)) for k,m in zip(t0.row(i),mon)))) for i,j in enumerate(piv)]

from itertools import combinations
L0=[f for w,f in grade(raw,V,wts)]
qs=[a[0],G3,a[1],D4]
sub={}
for i,f in zip(qs,[0,2,3,4]):
 sub[i]=sp.solve(L0[f].subs(sub),i)[0]
A0=[sp.factor(f.subs(sub,simultaneous=True)) for f in L0]
W=[i for i in V if not i in sub]

y=sp.symbols("y")
def canon(f):return sp.expand(f.xreplace(sub))
def simpl(U):return U.applyfunc(canon)
mat=sp.Matrix
X0=simpl(xx)
Eq=rhs.jacobian(x)
def val(U):return Eq.xreplace(dict(zip(x,list(U))))
def flat(Y):return mat(list(Y))
def im(Y):return Y.reshape(1,9)
def Hor(U,k):return [simpl(k*a[i]*U-I*b[i]*phase(U)) for i in range(2)]
def Cn(U,i):
 u,v=B[:,i],B[:,2]
 return (B.inv()*((U.T*u).cross(v)-(U.T*v).cross(u))).applyfunc(sp.expand)
def act(C,Y):return sum((z*t0 for z,t0 in zip(C,Y)),sp.zeros(3))
def RH(hs,target):
 return simpl(target-L*flat(B.T.inv()*mat.vstack(*map(im,hs),sp.zeros(1,9))))
P=sp.diag(1,I,I,I,1,1,I,1,1)
# Rotate equations by row to rational coefficients, inputs X1 have same reality type as X.
hs=Hor(X0,1)
N0=RH(hs,val(X0)*flat(X0)/2)
def rat(f):return not sp.expand(f).has(I)

M0=A*P
signs=[]
for i in range(18):
 row=list(M0[i,:])+[N0[i]]
 if all(rat(f) for f in row):signs.append(1)
 elif all(rat(I*f) for f in row):signs.append(I)
 else:raise ValueError(row)
S0=sp.diag(*signs)
M0=S0*M0
SS=sp.Matrix.vstack(*[z.T for z in M0.T.nullspace()])
pivs=list(M0[:,:8].T.rref()[1])
LL=M0[pivs,:8].inv()
def solve(N,free):
 return simpl(P*mat.vstack(LL*(S0*N)[pivs,:],mat([free]))).reshape(3,3)
X1=solve(N0,y)
c=[Cn(X0,i) for i in (0,1)]
d1=[simpl(h-act(c[i],hs+[X1])) for i,h in enumerate(Hor(X1,2))]
E1=list((SS*S0*RH(d1,val(X0)*flat(X1))).applyfunc(sp.expand))

assert all(not f.has(I) for f in E1)


# Verify the small ideals, including the non-reduced relations.
import input as src
b0,b1,bn=b
an=a[2]
assert sp.expand(A0[1]+(2*C1-G1)*(-C1+2*G1+b0))==0
assert sub=={a[0]:-2*C1+2*G1+2*b0,
   a[1]:-C1*e+G1*e+b0*e+2*C3+2*b1,
   G3:sp.expand((C1-G1-b0)*e/2+2*b0*s),
   D4:sp.expand(C1*C3-2*C3*G1-4*C3*b0+b0*(C1-G1-b0)*e-b0*b1-e**2/4)}
def check(F,chart,order,target):
    vs=[v for v in order if v not in chart]
    def gb(A):
        return sp.groebner(A,*vs,extension=I,order="lex").exprs
    assert gb([f.xreplace(chart) for f in F])==gb(target),chart
    print("Chart",chart,"verified",target)
regular=[f.xreplace(change).xreplace(sub) for f in EQ]+A0
# change uses d,t,k,g,h,p,l and the sub dict eliminates D4,G3,a0,a1
ord0=(an,bn,C3,b1,s,e,G1,b0)
check(regular,{C1:0,G1:0,b0:0},ord0,[an-2*bn+e-2*s,e*(bn+s),C3,b1])
check(regular,{C1:0,G1:0,b0:1},ord0,[an,bn,C3,b1,s,e])
check(regular,{C1:0,G1:1,b0:-2},ord0,[1])
check(regular,{C1:1,G1:2},ord0,[2*an-2*b0+e+2,4*bn-4*b0-e+4*s+4,
     4*C3+e,b1,b0*s,e*(e-4),b0*e,b0*(b0-1)])
check(regular,{C1:1,b0:1-2*G1},ord0,[G1**2+2*G1+2*an,G1**2+2*G1+2*bn-e,
     C3,b1,s,e**2,G1*e,G1**2*(G1+2)])
# The vertical quotient. The first variation in the spin is unknown.
j0,j1=sp.symbols("j0 j1")
hh=[w+sp.diag(0,0,r) for w,r in zip(d1,[j0,j1])]
Ej=list((SS*S0*RH(hh,val(X0)*flat(X1))).applyfunc(sp.expand))
assert all(not f.has(I) for f in Ej)
ab=[G1-2*C1,sub[D4]*(sub[G3]-2*C3)]
polar=A0+ab+[f.subs(y,0) for f in Ej]
ord1=(j0,j1,C3,b1,e,s,b0)
check(polar,{C1:0,G1:0,b0:0},ord1,[j0,j1,C3,b1*e,b1*s])
check(polar,{C1:0,G1:0,b0:1},ord1,[j0,j1,C3,b1,e,s])
check(polar,{C1:1,G1:2},ord1,[j0,j1,4*C3+e,b1,e*(e-4),b0*e,b0*s,b0*(b0-1)])
# Check that the discarded readings give the vertex for every w.
X2=solve(RH(d1,val(X0)*flat(X1)),0)
v0=(hs[0]-hs[1])/(2*I)
nv0=-(d1[0]-d1[1])/2
pt=list(X0)+[v0[1,2]]+list(-I*X1)[1:]+[nv0[1,2]]+[-list(X2)[j] for j in [3,4,6,7]]
m0=mat([1,-I,0])
vertex=list(m0*m0.T/2)+[0]*14
for b2,b3 in [(0,b1),(1,0)]:
    out=[sp.expand(f.xreplace(dict(zip(W+[y],[b2,0,0,0,0,b3,0,0])))) for f in pt]
    assert out==vertex
def at(f,point):
    return sp.expand(sum(sp.Rational(c)*sp.prod(point[i]**n for i,n in enumerate(m) if n) for m,c in f.items()))
# Check projectability and the two combinations giving the J restrictions.
assert all(not src.modtau(w) for w in src.comm(src.P,src.V))
assert src.V[17]==1 and src.V[18]==0
assert all(not src.diff(w,src.V) for w in src.V)
mu,mv=[src.modtau(src.comm(h,src.V)[18]) for h in src.H]
# m_v includes H_u(tau). Remove it before evaluating on X.
mv=src.modtau(mv-src.diff(src.tau,src.h0))
assert all(not f.diff(z) for f in (mu,mv) for z in src.coords[9:])
mu,mv=[at(f,list(xx)) for f in (mu,mv)]
assert sp.expand(mu+I*(2*C1-G1+D4*(2*C3-G3))/2)==0
assert sp.expand(mv+(2*C1-G1-D4*(2*C3-G3))/2)==0
# Verify the reconstructed states in the horizontal tables directly.
axis0=(0,0,0,e,s,0,0,y)
marks=[axis0,(1,1,2,0,0,0,0,0),(0,1,2,0,s,0,0,y),
       (0,1,2,4,s,0,-1,y),(1,1,0,0,0,0,0,0),(5,1,-2,0,0,0,0,0)]
for mark in marks:
    ass=dict(zip(W+[y],mark))
    S=[sp.expand(f.xreplace(ass)) for f in pt]
    phaseS=[at(f,S) for f in src.P]
    dirs=[[at(f,S) for f in h] for h in src.H]
    for i in range(2):
        rate=sub[a[i]].xreplace(ass)
        assert all(sp.expand(h+(-1)**i*I*o-rate*(1+(j>=9)+(j>=18))*z+
                   I*ass[b[i]]*p0)==0 for j,(h,o,z,p0) in enumerate(zip(*dirs,S,phaseS)))
print("Checked the vertical quotient, vertex, and all six horizontal representatives.")


# Optional stronger audit of EVERY horizontal singleton, without the pole dichotomy.
# Split weights only, since the full weighted orbit must solve the equations.
wts2=[1,1,1,2,2,3,3,4]
assert W==[b0,C1,G1,e,s,b1,C3]
rows=list(A0)
for F in E1:
    parts={}
    for ex,cc in sp.Poly(F,*W,y).terms():
        dg=sum(k*w for k,w in zip(ex,wts2))
        parts[dg]=parts.get(dg,0)+cc*sp.prod(z**k for z,k in zip(W+[y],ex))
    rows.extend(parts.values())
ord2=[C3,b1,y,s,e,b0,G1]
def hcheck(repl,ideal):
    v=[z for z in ord2 if z not in repl]
    def gb(F):return sp.groebner(F,*v,domain=sp.QQ).exprs
    assert gb([f.xreplace(repl) for f in rows])==gb(ideal)
hcheck({C1:0,G1:0,b0:0},[C3,b1*y,b1*s,b1*e])
hcheck({C1:0,G1:0,b0:1},[C3,b1,y,s,e])
hcheck({C1:0,G1:1,b0:-2},[1])
hcheck({C1:1,G1:2},[4*C3+e,b1,b0*y,b0*s,e*(e-4),b0*e,b0*(b0-1)])
alt={C1:1,b0:1-2*G1}
gb=sp.groebner([f.xreplace(alt) for f in rows],C3,b1,y,s,e,G1,domain=sp.QQ)
assert gb.reduce(G1**3*(G1+2)*(2*G1-1)**2)[1]==0
for g0 in (0,-2,sp.S.Half):
    ch={C1:1,b0:1-2*g0,G1:g0}
    hcheck(ch,[C3,b1,y,s,e**2] if g0==0 else [C3,b1,y,s,e] if g0==-2
           else [2*C3-e,b1,-40*e+512*y+25,-8*e+32*s+5,e*(8*e-5)])
for ee,expected in [(sp.S.Zero,-sp.Rational(225,512)),(sp.Rational(5,8),-sp.Rational(135,128))]:
    ch={C1:1,b0:0,G1:sp.S.Half,b1:0,e:ee,s:(8*ee-5)/32,y:(40*ee-25)/512,C3:ee/2}
    S=[sp.expand(f.xreplace(ch)) for f in pt]
    assert sp.expand(at(src.h0[18],S)+I*at(src.h1[18],S)-3*sub[a[0]].xreplace(ch)*S[18])==expected
print("All horizontal charts audited, including both failed candidates.")

