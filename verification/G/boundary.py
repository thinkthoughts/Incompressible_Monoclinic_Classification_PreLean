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

def stats(I,W):
 G=sp.groebner(I,*W,order='grevlex')
 T=[set(i for i,n in enumerate(f.LM(order=G.order).exponents) if n>0) for f in G.polys]
 good=[]
 for i in range(len(W),-1,-1):
    for m in combinations(range(len(W)),i):
        if not any(t<=set(m) for t in T):
            good.append([W[j] for j in m])
    if good:break
 print('Dimension and basis size',i,len(G.polys))
 assert i<=3
 return G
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

# Use homogeneous parts, since every equation holds at every point of the same weighted orbit.
w2=[wts[V.index(i)] for i in W]+[4]
extra=[]
for F in E1:
    parts={}
    for ex,cc in sp.Poly(F,*W,y).terms():
        deg=sum(k*w for k,w in zip(ex,w2))
        parts[deg]=parts.get(deg,0)+cc*sp.prod(z**k for z,k in zip(W+[y],ex))
    extra.extend([sp.factor(cc) for cc in parts.values()])
print("Free coordinates",W+[y],"weights",w2,"extra equations",len(extra))
GG=stats(A0+extra,W+[y])
