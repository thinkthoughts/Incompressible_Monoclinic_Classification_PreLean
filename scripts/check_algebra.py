"""Exact local checks for the explanations and drawings in Part VI. Run without -O."""
from pathlib import Path
import sympy as s
from itertools import combinations
if not __debug__:raise SystemExit('Enable assertions.')
M=s.Matrix
col=lambda a:M(list(a))
pairs=list(combinations(range(3),2))
x=col(s.symbols('x:9')); X=x.reshape(3,3)
base=s.eye(3)
F=[M(z) for z in [(x[5]-x[7],x[2],-x[1]),(-x[5],x[6]-x[2],x[3]),(x[6]-2*x[2],2*x[5]-x[7],x[0]-x[4])]]
def bracket(i,j):
 return X.row(i).T.cross(base[:,j])-X.row(j).T.cross(base[:,i])
def checked(t):assert all(s.expand(v)==0 for v in t)
def solve(A,b,free):
 # Add selector rows for the actual measured entries. Keep first independent rows.
 n=A.cols
 left=A.T.rref()[1]
 assert len(left)==n-len(free)
 L=A[list(left),:].col_join(s.eye(n)[free,:])
 W=L.inv()
 return W[:,:len(left)]*b[list(left),:],W[:,len(left):]
d=M(3,9,s.symbols('d:27')); equations=[]
for i,j in pairs:
 c=bracket(i,j)
 equations.extend(d[i,3*j:3*j+3].T-d[j,3*i:3*i+3].T+X.row(i).T.cross(X.row(j).T)-X.T*c)
 for f in F:
  a=f.jacobian(x)
  equations.append(a.row(j).dot(d.row(i))-a.row(i).dot(d.row(j))-f.dot(c))
A,b=s.linear_eq_to_matrix(equations,list(d))
D,B=solve(A,b,[14]+list(range(19,27)))
checked(A*B);checked(A*D-b)
def comm(B):
 n=B.cols;m=B.rows//3;dx=M(3,n,s.symbols('p:'+str(3*n)))
 blocks=[B[m*i:m*i+m,:] for i in range(3)]
 return col(k for i,j in pairs for k in blocks[j]*dx.row(i).T-blocks[i]*dx.row(j).T).jacobian(col(dx))
C=comm(B)
q=col(s.symbols('q:9')); U=(D+B*q).reshape(3,9)
J=[U.row(i).T.jacobian(x) for i in range(3)]
rhs=col(e for i,j in pairs for e in U.T*bracket(i,j)-J[j]*U.row(i).T+J[i]*U.row(j).T)
G,R=solve(C,rhs,[18+k for k in (0,3,4,6,7,8)])
checked(C*R)
T=comm(R)
_,ker=solve(T,s.zeros(T.rows,1),[17])
assert ker==s.eye(18)[:,17] and [m.rank() for m in [A,C,T]]==[18,21,17]
der=G.jacobian(q)
coef=der[9:18,:]*R[:9,:]-der[:9,:]*R[9:18,:]-sum((bracket(0,1)[k]*R[9*k:9*k+9,:] for k in range(3)),s.zeros(9,6))
assert s.expand(coef[8,5])==-x[0]-x[4]
print('F.1 from the three forces. Ranks 18, 21, 17. Prescribed selectors, final free slot and coefficient -x0-x4 checked.')
I=s.I
H=M([[0,-1,0],[1,0,0],[0,0,0]])
P=X*H-H*X
def K(X,eps=1):return -X[0,1]-X[1,0]+eps*I*(X[0,0]-X[1,1])
def first(X):return X[0,2]/I+X[1,2]
def t(X):return X[0,0]+X[1,1]
checked([K(P,j)+2*j*I*K(X,j) for j in [1,-1]]+[first(P)+I*first(X),t(P)])
V=col([1,0,I]);X0=V*V.T
assert X0**2==s.zeros(3) and X0.rank()==1 and K(X0)==I
sub=dict(zip(x,X0))
for i,j in pairs:checked(bracket(i,j).subs(sub)+base[:,i].cross(base[:,j]).dot(V)*V)
assert M.hstack(X0[0,:2].T,(X0*H-H*X0)[0,:2].T).det()==-1
a=s.Symbol('a',positive=True)
for sig in [1,-1]:
 b=col([sig*(a+1/a)/2,-sig*I*(a-1/a)/2,I]);Xb=b*b.T
 checked([b.dot(b),K(Xb)-I*a*a,t(Xb)-1,Xb[1,2].subs(a,s.sqrt(2))-sig/s.sqrt(8)])
assert s.isprime(1009) and (469**2+1)%1009==0
logs=Path(__file__).resolve().parents[1]/'docs/replays'
assert 'cuts 1: 1 6 14 15 11 1 0' in (logs/'H.txt').read_text() and sum([1,6,14,15,11,1,0])==48
print('Weights, central bracket, null orbit, both signs, transverse minor, specialization and cut sequence. The dimension transfer uses the local algebra argument in Appendix H.')
a,r,Y,l,b=s.symbols('a r Y l b')
V=M([2*(a-1)*(r-a-1),2*r*(1-2*a+2*r)])
at={a:1,r:s.Rational(1,2)}
checked(V.subs(at));checked((V.jacobian([a,r]).subs(at)+3*s.eye(2))*M([5,2]))
assert s.cancel(-b/(2*b-a)+a/(2*(2*b-a)))==-s.Rational(1,2)
assert s.expand(6*Y+4+2*Y**2-2*(Y+1)*(Y+2))==0
u,v,y,e=s.symbols('u v y e')
model=v-(y+y**2)*u-u**2
assert s.cancel(model.subs({v:e*v,u:e*u})/e).subs(e,0).expand()==(v-(y+y**2)*u).expand()
assert s.cancel(model.subs({v:e**3*v,u:e**2*u,y:e*y})/e**3).subs(e,0)==v-y*u
print('Ratio slope 2/5, signed length example, conditional crossings, and the two initial equations.')
m,M0=s.symbols('m M')
br=M0/(2*(1+e**2*M0**2));xr=-4*M0**2/(1-e**4*M0**4);root=(1-e**2*M0**2)/(1+e**2*M0**2)
assert s.cancel(1-16*e**2*br**2-root**2)==0 and root.subs(M0,0)==1
assert s.cancel(xr*root+16*br**2)==0
chi=-16*b**2/s.sqrt(1-16*e**2*b**2)
assert [s.diff(chi,b,j).subs(b,0) for j in range(3)]==[0,0,-32]
assert (-b*chi/2).subs(e,0)==8*b**3
z=s.Symbol('z');assert s.expand(2*(b*b-z).subs(z,-2*b*b+3*b*b))==0
log=(logs/'U.txt').read_text()
for k in ['C determinant 3317760','Separation determinant 32/3']:assert k in log
print('Exact rescaled trace and its shared tangent, stationary locus and interpolated u slot. Two determinant values agree with the U replay.')
print('Scope is local algebra and selected data. These checks do not establish global incidence, purity, valuation arguments or the classification.')

