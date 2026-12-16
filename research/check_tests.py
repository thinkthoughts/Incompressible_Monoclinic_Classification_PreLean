"""Exact algebra in the forty-four-law theorem. Run with normal Python assertions."""
import sympy as s
from pathlib import Path
from itertools import combinations
import csv,sys
if not __debug__:raise SystemExit('Enable assertions')
V=s.Matrix
def zero(expr):
 for x in (list(expr) if isinstance(expr,s.MatrixBase) else [expr]):
  assert s.cancel(x)==0,x
j=(1,2,4,5,6,7,8,9)
eye=s.eye(8)
Y={k:eye.row(i) for i,k in enumerate(j)}
H=Y[4]-Y[6];K=Y[8];U=Y[4]+Y[6];L=Y[1]+Y[5]
def Z(t):return Y[1]+t*U+t*(t-1)//2*Y[9]
D=[H,K,H+K,H-K,Z(0),Z(0)+H,Z(0)-H,Z(0)+K,Z(0)-K,Z(0)+H+K]
for t in (1,2):D.extend([Z(t),Z(t)+H,Z(t)+K])
D.extend([L,L+H])
rows=[(1,*Y[k]) for k in j[:-1]]+[(p,*d) for d in D for p in (2,3)]+[(2,*Z(3))]
assert len(set(rows))==len(rows)==44
assert V.vstack(H,K,Z(0),Z(1),Z(2)).rank()==5
zero(Z(1)-Z(0)-U);zero(Z(2)-2*Z(1)+Z(0)-Y[9])
assert all(V.vstack(x,y).rank()==2 for x,y in combinations(D[:4],2))
for i,(p,*d) in enumerate(rows):
 for r,*e in rows[:i]:
  if p==r:assert V([d,e]).rank()==2
target=Path(__file__).with_name('laws44.tsv')
data=[['degree',*['y'+str(k) for k in j]]]+[[str(v) for v in row] for row in rows]
if '--write' in sys.argv:
 with target.open('w') as f:csv.writer(f,delimiter='\t',lineterminator='\n').writerows(data)
with target.open() as f:assert list(csv.reader(f,delimiter='\t'))==data
print('44 distinct laws. Rows specify (d dot y)^degree / degree factorial.')
c=s.symbols('c')
for a,b in [(0,0),(1,0),(0,1),(-1,0),(0,-1),(1,1)]:
 assert Z(0)+a*H+b*K in D
binary=V([[x**3,x*x*y,x*y*y,y**3] for x,y in [(1,0),(0,1),(1,1),(1,-1)]])
quad=V([[1,x,y,x*x,y*y,x*y] for x,y in [(0,0),(1,0),(0,1),(-1,0),(0,-1),(1,1)]])
mins=[V([[1,n,n*(n-1)//2] for n in ns]).det() for ns in combinations(range(4),3)]
assert binary.det() and quad.det() and all(mins)
print('Interpolation determinants',binary.det(),quad.det(),mins)
a,b,e,q,h,k,c1,c2=s.symbols('a b e q h k c1 c2')
A=V([[a,b],[0,e]])
X=A[:,0];Y2=A[:,1]
S=2*(X*X.T-Y2*Y2.T);R=q*(X*Y2.T+Y2*X.T);W=2*(X*X.T+Y2*Y2.T)
zero((h*S+k*R).det()+A.det()**2*(4*h*h+q*q*k*k))
basis=V([[m[0,0],m[0,1],m[1,1]] for m in (S,R,W)])
assert basis.det()!=0
print('Plane basis determinant',s.factor(basis.det()))
n=V([0,0,1]);u=V(s.symbols('u:3'));G=s.Matrix(3,3,s.symbols('g:9'))
E=s.zeros(3);E[:2,:2]=h*S+k*R
aa=h*c1+k*c2
g=u+c*aa*n
jet=g.cross((G+c*E)*g)
zero(jet.applyfunc(lambda x:x.expand().coeff(c,2))-aa*n.cross(aa*G*n+E*u))
zero(jet.applyfunc(lambda x:x.expand().coeff(c,3)))
print('Mixed shift at arbitrary gradients including single zero coefficient')
mu=s.symbols('mu',nonzero=True);z=V(s.symbols('z:2'));d,r,t=s.symbols('d r t')
M=V([[d,r],[r,t]])
B=(M+z*z.T/mu).row_join(z).col_join(z.T.row_join(V([[mu]])))
zero(B.det()-mu*M.det());zero(B.inv()[:2,:2]-M.inv())
zero(mu*(s.trace(B)-s.trace(M)-mu)-z.dot(z))
a1=V([a,0,0])
T5=2*(a1*(B*a1).T+(B*a1)*a1.T)
zero(((2*B+T5)*n)[:2,0]-2*(s.eye(2)+X*X.T)*z)
zero(a1.dot(B*a1)-X.dot(M*X)-X.dot(z)**2/mu)
zero((s.eye(2)+X*X.T).det()-1-X.dot(X))
print('Schur complement, trace, mixed column and last reading checked')
# Virtual spatial gradient gives delta B=G B + B G^T and delta a_i=G a_i.
p=s.eye(3)+c*G;P=p*B*p.T
x,y=p*a1,p*V([b,e,0]);A2=V([b,e,0])
terms=[s.trace(P),x.dot(x),x.dot(P*x),y.dot(y),y.dot(P*y),q*x.dot(y),q*q]
def sym(x,y):return x*y.T+y*x.T
channels=[2*B,2*a1*a1.T,T5,2*A2*A2.T,2*sym(A2,B*A2),q*sym(a1,A2),s.zeros(3)]
for law,T in zip(terms,channels):
 zero(law.diff(c).subs(c,0)-s.trace(T.T*G))
# For the reciprocal trace use delta B^{-1}=-B^{-1} G-G^T B^{-1}.
Q=V([[d,r,a],[r,t,b],[a,b,e]])
zero(s.trace(-Q*G-G.T*Q)-s.trace((-2*Q).T*G))
print('Eight virtual-work identities passed. No formal proof claimed.')

