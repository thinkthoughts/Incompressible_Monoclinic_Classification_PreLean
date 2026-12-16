"""Exact spot checks for the expository examples in Edition 05.
These are independent of the theorem verification drivers. No plotting is required.
"""
import sympy as s
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parents[1]/'paper'
main=(root/'sections/07_algebra.tex').read_text()
Q,I=s.Rational,s.I
def same(a,b): assert s.simplify(a-b)==0,(a,b)
# Constant polar angle, orthonormal cylindrical components of div(d tensor d).
r,theta=s.symbols('r theta',positive=True)
for angle,length2 in [(0,1),(s.pi/3,1),(s.pi/6,3)]:
 a,c=s.cos(angle),s.sin(angle)
 pressure=length2*(s.cos(2*angle)*s.log(r)+s.sin(2*angle)*theta)
 same(pressure.diff(r),length2*(a*a-c*c)/r)
 same(pressure.diff(theta)/r,2*length2*a*c/r)
print('Polar dyads including length squared three on the sum: both force components.')
# The derivative of n at the origin is the given transverse linear map.
a,k=s.symbols('a k',real=True)
A=s.Matrix([[a,-k],[k,-a]])
same(A[1,0]-A[0,1],2*k)
same((A[0,0]-A[1,1])**2+(A[0,1]+A[1,0])**2,4*a*a)
p,q=s.symbols('x2 x5')
D=p/I+q
same(-I*(q*D.diff(p)-p*D.diff(q)),-D)
print('Origin twist and shear. Weight one after applying 2E+Z to the indicated first reading.')
def marked(M):return s.simplify(-M[0,1]-M[1,0]+I*(M[0,0]-M[1,1]))
b=s.Matrix([1,0,I]);X=b*b.T
assert X**2==s.zeros(3) and X.rank()==1
same(marked(X),I)
def normalized(l):
 return s.Matrix([[Q(9,8),-3*I/8,3*I*l],[-3*I/8,-Q(1,8),l],[3*I*l,l,-1]])
l=1/s.sqrt(8)
for m in [-l,l]:
 R=s.Matrix([[3*m,I*m,0],[-I*m,3*m,0],[0,0,1]])
 assert R*R.T==s.eye(3) and R.det()==1
 assert R*X*R.T==normalized(m)
 same(marked(normalized(m)),2*I)
T=s.diag(-1,-1,1)
assert T*normalized(l)*T.T==normalized(-l)
print('Ordinary mark: square zero, rank one, two complex orthogonal changes and the pair half-turn.')
x,y=s.symbols('xi eta')
F=s.Matrix([2*x*(y-x-Q(3,2)),(1+2*y)*(2*y-2*x)])
J=F.jacobian([x,y]).subs({x:0,y:0})
assert J==s.Matrix([[-3,0],[-2,2]])
v=s.Matrix([5,2]);assert J*v==-3*v
same((F[1]-Q(2,5)*F[0]).subs(y,Q(2,5)*x),-Q(12,25)*x**2)
assert r'-\tfrac{12}{25}\xi^2' in (root/'figures/tangents.tex').read_text()
same(6*y+4+2*y**2,2*(y+1)*(y+2))
print('Ratio tangent and its quadratic defect. Intersections of the conditional line with the projected stationary locus.')
m=s.symbols('m')
k=1/(1-m**4)
b=m*(1-m*m)*k/2
X=-4*m*m*k
same(X/b**2,-16*(1+m*m)/(1-m*m))
assert 'x/b^2=-16(1+m^2)/(1-m^2)' in main
for entry,order,c in [(X,2,-16),(-m**2*k/2,2,-2),(m**3*k,3,8),(-2*m**4*k,4,-32)]:
 same(s.limit(entry/b**order,m,0),c)
same(s.diff(1/x,x)*2*x**2,-2)
same((-x*y/2).subs(y,-16*x**2),8*x**3)
print('Finite C projection, four weighted limits, reciprocal translation and cubic slot.')
print('Scope: checks of specified formulas only. No existence, incidence or dimension conclusion.')


# The repeated stretch specimen, varying angle, and mixed invariant.
X,Y,Z=s.symbols('X Y Z',real=True)
lam=s.symbols('lam',positive=True)
bet,k=s.symbols('bet k', real=True)
n1=s.Matrix([s.cos(k*Z),s.sin(k*Z),0])
n2=s.Matrix([s.cos(k*Z+bet),s.sin(k*Z+bet),0])
M=s.diag(lam,lam,lam**-2)
same(M.det(),1)
same((M*n1).dot(M*n2),lam**2*s.cos(bet))
def div(T):
 return s.Matrix([sum(s.diff(T[i,j],u) for j,u in enumerate([X,Y,Z])) for i in range(3)])
a1,a2=M*n1,M*n2
for u,v in [(a1,a1),(a2,a2),(a1,a2)]:
 assert div(u*v.T+v*u.T)==s.zeros(3,1)
xx=s.Matrix(s.symbols('v:3'));yy=s.Matrix(s.symbols('m:3'))
D=s.Matrix(3,3,s.symbols('d:9'));D=D+D.T
q=xx.dot(yy)
S=(xx*yy.T+yy*xx.T)
same(q*xx.dot(D*yy),q*(S.T*D).trace()/2)
U=s.Matrix([s.cos(Y),s.sin(Y),0])
T=2*U*U.T
W=s.cos(X)**2
for elem in div(W*T)-W*div(T)-T*s.Matrix([W.diff(u) for u in [X,Y,Z]]):same(elem,0)
print('Repeated transverse stretch, symmetric mixed derivative and product rule for a changing angle.')
same(sum(s.binomial(7+i,i) for i in [1,2,3]),164)
same(sum(s.binomial(1+i,i) for i in [1,2,3]),9)
assert 1009 in s.primerange(1000,1011) and (469**2+1)%1009==0
assert sum([1,6,14,15,11,1,0])==48
print('Monomial counts, Gaussian prime specialization and post-cut length sum. No local dimension inference tested.')
