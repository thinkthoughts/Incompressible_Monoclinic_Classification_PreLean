"""Exact checks of selected local formulas in Part V. No geometric classification is inferred."""
import sympy as s
if not __debug__:raise SystemExit('Enable assertions')
def zero(f):
 for x in f if isinstance(f,s.MatrixBase) else [f]:
  assert s.simplify(s.trigsimp(x))==0,x
J=s.Matrix([[0,-1],[1,0]])
x,y,t=s.symbols('x y t',real=True)
T=s.symbols('T',real=True)
e=s.Matrix([s.cos(T),s.sin(T)])
f=J*e
U=s.Matrix([[1,-1],[1,1]])/s.sqrt(2)
zero(U.T*U-s.eye(2))
zero((U.T*s.diag(1,0)*U)[0,1]+s.Rational(1,2))
R,r=s.symbols('R r',positive=True)
p=R+r*s.cos(T)
X=s.Matrix([p*s.cos(x),p*s.sin(x),r*s.sin(T)])
D=s.Matrix.hstack(X.diff(x),X.diff(T)*p/r)
zero(D.T*D-s.eye(2)*p**2)
zero(X.diff(x,T).dot(X.diff(x).cross(X.diff(T))))
k=s.symbols('k',positive=True)
E=s.exp(k*x)*s.Matrix([s.cos(k*y),s.sin(k*y)])
dE=E.jacobian([x,y])
zero(dE.T*dE-s.eye(2)*k**2*s.exp(2*k*x))
print('Cylinder rotation and normal component, principal torus metric and exponential chart agree.')
theta=s.Function('theta',real=True)(x,y)
def grad(g):return s.Matrix([g.diff(x),g.diff(y)])
h=s.Function('h',real=True)(x,y)
Z=s.exp((h-s.I*theta)/2)
V=e.subs(T,theta)+J*grad(theta)
zero(((Z.diff(x)+s.I*Z.diff(y))/2-s.conjugate(Z)/4).subs({h.diff(x):V[0],h.diff(y):V[1]}).rewrite(s.exp))
zero(V[1].diff(x)-V[0].diff(y)-theta.diff(x,2)-theta.diff(y,2)-e.subs(T,theta).dot(grad(theta)))
beta=s.symbols('beta',real=True,nonzero=True)
center=s.Matrix([x,y])-e/beta
for field,ang,db in [(e,0,-beta**2),(f,beta,0)]:
 zero(center.jacobian([x,y])*field+center.diff(T)*ang+center.diff(beta)*db)
print('Real-linear equation, planar curl sign and both derivatives of the pressure centre agree.')
# Conformal leaf metric and covariant Codazzi differences
rho,v,w,a,b=[s.Function(q,real=True)(x,y)for q in ('rho','v','w','a','b')]
lam2=rho*v
g=s.eye(2)*lam2
B=w*s.eye(2)/2+v*s.Matrix([[a,b],[b,-a]])
II=g*B
zero(B.det()-w**2/4+v**2*(a*a+b*b))
z=[x,y]
def Gamma(l,i,j):return (g[l,j].diff(z[i])+g[l,i].diff(z[j])-g[i,j].diff(z[l]))/(2*lam2)
def nabla(i,j,k):return II[j,k].diff(z[i])-sum(Gamma(l,i,j)*II[l,k]+Gamma(l,i,k)*II[j,l] for l in range(2))
C=[nabla(0,1,k)-nabla(1,0,k) for k in range(2)]
dz=lambda q:(q.diff(x)-s.I*q.diff(y))/2
M=-2*rho*(a+s.I*b)
zero((C[1]-s.I*C[0])/lam2-((w.diff(x)+s.I*w.diff(y))/2+(2*M*dz(v)+dz(M)*v)/rho))
# Moving grid and volume density
u=s.Function('u')(t)
grid=s.Matrix([x+u,y,t])
zero(grid.diff(t)-u.diff(t)*grid.diff(x)-s.Matrix([0,0,1]))
print('Gauss determinant and complex Codazzi from the covariant form, plus the moving-grid drift sign, agree.')
A,C0=s.symbols('A C',positive=True)
for sign in [-1,1]:
 density=C0*s.exp(sign*r)/r
 lapse_inv=A/r
 # b=i k sign z exp(-sign r)/C, hence |b_bar z|=k r exp(-sign r)/(2C).
 factor=s.log(density*lapse_inv)
 G=-(factor.diff(r,2)+factor.diff(r)/r)/(2*density*lapse_inv)
 zero(-G/(lapse_inv*r*s.exp(-sign*r)/(2*C0))**2-2*sign*C0*r*s.exp(sign*r)/A**3)
print('Radial Gauss requirement for both signs checked with positive amplitude and reciprocal lapse.')
# Cylindrical components, in the rotating orthonormal basis
c=s.symbols('c',real=True)
length=s.sqrt(r*r+c*c)
N=s.Matrix([0,r,c])/length
m=s.Matrix([1,s.I*c/length,-s.I*r/length])
def derivative(A,B):
 return A[0]*B.diff(r)+A[1]/r*(B.diff(T)+s.Matrix([-B[1],B[0],0]))+A[2]*B.diff(t)
def div(A):return (r*A[0]).diff(r)/r+A[1].diff(T)/r+A[2].diff(t)
def curl(A):return s.Matrix([A[2].diff(T)/r-A[1].diff(t),A[0].diff(t)-A[2].diff(r),((r*A[1]).diff(r)-A[0].diff(T))/r])
def walk(A,q):return A.dot(s.Matrix([q.diff(r),q.diff(T)/r,q.diff(t)]))
zero(derivative(N,N)+div(N)*N+s.Matrix([r,0,0])/length**2)
zero(N.dot(curl(N))-2*c/length**2)
a0,k0=r/length**2,c*c/(r*length**2)
zero(derivative(m,m)+div(m)*m-(a0+2*k0)*m)
F=s.Function('F')(r,T,t)
curlF=curl(F*m)
zero(curlF[0]+s.I*walk(N,F))
zero(curlF.dot(N)-s.I*(walk(m,F)+k0*F))
zero(curlF.dot(m))
print('Screw normal force, signed twist, dyadic divergence and both scalar closedness equations agree.')

