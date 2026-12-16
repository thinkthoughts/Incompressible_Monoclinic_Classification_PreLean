"""Local checks for Part IV. Run with assertions. These do not test classification."""
import sympy as s
import math
if not __debug__:raise RuntimeError("Run with assertions.")
M=s.Matrix
u,v,n=[s.eye(3)[:,k] for k in range(3)]
q,t=s.symbols('q s_q',real=True,nonzero=True)
N=q*u+t*v
def D(a):return a*a.T
def S(a,b):return a*b.T+b*a.T
def col(T):return M([T[0,0],T[1,1],T[0,1]])
# Obtain the channel stresses by differentiating the readings at C=1.
h=s.symbols('h')
y=s.symbols('y:6')
H=M([[y[0],y[3],y[4]],[y[3],y[1],y[5]],[y[4],y[5],y[2]]])
C=s.eye(3)+h*H
def test(z,T):assert s.expand(2*z.diff(h).subs(h,0)-s.trace(T*H))==0
T4,T6,T8=2*D(u),2*D(N),q*S(u,N)
a,b,c=u.dot(C*u),N.dot(C*N),q*u.dot(C*N)
for z,T in [(a,T4),(b,T6),(c,T8),(u.dot(C**2*u),2*T4),(N.dot(C**2*N),2*T6),(q**2,s.zeros(3)),(a/2,D(u)),(b/2,D(N)),((a+b)/2+c/q,D(u+N))]:
 test(z,T)
R=M.hstack(*map(col,[T4,T6,T8]))
assert R==M([[2,2*q**2,2*q**2],[0,2*t*t,0],[0,2*q*t,q*t]])
assert s.factor(R.det())==4*q*t**3
assert s.simplify(R*R.inv())==s.eye(3)
for T in [T4,T6,T8,D(u),D(v),S(u,v)]:
 assert T*n==s.zeros(3,1)
g,d=s.symbols('g d')
assert (g*n).cross(d*n)==s.zeros(3,1)
print('Channel derivatives at I, all three laws and Gram determinant 4 q s_q^3. Normal multiplication and parallel cross term.')
A,B,C,Dd,E,F,G,H,I=s.symbols('A B C D E F G H I',real=True)
W=[M([[0,-a,-b],[a,0,-c],[b,c,0]]) for a,b,c in zip((A,B,C),(Dd,E,F),(G,H,I))]
def force(T):return sum(((W[i]*T+T*W[i].T)[:,i] for i in range(3)),s.zeros(3,1))
V=[u,v,n]
def curl(w):return sum((e.cross(W[i]*w) for i,e in enumerate(V)),s.zeros(3,1))
for w in V:
 turn=sum((w[i]*W[i]*w for i in range(3)),s.zeros(3,1))
 assert turn==curl(w).cross(w)
 assert force(D(w))==turn+sum(e.dot(W[i]*w) for i,e in enumerate(V))*w
L=M.hstack(*(w*n for w in W[:2]))[:2,:]
tau=n.dot(curl(n))
assert tau==E-G==-n.dot(W[0]*v-W[1]*u)
assert L-L.T==tau*M([[0,-1],[1,0]])
an=W[2]*n
assert an==-F*u-I*v
assert force(D(u)+D(v))==-L.trace()*n-an
f,k=force(D(u)-D(v)),force(S(u,v))
assert f[:2,:]==M([2*B+F,2*A-I])
assert k[:2,:]==n.cross(f)[:2,:]
assert f[2]==L[1,1]-L[0,0] and k[2]==-L[0,1]-L[1,0]
shear=(L+L.T-s.eye(2)*L.trace())/2
assert s.simplify(4*shear**2-(f[2]**2+k[2]**2)*s.eye(2))==s.zeros(2)
m=u+s.I*v
J,K=2*B+F+s.I*(-2*A+I),Dd-H+s.I*(E+G)
z=s.symbols('phasefactor')
assert s.expand(force(D(z*m))-(z*J)*(z*m)-z*z*K*n)==s.zeros(3,1)
print('All nine free connection entries. Trace, height, quarter turn, twist, bracket, acceleration, shear norm and both phase weights.')
x,y,z,c,w=s.symbols('x y z c omega', real=True)
def dc(V):
 a=V.jacobian([x,y,z])
 return M([a[2,1]-a[1,2],a[0,2]-a[2,0],a[1,0]-a[0,1]])
a=M([0,-c*x,1]);a=a/s.sqrt(a.dot(a))
assert s.simplify(a.dot(dc(a))+c/(1+c**2*x**2))==0
for ang in [w*z,w*z+s.pi/2]:
 a=M([s.cos(ang),s.sin(ang),0])
 assert s.trigsimp(a.dot(dc(a))+w)==0
r=s.symbols('r',positive=True)
# Divergence in polar coordinates, constant entries in the rotating plane.
def polar(a,b):return M([(a*a-b*b)/r,2*a*b/r])
for j,mult in [(0,1),(2,1),(1,3)]:
 beta=j*s.pi/6
 a,b=[s.sqrt(mult)*f(beta) for f in (s.cos,s.sin)]
 if j==1:assert M([a,b])==M([1+s.cos(s.pi/3),s.sin(s.pi/3)])
 p=mult*(s.cos(2*beta)*s.log(r)+s.sin(2*beta)*w)
 assert polar(a,b)==M([s.diff(p,r),s.diff(p,w)/r])
assert polar(1,1)-polar(1,0)-polar(0,1)==M([0,2/r])
print('Lifted circuit and horizontal turns. Exact pressure gradients for all marked inclinations and the full diagonal.')
# Moving centre, outward normal n=(sin(phi),cos(phi)).
p=s.symbols('phi',real=True)
N=M([s.sin(p),s.cos(p)])
V=M([c,0]);dp=-c*s.cos(p)/r
X=V*(r-s.Rational(27,10))+r*N
speed=1+V.dot(N)
assert s.trigsimp(X.diff(r)+dp*X.diff(p)-speed*N)==s.zeros(2,1)
assert s.trigsimp(N.diff(p)*dp+(V-V.dot(N)*N)/r)==s.zeros(2,1)
for c0 in (.62,0.):
 for i in [-24,-12,0,12,24]:
  def point(t):
   angle=2*math.atan(math.tan(math.radians(45+i/2))*(2.7/t)**c0)-math.pi/2
   return complex(c0*(t-2.7)+t*math.sin(angle),t*math.cos(angle)),complex(math.sin(angle),math.cos(angle))
  for j in range(53):
   t0=1.6+2.2*j/52
   ds=(point(t0+1e-5)[0]-point(t0-1e-5)[0])/2e-5
   assert abs(ds/abs(ds)-point(t0)[1])<2e-9
print('Sphere normal ODE and acceleration. All 530 sampled tangents agree with the outward normals.')
print('Scope limited to the displayed local formulas and underlying figure models.')

