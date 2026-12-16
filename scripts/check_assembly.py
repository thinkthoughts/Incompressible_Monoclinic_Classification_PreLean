"""Local differential and sign checks for §37. Run with assertions enabled."""
import sympy as S
if not __debug__:raise SystemExit("Keep Python assertions enabled.")
x,y,z=S.symbols('x y z', real=True)
r=S.sqrt(x**2+y**2)
er=S.Matrix([x/r,y/r,0])
et=S.Matrix([-y/r,x/r,0])
ez=S.Matrix([0,0,1])
X=(x,y,z)
def equal(a,b):
 for f in a-b:assert S.simplify(f)==0, f
def div(T):
 return S.Matrix([sum(T[i,j].diff(X[j]) for j in range(3)) for i in range(3)])
def curl(F):
 return S.Matrix([F[(i+2)%3].diff(X[(i+1)%3])-F[(i+1)%3].diff(X[(i+2)%3]) for i in range(3)])
# At identity the elastic derivatives of the fixed product law multiply T4 and T9.
y4,y9=S.symbols('y4 y9')
W=y9*y4
q=S.Function('q')(z)
T=(W.diff(y4)*2*er*er.T+W.diff(y9)*S.zeros(3)).subs({y9:q**2,y4:1})
force=div(T)
equal(force,2*q**2*er/r)
equal(curl(force),4*q*q.diff(z)*et/r)
equal(S.Matrix([q.diff(a)for a in X]),q.diff(z)*ez)
print('Polar product law at identity, r>0. Cartesian divergence 2 q^2 e_r/r, curl 4 q q_prime e_theta/r, and normal opening gradient.')
equal(div(2*q**2*S.diag(1,0,0)), S.zeros(3,1))
qr=S.Function('q')(r)
equal(div(2*qr**2*et*et.T),-2*qr**2*er/r)
a,t,b=S.symbols('r0 t b',positive=True)
pr=-2*S.Integral(S.Function('q')(t)**2/t,(t,a,b))
assert S.simplify(pr.diff(b).subs(b,r)+2*qr**2/r)==0
print('For the same fixed law, zero plane force and radial shell force equal to the pressure gradient.')
# Rotate the polar pair by a fixed angle. Compare the trace-free divergence norms.
A=S.Symbol('A',real=True)
u=S.cos(A)*er+S.sin(A)*et
v=ez.cross(u)
F=div(u*u.T-v*v.T)
G=div(u*v.T+v*u.T)
equal(F,2*(S.cos(2*A)*er+S.sin(2*A)*et)/r)
equal(G,2*(-S.sin(2*A)*er+S.cos(2*A)*et)/r)
print('For every constant polar inclination the two trace-free forces are tangential with length 2/r.')
# Orientation in the three displayed pairs of axes. sin(delta)>0 in the Gram convention.
f,delta=S.symbols('f delta',real=True)
for a,b in ((S.eye(3)[:,0],S.eye(3)[:,1]),(et,ez),(er,et)):
 u=S.cos(f)*a+S.sin(f)*b
 for sign in [1,-1]:
  v=(sign*a.cross(b)).cross(u)
  equal(S.cos(delta)*u+S.sin(delta)*v,S.cos(f+sign*delta)*a+S.sin(f+sign*delta)*b)
print('In P, R, and Q the local reconstruction gives f plus the opening for the displayed normal and f minus the opening for its reverse.')
# Plane and shell pressures for general tangent blocks and a normal column.
T11,T12,T22,T33=[S.Function('T'+s)for s in ['11','12','22','33']]
equal(div(S.Matrix([[T11(z),T12(z),0],[T12(z),T22(z),0],[0,0,T33(z)]])),ez*T33(z).diff(z))
rad=S.Symbol('rho',positive=True)
shell=T11(r)*et*et.T+T12(r)*(et*ez.T+ez*et.T)+T22(r)*ez*ez.T+T33(r)*er*er.T
equal(div(shell),er*(T33(rad).diff(rad).subs(rad,r)+(T33(r)-T11(r))/r))
print('Plane and cylinder divergence formulas match the local pressure derivatives of Section 23.1.')
print('Scope limited to regular charts, local formulas, and orientation choices. No global classification or pressure conclusion.')

