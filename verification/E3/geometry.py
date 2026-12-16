"""Traction immersion, spherical divergence, two families of cylindrical limits, and implicit metric."""
import sympy as S
a,b,c,p,t=S.symbols("a b c p t",real=True)
u,v,n=S.eye(3).columnspace()
Om=S.Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])
E=S.Matrix([t,0,p])
perp=S.Matrix([[0,1,0],[-p,0,t]])
stack=S.Matrix.vstack(*[(perp*(Om*T-T*Om)*E).jacobian([a,b,c]) for T in [u*u.T,v*v.T,u*v.T+v*u.T]])
g=S.factor((stack.T*stack).det().subs(t*t,1-p*p))
assert S.factor(g-(1-p*p)*(4*p**4-3*p*p+1)*(4*p**4-3*p*p+2))==0
theta=S.symbols('theta', real=True)
x,y,z,h,j,k=[S.Function(n)(theta) for n in ('x','y','z','h','j','k')]
mu,ell=S.symbols('mu ell',real=True)
T=S.Matrix([[x,h,j],[h,y,k],[j,k,z]])
south=S.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
east=S.Matrix([[0,0,-1],[0,0,-S.cot(theta)],[1,S.cot(theta),0]])
F=S.I*mu*T[:,0]+(T.diff(theta)+south*T+T*south.T)[:,1]+(east*T+T*east.T+S.I*ell*T/S.sin(theta))[:,2]
test=S.Matrix([h.diff(theta)+S.cot(theta)*h+(3+S.I*mu)*x-T.trace()+S.I*ell*j/S.sin(theta),
 y.diff(theta)+S.cot(theta)*(y-z)+(3+S.I*mu)*h+S.I*ell*k/S.sin(theta),
 k.diff(theta)+2*S.cot(theta)*k+(3+S.I*mu)*j+S.I*ell*z/S.sin(theta)])
assert (F-test).applyfunc(S.simplify).is_zero_matrix
r=S.symbols('r',positive=True)
ang=S.Function('ang')(r); phase=S.Function('phase')(r)
a,b=S.sin(ang),S.cos(ang)
M=S.Matrix([1,S.I*b,-S.I*a]);f=S.exp(S.I*phase)
T=f*M*M.T
omega=S.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
F=T.diff(r)[:,0]+(S.I*ell*T+omega*T+T*omega.T)[:,1]/r
assert S.simplify(F[2]/f-(a*phase.diff(r)+S.I*(-a.diff(r)-a/r+ell*a*b/r)))==0
assert S.simplify(F[2].subs(ell,0)+S.I*(r*a*f).diff(r)/r)==0
assert S.simplify(F[1].subs(ell,0)-S.I*(r*r*b*f).diff(r)/r**2)==0
# On a non-axial limit interval the axial force fixes the phase and b_logr.
b0=S.symbols('b0',nonzero=True)
dlogb=-(1-b0**2)*(ell*b0-1)/b0
azimuth=dlogb+2*b0-ell*b0*b0
assert S.factor(azimuth-(b0+1/b0-ell))==0
assert S.factor(b0**3*azimuth.diff(b0)*dlogb-(1-b0**2)**2*(ell*b0-1))==0

# Pull the two conserved spherical readings back by theta=atan(s), t=s^2.
s=S.symbols('s',positive=True)
U,V=(S.Function(name)(s**2) for name in ['U','V'])
sin_theta=s/S.sqrt(1+s*s)
radial=((sin_theta*s*U).diff(s)*(1+s*s))/sin_theta
assert S.simplify(radial-((2+s*s)*U+s*(1+s*s)*U.diff(s)))==0
pq=s*s*V/S.sqrt(1+s*s)
axial=(sin_theta**2*pq).diff(s)*(1+s*s)/sin_theta**2
assert S.simplify(axial*S.sqrt(1+s*s)/s-((4+s*s)*V+s*(1+s*s)*V.diff(s)))==0
P,Q,R=S.symbols('P Q R',nonzero=True)
metric=S.Matrix([[1/P+1/R,1/R],[1/R,1/Q+1/R]])
assert S.factor(metric.det()-(P+Q+R)/(P*Q*R))==0
print("Real traction immersion determinant, three spherical force rows, cylindrical axial fluxes, and implicit surface metric checked.")
