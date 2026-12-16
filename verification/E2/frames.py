"""Independent tensor divergence in moving bases and the remaining concurrent trace equations."""
import sympy as S
r,th,z,phi,omega,ell,mu=S.symbols('r theta z phi omega ell mu',real=True)
a,b=S.sin(omega),S.cos(omega)
v=S.symbols('v')
er,et,ez=S.eye(3).columnspace()
L=S.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
M=er+S.I*(b*et-a*ez)
T=M*M.T
# For tensor components in the rotating basis differentiate both slots.
div=T.diff(omega)*er*v/r+(S.I*ell*T+L*T+T*L.T)*et/r+S.I*mu*T*ez
G=1+b*b-ell*b+mu*r*a
H=-a*v+2*b-ell*b*b+mu*r*a*b
J=-b*v-a+ell*a*b-mu*r*a*a
assert all(S.trigsimp(k)==0 for k in r*div-S.Matrix([G,S.I*H,S.I*J]))
# Now spherical basis (radial, colatitude, azimuth), differentiating along each unit direction at R=1.
h,p,q=[S.Function(n)(th) for n in ('h','p','q')]
N=S.Matrix([h,p,q]); T=N*N.T
south=S.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
east=S.Matrix([[0,0,-1],[0,0,-S.cot(th)],[1,S.cot(th),0]])
div=(T.diff(th)+south*T+T*south.T)*et+(east*T+T*east.T)*ez
assert S.simplify(div[0]-((h*p).diff(th)+S.cot(th)*h*p+2*h*h-p*p-q*q))==0
assert S.simplify(div[2]-((p*q).diff(th)+2*S.cot(th)*p*q+3*h*q))==0
print("Direct divergence of the rotating complex stress and both conserved trace readings on the sphere.")
