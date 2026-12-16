"""Exact identities for Appendix E and the half-turn argument."""
import sympy as s
a,b,k,c,d,m=s.symbols('a b k c d m',real=True)
L=b**2+k
D=2*b+3*k*c/d
Ta=-D*a
Ua=a**2+L
comm=s.diff(Ua,a)*Ta-s.diff(Ta,a)*Ua+a*Ta+b*Ua
assert s.simplify(comm-((b-2*D)*a**2+(D+b)*L))==0
F,T,U=s.eye(3).columnspace()
n=c*F+d*T
dn=s.Matrix.hstack(s.zeros(3,1),c*k*T+d*(a*U-k*F),c*k*U+d*b*U)
force=dn*n+dn.trace()*n
assert s.simplify(force-s.Matrix([2*k*c*c-k*d*d+c*d*b,3*k*c*d+d*d*b,d*d*a]))==s.zeros(3,1)
q,f=s.symbols('q f',real=True)
n=s.Matrix([s.sin(q)*s.cos(f),s.sin(q)*s.sin(f),s.cos(q)])
M=n.diff(q)+s.I*s.Matrix([-s.sin(f),s.cos(f),0])
assert s.simplify(n.cross(M)+s.I*M)==s.zeros(3,1)
assert s.trigsimp(s.im(M[0]*s.conjugate(M[2]))-n[1])==0
v=M[2]*n[0]-M[0]*n[2]
assert s.trigsimp(s.expand_complex(v*s.conjugate(v))-1+n[1]**2)==0
p0,p1,q0,q1,z=s.symbols('p0 p1 q0 q1 z')
S=(p0+p1*z)**2+(q0+q1*z)**2
assert s.expand(s.discriminant(S,z)+4*(p0*q1-p1*q0)**2)==0
assert s.expand(s.discriminant(1-4*S,z)-16*(p1**2+q1**2-4*(p0*q1-p1*q0)**2))==0
ell=s.Symbol('ell')
G=1+c**2-ell*c+m*d
J=-d+ell*d*c-m*d**2
assert s.expand(m*s.diff(J,m)-J-m*G).coeff(m,2)==-d
assert s.simplify(G.subs({ell:1/c,m:0})-c**2)==0
x,y,j,h,i,l,t=s.symbols('x y j h i l t')
v=s.Matrix([j*x+h*y,i*x+l*y])
A=s.Matrix([[x,y],[y,-x]])
eq=s.Poly(v.row_join(A*v).det(),x,y).coeffs()
assert s.groebner(eq+[t*(j*l-i*h)-1],j,h,i,l,t).contains(s.Integer(1))
print('PASS. Trace, quotient bracket, complex pairings, discriminants, cylinder equations and half-turn test.')
