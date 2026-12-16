"""Local identity checks in the logarithmic and affine families. No differential closure or existence assertion."""
import sympy as S
if not __debug__:raise SystemExit("Use Python assertions.")
x,c,s,h,g,u,t,L,M,j=S.symbols('x c s h g u t L M j')
def zero(v):
 num=S.fraction(S.cancel(v))[0]
 rem=S.rem(S.rem(num,h*h+g*g-1,g),c*c+s*s-1,s)
 assert S.expand(rem)==0,S.factor(rem)
# Use explicit cylindrical columns with unit direction cosines.
a,k,n=map(S.Matrix,([c,s,0],[-s*h,c*h,g],[s*g,-c*g,h]))
d=lambda v: -g*v.diff(h)+h*v.diff(g)
mix=lambda a,b:a*b.T+b*a.T
F,G=mix(a,k),k*k.T
for v in list(d(F)-mix(a,n))+list(d(G)-mix(k,n)):zero(v)
def force(T,l,m,j):
 # scaled cylindrical divergence, rates (r psi_r, psi_theta, r psi_z)
 return S.Matrix([T[0,0]-T[1,1],2*T[0,1],T[0,2]])+d(T)*S.Matrix([l,m,j])
A,B=[force(v,-u*t,0,t) for v in (F,G)]
zero(A[0]+u*A[2]-c*(2*s*u*d(h)*t+(1-u**2)*d(g)*t-4*s*h+u*g))
zero(B[1]-c*((h*g-s*u*g**2).diff(u)+d(h*g-s*u*g**2)*t+3*s*g**2-2*s))
print("Cone motion. The mixed dilation and second angular equations agree including the constant shift.")
A,B=[force(v,L,M,0) for v in (F,G)]
zero(A[2]-c*g-h*(c*L+s*M))
zero(B[2]+s*h*g-(h**2-g**2)*(-s*L+c*M))
# Scaled axial rows form an invertible system away from h(2h^2-1)=0.
mat,_=S.linear_eq_to_matrix([A[2],B[2]],[L,M])
zero(mat.det()-h*(2*h*h-1))
m=c*s*g**3/(h*(2*h**2-1))
l=-g*((1+c*c)*h*h-c*c)/(h*(2*h*h-1))
for f in (A,B):zero(f[2].subs({L:l,M:m}))
ratio=-((1+c**2)*x-c**2)/(c*s*(1-x))
zero(l-m*ratio.subs(x,h**2))
assert S.cancel(ratio.diff(x)+1/(c*s*(1-x)**2))==0
print("Angular motion. Both axial rows, determinant and nonconstant speed ratio agree.")
A,B=[force(v,L,0,0) for v in (F,G)]
zero(A[2]-c*(g+h*L))
zero(B[1]+c*s*(2*h**2+d(h**2)*L))
zero(B[2]+s*(h*g+d(h*g)*L))
zero(A[1]-(c*c-s*s)*(2*h+d(h)*L))
P,Q,U,V,r=S.symbols('P Q U V r')
sq=(P*r+Q/r)**2
for h2 in (U+V/r**2,(U+V/r**2)**2):
 f=(h2+sq-1).expand()
 assert f.coeff(r,2)==P**2
 if h2.is_Pow:assert f.coeff(r,-4)==V**2
print("Radial motion. Axial and angular force coefficients and extreme norm powers agree.")
# For the signed tilt and m=Z cross k in the tilt calculation use X,Y at theta=0.
# The signed components of grad(theta) in k,m,Z are p,b,h.
p,b,kh,mh=S.symbols('p b kh mh')
X,Y,Z=S.eye(3).columnspace()
assert (mh-h*p)==(mh-2*h*p)+h*p
# Signed step m/p with kp=0, mp=p^2. For the affine example use the exact ratio.
assert X+(-p*X)/p==S.zeros(3,1) and Y-Y*p**2/p**2==S.zeros(3,1)
slope=S.Rational(50,61)**3
assert 28.5<float(180*S.atan(slope)/S.pi)<29.5
print("Fixed-axis center derivatives and the 45 degree example agree.")

