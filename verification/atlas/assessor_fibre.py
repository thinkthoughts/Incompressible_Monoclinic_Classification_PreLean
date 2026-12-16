"""Exact F5 constant-reading test when a simple polar axis lies in the plane.

Use the frame (a,k,n) with a=c e_r+s e_theta, d=-s e_r+c e_theta,
k=h d+g e_z, n=-g d+h e_z, (h,g)=(cos psi,sin psi). The scalars
A=s/r, C=c/r, p=a psi, b=k psi, t=n psi are unscaled.
Run with assertions enabled, Python 3, SymPy 1.14 or compatible.
"""
import sympy as S

if not __debug__:
    raise RuntimeError("Enable assertions")
A,C,h,g,p,b,t=S.symbols("A C h g p b t")
xx,xy,xz,yy,yz,zz=S.symbols("xx xy xz yy yz zz")
H=S.Matrix([[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]])
kappa=(A,h*C,-g*C)
psi=(p,b,t)
radial=(C,-A*h,A*g)  # directional derivatives of log r
variables=(A,C,h,g,p,b,t)

def reduce_circle(f):
    return S.factor(S.rem(S.expand(f),g**2+h**2-1,g))

def omega(i):
    # Columns are covariant derivatives of the three frame vectors.
    return S.Matrix([[0,-h*kappa[i],g*kappa[i]],
                     [h*kappa[i],0,-psi[i]],[-g*kappa[i],psi[i],0]])

def D(i,v):
    # Use the symmetric scalar Hessian, including frame differentiation.
    gradient_change=H[:,i]-omega(i)*S.Matrix(psi)
    changes=(-radial[i]*A,-radial[i]*C,-g*psi[i],h*psi[i],*gradient_change)
    return sum(S.diff(v,j)*z for j,z in zip(variables,changes))

def divergence(M):
    return sum(((omega(i)*M-M*omega(i))[:,i] for i in range(3)),
               S.zeros(3,1)).applyfunc(reduce_circle)

def closure(force):
    L=S.Matrix.hstack(*[force.applyfunc(lambda x:D(i,x))+omega(i)*force
                       for i in range(3)])
    return [reduce_circle(L[j,i]-L[i,j]) for i,j in [(0,1),(0,2),(1,2)]]

a,k,n=S.eye(3).columnspace()
force1=divergence(a*k.T+k*a.T)
force2=divergence(k*k.T)
assert force1==S.Matrix([t-2*A*h,C*(1+h*h),p-g*h*C])
assert force2==S.Matrix([-C*h*h,t-h*A,b])
L1=closure(force1)
L2=closure(force2)
Q=reduce_circle(L1[2]-L2[1])
assert reduce_circle(Q-(A*C*g**3+2*A*h*p+C*b*(1+h**2)+3*C*g*h*t-p*t))==0
rows=L1+[L2[0],L2[2]]
unknown=[xx,xy,xz,yy,yz]
M,rhs=S.linear_eq_to_matrix(rows,unknown)
assert abs(M.det())==1
hs=dict(zip(unknown,M.inv()*rhs))
print("Both stress divergences, six closedness equations, first-order compatibility and unit Hessian pivots checked.")

# Differentiate Q BEFORE introducing ratios or fixing the length.
P,B,T,U,R,z=S.symbols('P B T U R z')
def scaled(f):
    v=S.expand(f.subs({p:C*g*h*P,b:C*g*B,t:C*h*T,zz:C**2*g*h*U,A:C*z}))
    v=S.rem(S.rem(v,g*g+h*h-1,g),h*h-R,h)
    return S.cancel(v)

eq=scaled(Q)/(C**2*g)
assert S.expand(eq-((1+R)*B-P*R*T+2*P*R*z+3*R*T-R*z+z))==0
derivatives=[S.cancel(scaled(D(i,Q).subs(hs))/(C**3*coef))
             for i,coef in enumerate((g,g*h,S.Integer(1)))]
assert S.expand(S.diff(derivatives[1],U))==1+R
assert all(w.free_symbols <= {P,B,T,U,R,z} for w in derivatives)
bs=S.solve(eq,B)[0]
us=S.solve(derivatives[1],U)[0].subs(B,bs)
F,G=[S.cancel(w.subs(B,bs).subs(U,us)*(1+R)**3)
     for w in (derivatives[0],derivatives[2])]
def bidegrees(v,w):
    return [(S.degree(q,P),S.degree(q,T)) for q in (v,w)]
assert bidegrees(F,G)==[(2,3),(4,2)]
assert all(S.denom(q)==1 for q in (F,G))
f,j=[q.subs(R,S.Rational(1,2)) for q in (F,G)]
assert bidegrees(f,j)==bidegrees(F,G)
print("Bidegrees (2,3) and (4,2) preserved at R=1/2.")
for elim,other,expected in [(P,T,(16,16)),(T,P,(16,6))]:
    v=S.resultant(f,j,elim)
    deg=(S.degree(v,other),S.degree(v,z))
    assert deg==expected
    gcd=S.gcd_list(S.Poly(v,other).all_coeffs(),z,domain=S.QQ)
    assert S.degree(gcd,z)==0 and gcd!=0
    print("Eliminate",elim,"degrees in",other,"and z:",deg,"coefficient gcd over QQ[z] is a unit.")
# The axial azimuth case C=0 is a separate two-dimensional calculation.
lam,beta=S.symbols("lam beta")
theta_rate=2*h+lam
KB=-(3*h+2*lam)*g-(4*h+2*lam)*beta
NB=theta_rate*(3*h+lam)-g*beta+beta**2
def K(q):
    return (-g*q.diff(h)+h*q.diff(g))*beta+KB*q.diff(beta)
def N(q):
    return (-g*q.diff(h)+h*q.diff(g))*theta_rate+NB*q.diff(beta)
L=beta**2+6*beta*g+1-(3*h+lam)**2
J=K(NB)-N(KB)+(beta+g)*KB+(3*h+lam)*NB
assert reduce_circle(J+3*theta_rate*L)==0
R0=S.resultant(L,K(L),beta)
vplus=R0.subs({h:1,g:0})
vminus=R0.subs({h:-1,g:0})
assert S.expand(vplus-4*(lam+2)**2*(lam+4)**2*(2*lam+1)**2)==0
assert S.expand(vminus-4*(lam-2)**2*(lam-4)**2*(2*lam-1)**2)==0
assert S.degree(S.gcd(vplus,vminus),lam)==0
print("C=0 commutator and incompatible endpoint evaluations checked.")
