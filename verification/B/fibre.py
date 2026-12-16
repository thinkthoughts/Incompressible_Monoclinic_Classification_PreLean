"""Calculate the compatibility relation twice, first in the reciprocal
coordinate and raw logarithmic derivatives, then in the shifted slopes.
Test all leading equations at fixed s and both ends of the projective argument.
"""
import sympy as sp
s,u,v,A,r,p,q,R,S,h,k=sp.symbols("s u v A r p q R S h k")
R1,S1,h1,k1=sp.symbols("R1 S1 h1 k1")
m=R-2*p
n=S-2*q
def deriv(f,table):
    return sp.expand(sum(f.diff(var)*val for var,val in table.items()))
def check(f):
    assert sp.cancel(f)==0
def F(u,s,p,R,h):
    return 3*u*u-(R+2*p)*u+(4*p-R)*s+p*R+h
M=(R-S*s**2)*A+F(u,s,p,R,h)+s**4/r*F(v/s**2,1/s,q,S,k)
dx={p:m*p,R:R1,h:h1,r:2*p*r}
ex={q:n*q,S:S1,k:k1,r:-2*q*r}

# Raw coordinate x=1/s. a=D log zeta, b=E log bar(zeta).
x,a,b=sp.symbols("x a b")
B=-r*x**2*A
fa=1-a*x
fb=1-b/x
rawD=dict(dx)
rawE=dict(ex)
rawD.update({x:fa,b:fb})
rawE.update({x:-x*x*fb,a:fa,A:fa+p*x})
# Solve the D derivative of B, then impose the definitions of A and B.
rawD[A]=sp.solve(deriv(B,rawD)+B.diff(A)*sp.Symbol("z")-fb-q/x,
                 sp.Symbol("z"))[0]
rawD[a]=rawD[A]-m*(A-a)-p*a-h
rawE[b]=deriv(B,rawE)-n*(B-b)-q*b-k
raw=lambda var:deriv(deriv(var,rawE),rawD)-deriv(deriv(var,rawD),rawE)
for var,multiplier in [(x,0),(a,1),(b,-r*x*x),(A,1)]:
    check((raw(var)-multiplier*x*M.subs({s:1/x,u:a-1/x,v:b/x**2-1/x})))
print("Raw logarithmic coordinates give [D,E] on x,a,b,A equal to 0,xM,-r x^3 M,xM.")

# Independent construction in s,u,v. Differentiate the linear B relation.
B=-r*A/s**2
D0=dict(dx)
E0=dict(ex)
D0.update({s:s*u,v:2*u*v+s*(u-v),A:2*(u-p)*A+s*(v-q*s*s)/r})
E0.update({s:-v/s,u:(v-u)/s,A:(p-u)/s})
D=lambda f:deriv(f,D0)
E=lambda f:deriv(f,E0)
D0[u]=D(A)-m*(A-u-s)-p*(u+s)-h-s*u
E0[v]=s**2*(E(B)-n*(B-(v+s)/s**2)-q*(v+s)/s**2-k)-(2*v+s)*v/s**2
check(D(B)-(q*s-v/s))
check(s*(D(E(A))-E(D(A)))-M)
check(D(E(s))-E(D(s)))
check(s*(D(E(u))-E(D(u)))-M)
check(s*(D(E(v))-E(D(v)))+r*M)
check(D(u).expand().coeff(A)-(2*u-R))
check(E(v).expand().coeff(A)-r*(S-2*v/s**2))
print("The shifted system, full quadratic M and all its commutator multipliers agree.")

def homogeneous(P,vec,j):
    t=sp.Dummy("t")
    Q=sp.Poly(sp.expand(P.subs({x:x*t for x in vec})),t)
    assert Q.degree()<=j
    return Q.nth(j)
MD=sp.expand(D(M))
ME=sp.expand(E(M))
for row in [M,MD,ME]:
    assert sp.Poly(row,A).degree()<=1
for row,deg,test in [(M,2,3*(u**2+v**2/r)),
                     (MD,3,12*u*(u*A+v**2/r)),
                     (ME,3,-12*v**2*(r*A+v)/(r*s**2))]:
    check(homogeneous(row,[u,v,A],deg)-test)
check(homogeneous(MD.coeff(A),[u,v],2)-12*u*u)
check(homogeneous(ME.coeff(A),[u,v],2)+12*v*v/s**2)
print("Both size regimes at fixed phase have the stated leading forms.")
affine={R:0,S:0,R1:0,S1:0}
check(MD.coeff(A).subs(affine)-2*u*(6*u-2*p))
check(ME.coeff(A).subs(affine)+2*v*(6*v/s**2-2*q))
for U in (0,p/3):
    for V in (0,q*s*s/3):
        pol=sp.Poly(sp.cancel(M.subs(affine).subs({u:U,v:V})),s)
        check(pol.nth(1)-4*p)
        check(pol.nth(3)-4*q/r)
print("All four affine residues retain the nonzero linear and cubic coefficients.")
U,V=sp.symbols("U V")
aff=sp.Poly(sp.cancel(M.subs(affine).subs({u:U*s*s,v:V*s*s})),s)
check(aff.nth(0)-h)
check(aff.nth(1)-4*p)
print("The affine row at the phase zero begins with h + 4 p s.")
