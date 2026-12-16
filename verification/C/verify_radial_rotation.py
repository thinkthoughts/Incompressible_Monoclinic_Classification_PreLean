"""Eliminate the radial derivatives and check polynomial Bezout, exactly."""
import sympy as s

R, lam = s.symbols("R lam")
C0 = 1-R-lam
C1 = 3*R-R**2

# A row (a,b) represents (a+b*d_R)v, with lam = d_y^2.
# Use R² v_RR = -C0*v-C1*v_R.
def radial_derivative(row):
    a, b = row
    return (s.factor(s.diff(a,R)-b*C0/R**2),
            s.factor(a+s.diff(b,R)-b*C1/R**2))


def shifted_derivative(row):
    return tuple(s.factor(d-a) for d,a in zip(radial_derivative(row),row))


B = (2*R+lam, 2*R**2)
B1 = shifted_derivative(B)
B2 = shifted_derivative(B1)
P = tuple(s.factor(R**2*dd+C1*d+C0*a) for dd,d,a in zip(B2,B1,B))
assert P == (-R*(2*lam*R-lam+2*R-2), -2*R**2*(lam+R-1))
Pnext = radial_derivative(P)
F = s.factor(P[0]*Pnext[1]-P[1]*Pnext[0])
F0 = lam*R**2*(-4*lam**2+8*lam*R**2-30*lam*R+17*lam
                 +4*R**3-14*R**2+12*R-4)
assert s.expand(F-F0)==0

# Polynomial division is in lam; the coefficient field is Q(R).
field = s.QQ.frac_field(R)
f = s.Poly(F,lam,domain=field)
g = s.Poly(P[1]*s.diff(F,R),lam,domain=field)
a,b,h = s.gcdex(f,g)
assert a*f+b*g == h == s.Poly(lam,lam,domain=field)
print("PASS: two normal forms, determinant and extended Euclidean identity.")
