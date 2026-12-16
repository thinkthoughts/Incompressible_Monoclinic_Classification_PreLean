"""Finite identities for the proposed alternate proof of the common frame proposition.
No smooth realization, density, pressure existence or formal proof is inferred.
Run from any working directory with Python assertions enabled and SymPy.
"""
import sympy as S
if not __debug__:
    raise RuntimeError('Use Python with assertions enabled.')
r, m, q = S.symbols('r m q', nonzero=True)
ell, a, b, d = S.symbols('ell a b d')
# Rows correspond to U, V and the full sum D. Columns are T4, T6 and T8.
M = S.Matrix([[2*r**2, 2*ell**2, 2*q*r*ell],
              [0,      2*m**2, 0],
              [0,      2*ell*m, q*r*m]])
assert S.factor(M.det()-4*q*r**3*m**3)==0
c6 = b/(2*m**2)
c8 = (d - ell*b/m)/(q*r*m)
c4 = (a - 2*ell**2*c6 - 2*q*r*ell*c8)/(2*r**2)
assert all(S.cancel(z)==0 for z in M*S.Matrix([c4,c6,c8])-S.Matrix([a,b,d]))
print('Plane basis and determinant checked with r m q nonzero.')

# The coordinate x represents y_k - s0. Each y_j for j != k is unshifted.
indices = [1,2,4,5,6,7,8,9]
x = S.Symbol('x')
def quadratic(prefix,j):
    z0,z1,z2 = S.symbols(f'{prefix}{j}_0:3')
    return z0+z1*x+z2*x**2/2
def trunc2(expr):
    p=S.Poly(expr,x)
    return sum(p.nth(i)*x**i for i in range(3))
Y = {j:S.Symbol(f'y{j}') for j in indices}
B = {j:quadratic('b',j) for j in indices}
I = {j:quadratic('i',j) for j in indices}
for k in indices:
    rest = [j for j in indices if j!=k]
    dw = trunc2(B[k]-sum(B[j].diff(x)*I[j] for j in rest))
    W = S.integrate(dw,x)+sum(B[j]*Y[j] for j in rest)
    assert S.Poly(W,x,*(Y[j] for j in rest)).total_degree()<=3
    for j in indices:
        grad=W.diff(x if j==k else Y[j])
        assert trunc2(grad.subs({Y[l]:I[l] for l in rest}) - B[j]) == 0
print('Eight regular-coordinate choices, 64 gradient polynomials agree through degree two.')
print('Only the displayed polynomial identities were tested.')

