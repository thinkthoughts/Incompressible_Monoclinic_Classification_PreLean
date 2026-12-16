"""Complex symbol of the three stresses and the first three quotient symbols.

Rows are Cartesian force components in the material frame. Columns are the
three infinitesimal rotations followed by three real pressure increments.
Everything is over QQ[k,X,Y] before a rank is specialized.
"""
import sympy as sp

k, X, Y = sp.symbols("k X Y")
a, b, c = sp.symbols("a b c")
xi = sp.Matrix([X, Y, -k*X])
omega = sp.Matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])
u, v, n = sp.eye(3).columnspace()
stresses = [u*u.T, v*v.T, u*v.T+v*u.T]

def pencil(covector):
    tractions = [(omega*S-S*omega)*covector for S in stresses]
    spin = sp.Matrix.vstack(*tractions).jacobian([a, b, c])
    return spin.row_join(-sp.diag(covector, covector, covector))

symbol = pencil(xi)
def prolong(order):
    B = symbol.subs({X:1,Y:0})
    C = symbol.subs({X:0,Y:1})
    matrix = sp.zeros(9*order, 6*(order+1))
    for i in range(order):
        matrix[9*i:9*(i+1), 6*i:6*(i+1)] = B
        matrix[9*i:9*(i+1), 6*(i+1):6*(i+2)] = C
    return matrix

second = prolong(2)
det = sp.factor(second.det(method="domain-ge"))
quartic = k**4+2*k**2-4
assert sp.expand(det-k**2*(k-2)*(k+2)*quartic) == 0
assert second.subs(k,0).rank() == 17
assert sp.monic(sp.gcd(det.diff(k), det), k) == k
# All roots except k=0 are simple, so corank one there. Consequently the
# first symbol is onto: a missing first-order row would cost two second rows.

third = prolong(3)
rows1 = [0,1,2,3,4,5,6,7,8,9,10,11,13,14,15,16,17,18,19,22,23,24,25,26]
rows2 = [0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16,17,18,19,20,22,23,25,26]
certificates = [sp.factor(third[rows,:].det(method="domain-ge")) for rows in (rows1,rows2)]
assert sp.factor(certificates[0]-quartic*(5*k**4-6*k**2+4)) == 0
assert sp.factor(certificates[1]+k**3*(k-2)*(k+2)*(k**2-2)) == 0
assert sp.gcd(*certificates) == 1
assert pencil(n).rank()==5
print("Second symbol determinant:", det)
print("At k=0 its rank is 17. Every other determinant root is simple.")
print("Third symbol has coprime full-column minors:", certificates)
print("At the unreduced characteristic covector n the rank is 5 of 6.")
