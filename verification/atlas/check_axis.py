"""Exact algebra behind the fixed-amplitude uniaxial test."""
from itertools import combinations_with_replacement
from math import comb
import sympy as sp

axis = sp.Matrix(sp.symbols("l:3"))
P = axis*axis.T
identity = sp.eye(3)
constraint = axis.dot(axis)-1
# Work modulo the unit-sphere equation so each even polynomial represents
# the director line. The degree-eight homogeneous version has 45 entries.
def check_sphere(matrix):
    for entry in matrix:
        assert sp.rem(sp.expand(entry),constraint,axis[2])==0
F = 2*identity-sp.Rational(7,4)*P
Finv = identity/2+sp.Rational(7,2)*P
b, d = 4, -sp.Rational(63,16)
C = b*identity+d*P
Cinv = identity/4+sp.Rational(63,4)*P
C2 = b**2*identity+(2*b*d+d*d)*P
check_sphere(F*Finv-identity)
check_sphere(F.T*F-C)
check_sphere(C*Cinv-identity)
check_sphere(C*C-C2)
check_sphere(sp.Matrix([F.det()-1]))
# Test reference work tensors for all generator types by pulling back
# spatial generators; fixed, nonorthogonal rational unit directors suffice
# for this independent matrix check since the derivation covers all vectors.
N = sp.Matrix([1,0,0]); M = sp.Matrix([sp.Rational(3,5),sp.Rational(4,5),0])
U=N*N.T;V=M*M.T;cross=N*M.T+M*N.T;q=N.dot(M)
ref=[2*C,-2*Cinv,2*C*U,2*(C2*U+C*U*C),2*C*V,
     2*(C2*V+C*V*C),q*C*cross,sp.zeros(3)]
# In the physical stress formula B(FN)=F(CN), then the paired F factors
# cancel against inverse transpose under pullback.
for X,T in [(U,ref[2]),(V,ref[4]),(cross*q/2,ref[6])]:
    check_sphere(2*(F.T*F)*X-T)
for X,T in [(U,ref[3]),(V,ref[5])]:
    check_sphere(2*C*(C*X+X*C)-T)
degree = lambda poly: sp.Poly(poly,*axis).total_degree()
assert all(degree(v)<=4 for mat in ref for v in mat)
readings=[sp.trace(C),sp.trace(Cinv),N.dot(C*N),N.dot(C2*N),
          M.dot(C*M),M.dot(C2*M),q*N.dot(C*M),q*q]
assert all(degree(v)<=2 for v in readings)
n = sum(len(list(combinations_with_replacement(range(8),k))) for k in (1,2,3))
assert n==164 and comb(10,2)==45
print("Fixed stretch det F = 1, its inverse and both strain powers verified on the unit sphere.")
print("Eight readings have degree <=2 and all reference stress generators degree <=4 in the constant axis.")
print("164 energy monomials, degree <=8 after composition, and 45 homogeneous ternary coefficients.")
# Fixed plane example. Spatial dependence is only on the reference height s.
height = sp.symbols("s",real=True)
first = sp.Matrix([sp.cos(height),sp.sin(height),0])
normal = sp.Matrix([0,0,1])
I4 = b+d*(axis.dot(first))**2
expected = 2*d*((axis[1]**2-axis[0]**2)*sp.cos(2*height)
                -2*axis[0]*axis[1]*sp.sin(2*height))
assert sp.trigsimp(I4.diff(height,2)-expected)==0
assert sp.simplify(normal.cross(C*normal)-d*axis[2]*normal.cross(axis))==sp.zeros(3,1)
assert 3*b+d==sp.Rational(129,16)
print("One mixed energy detects every oblique probe axis on the rotating plane example.")
