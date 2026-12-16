"""Exact identities behind azimuthal_normal_exclusion.tex."""
import sympy as s
x,y,z=s.symbols('x y z',real=True)
r=s.sqrt(x*x+y*y)
W=s.Function('W')(x,y,z)
m=s.Matrix([x/r,y/r,s.I])
T=W*m*m.T
q=[x,y,z]
div=s.Matrix([sum(s.diff(T[i,j],q[j]) for j in range(3)) for i in range(3)])
expected=(x/r*s.diff(W,x)+y/r*s.diff(W,y)+s.I*s.diff(W,z)+W/r)*m
assert all(s.simplify(e)==0 for e in div-expected)
print('Cartesian calculation verifies divergence including arbitrary azimuthal dependence.')

zz,ww=s.symbols('zz ww')
a,b=s.symbols('a b')
t=zz+ww
F=a*t+b/t
assert s.factor(s.diff(F,ww,2)+s.diff(F,ww)/t-F/t**2)==0
Y=s.Function('Y')(zz,ww)
Fy=t*Y
assert s.simplify(s.diff(Fy,ww,2)+s.diff(Fy,ww)/t-Fy/t**2-t*s.diff(Y,ww,2)-3*s.diff(Y,ww))==0
print('Meridian halfplane equation and general holomorphic-coefficient solution verified.')
