"""Exact differential identities behind spherical_normal_exclusion.tex."""
import sympy as s
x, y = s.symbols('x y', real=True)
sigma=s.Function('sigma')(x,y)
W=s.Function('W')(x,y)
q=[x,y]
g=s.exp(2*sigma)*s.eye(2)
gi=s.exp(-2*sigma)*s.eye(2)
Gamma=[[[sum(gi[a,d]*(s.diff(g[d,b],q[c])+s.diff(g[d,c],q[b])-s.diff(g[b,c],q[d]))/2 for d in range(2)) for c in range(2)] for b in range(2)] for a in range(2)]
m=s.Matrix([1,s.I])
T=W*s.exp(-2*sigma)*(m*m.T)
div=[]
for a in range(2):
    div.append(sum(s.diff(T[a,b],q[b])+sum(Gamma[a][b][c]*T[c,b]+Gamma[b][b][c]*T[a,c] for c in range(2)) for b in range(2)))
oneform=g*s.Matrix(div)
D=lambda f:s.diff(f,x)+s.I*s.diff(f,y)
expected=(D(W)+2*W*D(sigma))*m
assert all(s.simplify(t)==0 for t in oneform-expected)
print('Conformal intrinsic divergence formula verified by Christoffel calculation.')

z,w=s.symbols('z w')
Y=s.Function('Y')(z,w)
t=1+z*w
Wt=t*Y
ode=s.diff(Wt,w,2)-2*z/t*s.diff(Wt,w)+2*z*z/t**2*Wt
assert s.simplify(ode-t*s.diff(Y,w,2))==0
print('Sphere PDE transforms exactly to (W/(1+z*w))_ww=0.')
