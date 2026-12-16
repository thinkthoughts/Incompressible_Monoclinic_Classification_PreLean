"""Exact certificate for nonzero purely normal tracefree stresses.

Reconstructs the Cartan equations, checks the complete first-order table,
and verifies every obstruction used in mono_normal_pressure_geometry.tex.
"""
import sympy as s

C,D,H,F,I,R,Q=s.symbols("C D H F I R Q", real=True)
vs=[C,D,H,F,I]
delta=D-H
table=[
    [-C*F,-C*I,Q],
    [-s.Rational(3,2)*F*delta,I*delta/2,D*D+2*D*H+3*F*F/2-R],
    [-F*delta/2,3*I*delta/2,H*H-F*F/2+I*I+R],
    [2*D*H+(F*F+I*I)/2-R,C*delta-3*F*I/2,C*I+3*F*H],
    [C*delta-3*F*I/2,R,-C*F+3*D*I],
]
der=lambda expr,j:s.expand(sum(s.diff(expr,v)*table[k][j] for k,v in enumerate(vs)))
U=lambda e:der(e,0)
V=lambda e:der(e,1)
N=lambda e:der(e,2)

# d omega_i in the ordered basis (omega_u^omega_v,omega_u^omega_n,
# omega_v^omega_n).
dw=[s.Matrix([I/2,D,-C]),s.Matrix([-F/2,C,H]),s.Matrix([0,F,I])]
def wedge(a,b):
    return s.Matrix([a[0]*b[1]-a[1]*b[0],a[0]*b[2]-a[2]*b[0],a[1]*b[2]-a[2]*b[1]])
def ext(a):
    out=s.zeros(3,1)
    for i in range(3):
        out+=wedge([der(a[i],j) for j in range(3)],[int(i==j) for j in range(3)])+a[i]*dw[i]
    return out.applyfunc(s.expand)
alpha=[I/2,-F/2,C]
beta=[D,0,F]
gamma=[0,H,I]
for eq in [ext(alpha)+wedge(beta,gamma),ext(beta)-wedge(alpha,gamma),
           ext(gamma)+wedge(alpha,beta),ext([F,I,D+H]),ext([0,0,delta])]:
    assert eq.applyfunc(s.expand)==s.zeros(3,1)

P=C*delta-3*F*I
comm=U(V(D))-V(U(D))+I*U(D)/2-F*V(D)/2
assert s.expand(comm-2*delta*P)==0
assert s.expand(U(P)+5*F*P+3*I*(2*D*H+4*F*F+I*I/2-R))==0
assert s.expand(V(P)+5*I*P+3*F*(R+7*I*I/2))==0

L=D*H+2*(F*F+I*I)
Gu=(-D*D+3*H*H-24*F*F+16*I*I)/2
Gv=(3*D*D-H*H+16*F*F-24*I*I)/2
gb=s.groebner([P,L,R+7*I*I/2],C,R,D,H,F,I,domain=s.QQ)
assert gb.reduce(U(L)-F*Gu)[1]==0
assert gb.reduce(V(L)-I*Gv)[1]==0
assert s.expand(Gu+Gv+2*L-(D+H)**2)==0
assert s.expand(U(D+H)+2*F*delta)==0

# Reduced C=I=R=0, F!=0 branch: no formal derivatives of R remain.
vs2=[D,H,F]
flowu=[-3*F*delta/2,-F*delta/2,2*D*H+F*F/2]
flown=[D*D+2*D*H+3*F*F/2,H*H-F*F/2,3*F*H]
u=lambda e:s.expand(sum(s.diff(e,v)*flowu[j] for j,v in enumerate(vs2)))
n=lambda e:s.expand(sum(s.diff(e,v)*flown[j] for j,v in enumerate(vs2)))
P1=D*D-6*D*H+H*H-2*F*F
assert s.expand(u(n(D))-n(u(D))+D*u(D)+F*n(D)+3*F*P1)==0
assert s.expand(u(P1)+2*F*(F*F+4*H*H))==0

print("PASS: full Cartan table, twist obstruction, and normal-acceleration sum of squares.")
