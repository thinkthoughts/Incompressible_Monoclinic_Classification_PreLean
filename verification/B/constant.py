"""Independent compatibility test for constant nonzero P, including P/Q=-1."""
import sympy as sp
s,u,v,r,c,d,h,k,h1,k1,k2,k3=sp.symbols('s u v r c d h k h1 k1 k2 k3')
G=v+r*u+r*c+(1+r)*s+d*s**2
DV=2*u*v+s*(u-v)
EU=(v-u)/s
def diff(f,w):
    return sp.expand(sum(f.diff(a)*b for a,b in w.items()))
ds={s:s*u,v:DV,c:h,h:h1}
es={s:-v/s,u:EU,d:k,k:k1,k1:k2,k2:k3}
ds[u]=-diff(G,ds)/r
es[v]=-diff(G,es)
D=lambda f:diff(f,ds)
E=lambda f:diff(f,es)
T=lambda f:sp.expand(s*E(f))
M=3*r*u*u+3*v*v+r*h+k*s**4
def check(f):
    assert sp.cancel(f)==0
check(D(G))
check(E(G))
check(r*s*(D(E(u))-E(D(u)))-M)
check(s*(D(E(v))-E(D(v)))+M)
check(T(v)-(r*u+v+2*d*s*v-k*s**3))
F=sp.cancel(T(M)/6)
F0=v*v+2*r*u*v-r*u*u
check(F.subs(s,0)-F0)
check(T(T(F)).subs(s,0)-4*(r+1)*F0+14*d*v*v*(r*u+v))
print("Constant P gives the conic and the zero-place identity without division by 1+r.")
curve=M.subs(v,v-G).expand()
check(curve.coeff(u,2)-3*r*(1+r))
check(curve.coeff(u).subs({r:-1,s:0})-6*c)
print("Both leading coefficients of the reduced conic checked.")
C,l=sp.symbols("C l")
subs={u:C*s,v:l*C*s}
check((EU-C*E(s)).subs(subs)-C*(l-1+l*C))
check((DV-l*C*D(s)).subs(subs)-C*s**2*(1-l+l*C))
print("Both first derivatives on the two homogeneous lines checked.")
