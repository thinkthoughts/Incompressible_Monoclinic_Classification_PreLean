"""Starting with the original Vekua pair, derive the primitive and first integral.
All derivatives are scaled by four. z and w are independent; t denotes the
physical transverse label with the pressure coordinates fixed.
"""
import sympy as sp
U,V,U1,V1,U2,V2=sp.symbols("U V chi chibar chi_z chibar_w",nonzero=True)
a,b,P,Q,P1,Q1,H1,I1=sp.symbols("a b P Q P1 Q1 H1 I1")
X,Y=sp.symbols("X Y")   # logs of U and V here; U and V are unsquared
def diff(f,table):
    return sp.expand(sum(f.diff(key)*val for key,val in table.items()))
D=lambda f:diff(f,{U:a*U,V:U,U1:U2,V1:U1,P:P1,X:a,Y:U/V})
E=lambda f:diff(f,{U:V,V:b*V,U1:V1,V1:V2,Q:Q1,X:V/U,Y:b})
s=U/V
D0=lambda f:D(f)+f.diff(b)*E(s)
E0=lambda f:E(f)+f.diff(a)*D(1/s)
rho_t=U1*V+V1*U
flux=D(P/s)+E(Q*s)
# F_z=U^2, F_w=V^2 in ordinary units. Thus D F=4U^2, etc.
assert E(4*U**2)==D(4*V**2)==8*U*V
assert E(8*U*U1)==D(8*V*V1)==8*rho_t
# Commuting the two derivatives of F_t+2PX+2QY gives 2*(4rho_t+flux).
assert sp.simplify(E0(8*U*U1+D(2*P*X+2*Q*Y))-2*(4*rho_t+flux))==0
assert sp.simplify(D0(8*V*V1+E(2*P*X+2*Q*Y))-2*(4*rho_t+flux))==0
rates=sp.solve([8*U*U1+D(2*P*X+2*Q*Y)-H1,
                8*V*V1+E(2*P*X+2*Q*Y)-I1],[U1,V1], dict=True)[0]
p=P1/(2*P)
q=Q1/(2*Q)
c=-(H1+2*P1)/(4*P)
d=-(I1+2*Q1)/(4*Q)
A=a+p*X+c
B=b+q*Y+d
assert sp.cancel((4*rho_t+flux).subs(rates)+2*(P*A/s+Q*s*B))==0
print("The two primitive derivatives and the exact continuity multiplier -2 agree.")

# Check that the four basic slope identities really use both equations.
u=a-s
v=s**2*b-s
for lhs,rhs in [(D(s),s*u),(E(s),-v/s),(D0(v),2*u*v+s*(u-v)),
                (E0(u),(v-u)/s),(E0(A),(p-u)/s),(D0(B),q*s-v/s)]:
    assert sp.cancel(lhs-rhs)==0
print("Both slope equations and the two cross derivatives of A and B agree.")
