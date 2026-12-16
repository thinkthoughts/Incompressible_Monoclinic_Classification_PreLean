"""Small, independent hand-certificate checker for lambda*tau = 0.

Regenerates the normal-only acceleration-gauge equations, checks the
five necessary base polynomials, and reduces the obstruction to two
one-variable contradictions. No Groebner basis or saturation is used.
Run from the bundle root.
"""
from pathlib import Path
import contextlib
import io
import runpy
import sympy as s

with contextlib.redirect_stdout(io.StringIO()):
    g=runpy.run_path(str(Path(__file__).with_name("shearfree_normal_acceleration_gauge.py")))
lam,tau,a,B,C,w=g["variables"]
closed=g["closed"]
polys=g["polys"]
U=lambda expr:s.factor(sum(s.diff(expr,v)*closed[0][v] for v in g["variables"]))

P1=-4*B*a*lam*tau+C*a*a*lam-3*a*a*lam*tau+2*a*tau*w+24*lam*tau**3
P2=-4*B*a*a*lam+2*B*a*w+14*C*a*lam*tau-a**3*lam+a*a*w+2*a*lam*tau*tau-24*tau*tau*w
P3=-2*B*C*a*a+6*B*a*a*tau-C*a**3+24*C*a*tau*tau+a**3*tau-20*a*lam*lam*tau-20*a*tau**3+56*lam*tau*w
P6=-B*a**3-2*C*C*a*a+4*C*a*a*tau+a*a*lam*lam-3*a*a*tau*tau-12*a*lam*w+8*w*w
P9=-2*B*a*lam*tau-C*a*a*lam+2*C*a*w-a*tau*w+12*lam*tau**3
for actual,target in [(polys[0],6*P1),(polys[1],-3*P2),
                      (polys[2],-3*P3),(polys[5],-3*P6),(polys[8],-6*P9)]:
    assert s.expand(actual-target)==0

# Dimensionless point variables. The differentiated branch equations below
# are formed in the original variables before this substitution.
r,y,T,L,b=s.symbols("r y T L b",real=True)
sub={a:1,B:b,C:r*tau,w:lam*y}
def norm(expr):
    return s.expand(s.cancel(expr.subs(sub,simultaneous=True))).subs({lam**2:L,tau**2:T})
q1,q2,q3,q6,q9=[norm(e) for e in (P1/(lam*tau),P2/lam,P3/tau,P6,P9/(lam*tau))]
bvalue=(r-3+2*y+24*T)/4
assert s.expand(q1.subs(b,bvalue))==0
assert s.factor(q9.subs(b,bvalue))==(r-1)*(4*y-3)/2
q2,q3,q6=[s.expand(q.subs(b,bvalue)) for q in (q2,q3,q6)]

# On a patch r=1, differentiate C=tau in u.
du_r=norm(U(C-tau)/(2*tau)).subs({r:1,b:bvalue.subs(r,1)})
q3_r=s.expand(q3.subs(r,1))
q6_r=s.expand(q6.subs(r,1))
assert s.expand(du_r+q3_r/4-4*L*(4*y-1))==0
assert s.expand(q6_r+q3_r/4-2*L*(4*y*y+y-2))==0
assert s.expand((4*y*y+y-2)-(y+s.Rational(1,2))*(4*y-1))==-s.Rational(3,2)

# On an open patch r!=1, the factorization forces y=3/4.
# Differentiate w=3*a*lambda/4 before applying the point normalization.
ysub={y:s.Rational(3,4)}
p2=s.expand(16*q2.subs(ysub))
p3=s.expand(q3.subs(ysub))
p6=s.expand(q6.subs(ysub))
du_y=norm(U(w-3*a*lam/4)/lam).subs(ysub)
du_y=s.expand(du_y.subs(b,bvalue.subs(ysub)))
pu=(144-32*r)*T+3-6*r
assert s.expand(32*du_y-pu)==0
assert s.expand(p2-(r*(224*T-10)-496*T+11))==0

# Eliminate L by a literal linear combination, then T by two degree-one
# resultants. Necessary conditions suffice; no division by their leading
# coefficients is used.
pL=s.expand(7*p3+44*p6)
P=26*r*r-85*r+48
Q=104*r**3-300*r*r+178*r+45
assert s.expand(s.resultant(p2,pu,T)+64*P)==0
assert s.expand(s.resultant(p2,pL,T)+16*Q)==0
assert s.expand(Q-(4*r+s.Rational(20,13))*P-(1518*r-375)/13)==0
assert s.factor(P.subs(r,s.Rational(125,506)))==s.Rational(1829932,64009)

print("PASS: original geometric residuals, differentiated branch identities, and two univariate contradictions.")
print("No Groebner basis, differential saturation, or sampled numerical values are used in this checker.")
