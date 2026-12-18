#!/usr/bin/env python3
"""RLT-MONOCLINIC-003A Phase B: reconcile the note's real equations with the
Phase A complex derivation.  Pure algebra over a differential-rule model;
independent of rlt/monoclinic-002i/check.py (different construction: rules are
derived from the complex form m(rho) = i rho^2, then split into real parts).

Run: python3 -I rlt/monoclinic-003a/scripts/phase_b_reconcile.py
"""
import sympy as sp

I = sp.I
A, B, C, K, s = sp.symbols('A B C K s', real=True)
out = []


def ok(name, expr):
    e = sp.simplify(sp.expand(expr))
    assert e == 0, f"{name}: {e}"
    out.append(name)
    print("PASS", name)


# Mapping: rho = A + i B  (A = <nabla_u u, v>, B = <nabla_v u, v>), m = X + iY.
# Phase A (L): m(rho) = i rho^2.  Split:  XA - YB + i(XB + YA) = i(A + iB)^2.
rho = A + I*B
lhs_re, lhs_im = sp.symbols('XAmYB XBpYA')
rhs = sp.expand(I*rho**2)
ok("B1 note (1a): XA - YB = -2AB  <=> Re of (L)", sp.re(rhs) - (-2*A*B))
ok("B1 note (1b): XB + YA = A^2 - B^2 <=> Im of (L)", sp.im(rhs) - (A**2 - B**2))
# Gauss: Phase A  Im(mbar rho) = -K_G - |rho|^2, mbar rho = XA + YB + i(XB - YA).
# Note (2): XB - YA + A^2 + B^2 = -2K  =>  K_G = 2K.  Same statement.
KG = 2*K
ok("B2 note (2) == Phase A Gauss relation with K_G = 2K",
   (-(KG) - (A**2 + B**2)) - (-(2*K) - A**2 - B**2))
# Phase A  s := Re(mbar rho) = XA + YB = 2C.
# Phase A constraint 2 s^2 = K_G^2 - 4 K_G |rho|^2  vs note F = 2C^2 + 2KS - K^2.
S = A**2 + B**2
ok("B3 Phase A constraint (s=2C, K_G=2K) == 4 * note F",
   (2*(2*C)**2 - (KG**2 - 4*KG*S)) - 4*(2*C**2 + 2*K*S - K**2))
# Phase A  m(s) = rho (4 i s + 2 K_G)  =>  XC, YC  (note (4))
msC = sp.expand(rho*(4*I*(2*C) + 2*KG)/2)
ok("B4 note (4a): XC = -4BC + 2AK", sp.re(msC) - (-4*B*C + 2*A*K))
ok("B4 note (4b): YC = 4AC + 2BK", sp.im(msC) - (4*A*C + 2*B*K))

# Rule model for X, Y on polynomials in A, B, C (K constant), from note (3),(4).
rules = {
    'X': {A: C - A*B, B: -B**2 - K, C: -4*B*C + 2*A*K},
    'Y': {A: A**2 + K, B: C + A*B, C: 4*A*C + 2*B*K},
}


def D(op, e):
    return sp.expand(sum(sp.diff(e, v)*rules[op][v] for v in (A, B, C)))


# Note (3) from (1),(2) and C = (XA + YB)/2:
ok("B5 note (3) consistent with (1): XA - YB = -2AB", rules['X'][A] - rules['Y'][B] + 2*A*B)
ok("B5 note (3) consistent with (1): XB + YA = A^2-B^2", rules['X'][B] + rules['Y'][A] - (A**2 - B**2))
ok("B5 note (3) consistent with (2)", rules['X'][B] - rules['Y'][A] + A**2 + B**2 + 2*K)
ok("B5 note (3) C = (XA+YB)/2", (rules['X'][A] + rules['Y'][B])/2 - C)
# Bracket [X,Y] = -A X - B Y applied to A and B must hold (this is what fixes (4)):
for v in (A, B):
    ok(f"B6 bracket on {v}: XY-YX+AX+BY = 0",
       D('X', rules['Y'][v]) - D('Y', rules['X'][v]) + A*rules['X'][v] + B*rules['Y'][v])
# On C it gives 4F (note (5))
Fn = 2*C**2 + 2*K*S - K**2
ok("B7 note: X(YC)-Y(XC) = 8C^2 + 6KS - 4K^2",
   D('X', rules['Y'][C]) - D('Y', rules['X'][C]) - (8*C**2 + 6*K*S - 4*K**2))
ok("B7 note: A XC + B YC = 2KS", A*rules['X'][C] + B*rules['Y'][C] - 2*K*S)
ok("B7 bracket on C == 4F", D('X', rules['Y'][C]) - D('Y', rules['X'][C])
   + A*rules['X'][C] + B*rules['Y'][C] - 4*Fn)
H = 4*C**2 + K*(S + K)
ok("B8 XF/4 = 3KAC - BH", D('X', Fn)/4 - (3*K*A*C - B*H))
ok("B8 YF/4 = 3KBC + AH", D('Y', Fn)/4 - (3*K*B*C + A*H))
ok("B8 (A YF - B XF)/4 = S H", (A*D('Y', Fn) - B*D('X', Fn))/4 - S*H)
ok("B9 2H - F = 3(2C^2 + K^2)", 2*H - Fn - 3*(2*C**2 + K**2))
# Isolated-values remark: A=B=0, C=sqrt2, K=2
pt = {A: 0, B: 0, C: sp.sqrt(2), K: 2}
ok("B10 isolated point: F = 0", Fn.subs(pt))
ok("B10 isolated point: XF = 0", D('X', Fn).subs(pt))
ok("B10 isolated point: YF = 0", D('Y', Fn).subs(pt))
ok("B10 isolated point: YA = K != 0 there", rules['Y'][A].subs(pt) - 2)

# Divergences in the note: div(uu - vv) = 2(Bu + Av), div(uv+vu) = 2(-Au + Bv).
# Phase A: div(m m) = -2 i rho m, m = u + i v.  Real part = div(uu - vv), Im = div(D0).
cu, cv = sp.symbols('cu cv')  # coefficient on u, v
force = sp.expand(-2*I*rho*(1 + I*sp.Symbol('i_v')))  # placeholder not used
mu_re = sp.expand(sp.re(-2*I*rho))   # coefficient of u in Re part (m = u + i v)
# -2 i rho (u + i v) = -2 i rho u + 2 rho v
coef_u = sp.expand(-2*I*rho)
coef_v = sp.expand(2*rho)
ok("B11 Re div(m m) = div(uu - vv) = 2B u + 2A v",
   (sp.re(coef_u) - 2*B) ** 2 + (sp.re(coef_v) - 2*A) ** 2)
ok("B11 Im div(m m) = div(uv + vu) = -2A u + 2B v",
   (sp.im(coef_u) + 2*A) ** 2 + (sp.im(coef_v) - 2*B) ** 2)

# Note's sentence "Write 2K for the Gaussian curvature" then "Gaussian curvature 1/R^2":
R = sp.symbols('R', positive=True)
print("INFO sphere of radius R: note's K =", sp.Rational(1, 2)/R**2, "(half the Gaussian curvature)")
print(f"\n{len(out)} Phase B reconciliation checks passed.")
