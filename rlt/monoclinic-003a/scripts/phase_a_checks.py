#!/usr/bin/env python3
"""RLT-MONOCLINIC-003A Phase A: independent symbolic checks.

Written from Evans's manuscript (paper/appendices/A.tex, paper/sections/05_frame.tex,
paper/sections/06_geometry.tex) only, before any rlt/ solution file was opened.

Run:  python3 -I rlt/monoclinic-003a/scripts/phase_a_checks.py
Every check prints PASS or raises AssertionError.  Exit code 0 means all passed.
"""
import sympy as sp

I = sp.I
results = []


def check(name, expr):
    e = sp.simplify(sp.expand(expr))
    assert e == 0, f"{name}: residual {e}"
    results.append(name)
    print("PASS", name, flush=True)


import random
random.seed(3)


def check_num(name, expr, funcs, pts, trials=4):
    """Exact identity in arbitrary functions checked by substituting random concrete
    functions (polynomial-trigonometric, random rational coefficients) and evaluating
    at random points to 40 digits.  funcs: dict Function-application -> list of vars."""
    worst = 0
    for _ in range(trials):
        sub = {}
        for fa, vs in funcs.items():
            cs = [sp.Rational(random.randint(-9, 9), random.randint(1, 5)) for _ in range(6)]
            v0 = vs[0]; v1 = vs[1] if len(vs) > 1 else vs[0]; v2 = vs[-1]
            sub[fa] = (cs[0] + cs[1]*v0 + cs[2]*v1**2 + cs[3]*sp.sin(v2) + cs[4]*v0*v1
                       + cs[5]*sp.cos(v1 + v2))
        ex = expr.subs(sub).doit()
        for _ in range(2):
            pt = {p: sp.Rational(random.randint(11, 59), 97) for p in pts}
            val = abs(sp.N(ex.subs(pt), 40))
            worst = max(worst, val)
    assert worst < sp.Float('1e-25'), f"{name}: residual {worst}"
    results.append(name)
    print("PASS", name, f"(numeric-exact, {trials} random instances, max |res| = {sp.N(worst,3)})", flush=True)


# ---------------------------------------------------------------------------
# A1. Ambient divergence of m (x) m for a frame tangent to concentric spheres.
# ---------------------------------------------------------------------------
r, th, ph = sp.symbols('r theta phi', positive=True)
beta = sp.Function('beta')(r, th, ph)  # arbitrary rotation angle of the tangent pair
q = (r, th, ph)
X = sp.Matrix([r*sp.sin(th)*sp.cos(ph), r*sp.sin(th)*sp.sin(ph), r*sp.cos(th)])
J = X.jacobian(q)                 # dX/dq
Jinv = None  # set below analytically
er = sp.Matrix([sp.sin(th)*sp.cos(ph), sp.sin(th)*sp.sin(ph), sp.cos(th)])
eth = sp.Matrix([sp.cos(th)*sp.cos(ph), sp.cos(th)*sp.sin(ph), -sp.sin(th)])
eph = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0])
u = sp.cos(beta)*eth + sp.sin(beta)*eph
v = -sp.sin(beta)*eth + sp.cos(beta)*eph
n = er
m = u + I*v
Jinv = sp.Matrix.vstack(er.T, eth.T/r, eph.T/(r*sp.sin(th)))
assert sp.simplify(Jinv*J - sp.eye(3)) == sp.zeros(3)


def dcart(f, j):
    """Cartesian derivative d f / d x_j of a scalar expressed in (r,theta,phi)."""
    return sum(sp.diff(f, q[i])*Jinv[i, j] for i in range(3))


def div_tensor(T):
    return sp.Matrix([sum(dcart(T[i, j], j) for j in range(3)) for i in range(3)])


def dirderiv(w, a):
    """(nabla_a w) for vector fields given in Cartesian components."""
    return sp.Matrix([sum(a[j]*dcart(w[i], j) for j in range(3)) for i in range(3)])


T = m*m.T
F = div_tensor(T)
FB = {beta: [r, th, ph]}
PT = [r, th, ph]
check_num("A1a normal component of Div(m(x)m) vanishes", (F.T*n)[0], FB, PT)
check_num("A1b Div(m(x)m) . m = 0 (force is a multiple of m)", (F.T*m)[0], FB, PT)
omega_u = (dirderiv(u, u).T*v)[0]
omega_v = (dirderiv(u, v).T*v)[0]
omega_n = (dirderiv(u, n).T*v)[0]
omega_m = omega_u + I*omega_v
mbar = u - I*v
check_num("A1c Div(m(x)m) = -2 i omega(m) m  (pairing with conj m)",
      (F.T*mbar)[0] - (-2*I*omega_m)*2, FB, PT)
check_num("A1d nabla_n u has no normal part (radial lines straight)",
      (dirderiv(u, n).T*n)[0], FB, PT)
# Ambient force 1-form in coordinates (dr, dtheta, dphi)
# The trace stress U+V = I - n(x)n has Div = -(2/r) n, a gradient of -2 log r.
Ttr = u*u.T + v*v.T
_d = div_tensor(Ttr) + 2*er/r
check_num("A1e Div(U+V) = -(2/r) e_r", sum(c**2 for c in _d), FB, PT)

# ---------------------------------------------------------------------------
# A1'. Near-example: standard frame u=e_theta, v=e_phi (beta = 0).
# ---------------------------------------------------------------------------
sub0 = {beta: 0}
U0 = eth*eth.T
V0 = eph*eph.T
D00 = eth*eph.T + eph*eth.T


def oneform(Tt):
    G = div_tensor(Tt)
    return [sp.simplify((G.T*er)[0]), sp.simplify((G.T*eth)[0]*r), sp.simplify((G.T*eph)[0]*r*sp.sin(th))]


fU, fV, fD = oneform(U0), oneform(V0), oneform(D00)
pU = -sp.log(r) + sp.log(sp.sin(th))
pV = -sp.log(r) - sp.log(sp.sin(th))
check("A1f Div(e_th e_th) = grad(-log r + log sin th)",
      sum((fU[i] - sp.diff(pU, q[i]))**2 for i in range(3)))
check("A1g Div(e_ph e_ph) = grad(-log r - log sin th)",
      sum((fV[i] - sp.diff(pV, q[i]))**2 for i in range(3)))
check("A1h mixed force one-form = 2 cos(th) dphi",
      fD[0]**2 + fD[1]**2 + (fD[2] - 2*sp.cos(th))**2)
# d(2 cos th dphi) = -2 sin th dth^dphi  != 0 on any open set
assert sp.simplify(sp.diff(fD[2], th) - sp.diff(fD[1], ph)) != 0
print("PASS A1i mixed force not closed (d = -2 sin th dth^dphi)")

# ---------------------------------------------------------------------------
# A2. Intrinsic divergence for a conformal metric, T = W (e1 + i e2)^2.
# ---------------------------------------------------------------------------
x, y = sp.symbols('x y', real=True)
sig = sp.Function('sigma')(x, y)
P = sp.Function('P')(x, y)
Q = sp.Function('Q')(x, y)
W = P + I*Q
coords = (x, y)
g = sp.diag(sp.exp(2*sig), sp.exp(2*sig))
ginv = g.inv()
Gam = [[[sum(ginv[a, d]*(sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b])
                          - sp.diff(g[b, c], coords[d])) for d in range(2))/2
         for c in range(2)] for b in range(2)] for a in range(2)]
# (e1+ie2)^2 with e1 = e^{-s} d_x, e2 = e^{-s} d_y : contravariant components
E = sp.Matrix([sp.exp(-sig), I*sp.exp(-sig)])
Tup = W*(E*E.T)


def divup(Tu):
    out = []
    for b in range(2):
        s = 0
        for a in range(2):
            s += sp.diff(Tu[a, b], coords[a])
            for c in range(2):
                s += Gam[a][a][c]*Tu[c, b] + Gam[b][a][c]*Tu[a, c]
        out.append(s)
    return sp.Matrix(out)


divT = divup(Tup)
flat = g*divT  # lower the index: covector components (dx, dy)
D = lambda f: sp.diff(f, x) + I*sp.diff(f, y)
target = (D(W) + 2*W*D(sig))
check("A2a (div_g T)^flat_x = DW + 2 W D sigma", flat[0] - target)
check("A2b (div_g T)^flat_y = i (DW + 2 W D sigma)", flat[1] - I*target)

# ---------------------------------------------------------------------------
# A3. Closedness and the constant-curvature reduction (Wirtinger, formal z, zb).
# ---------------------------------------------------------------------------
z, zb = sp.symbols('z zb')
Wz = sp.Function('W')(z, zb)
s_ = sp.Function('s')(z, zb)
# closed  <=>  d/dzb ( W_zb + 2 s_zb W ) = 0   (1-form is 2(W_zb + 2 s_zb W) dz)
clo = sp.diff(sp.diff(Wz, zb) + 2*sp.diff(s_, zb)*Wz, zb)
red = sp.exp(-s_)*sp.diff(sp.exp(s_)*Wz, zb, 2)
check("A3a clo - e^{-s} d_zb^2(e^s W) = (s_zbzb - s_zb^2) W",
      clo - red - (sp.diff(s_, zb, 2) - sp.diff(s_, zb)**2)*Wz)
R, c0 = sp.symbols('R c0', positive=True)
for name, conf in [("sphere", 2*R/(1 + z*zb)), ("hyperbolic disk", 2*R/(1 - z*zb)),
                   ("plane", c0)]:
    sv = sp.log(conf)
    check(f"A3b {name}: s_zbzb = s_zb^2 (so closedness <=> d_zb^2(e^s W)=0)",
          sp.diff(sv, zb, 2) - sp.diff(sv, zb)**2)
    # curvature K = -e^{-2s} Delta s = -4 e^{-2s} s_{z zb}
    K = sp.simplify(-4*sp.exp(-2*sv)*sp.diff(sv, z, zb))
    print(f"      {name}: K = {K}")

# ---------------------------------------------------------------------------
# A4. Moving-frame identities on a constant-curvature conformal chart.
#     m = e^{i b}(e1 + i e2) acts on functions as 2 e^{i b} e^{-s} d_zb.
# ---------------------------------------------------------------------------
bb = sp.Function('b')(x, y)
for name, sv, Kval in [("sphere", sp.log(2*R/(1 + x**2 + y**2)), 1/R**2),
                       ("hyperbolic", sp.log(2*R/(1 - x**2 - y**2)), -1/R**2)]:
    es = sp.exp(sv)

    def mop(f):
        return sp.exp(I*bb)/es*(sp.diff(f, x) + I*sp.diff(f, y))

    def mbop(f):
        return sp.exp(-I*bb)/es*(sp.diff(f, x) - I*sp.diff(f, y))
    # Levi-Civita connection form of the rotated frame: omega(X) = <nabla_X u, v>.
    # For e1 = e^{-s} d_x: omega0 = -s_y dx + s_x dy ; rotation by b: omega = omega0 + db
    # (sign fixed by A1c-style check below).  omega(m) = omega(u) + i omega(v).
    # components of m in (d_x, d_y):
    mx, my = sp.exp(I*bb)/es, I*sp.exp(I*bb)/es
    om_x = -sp.diff(sv, y) - sp.diff(bb, x)
    om_y = sp.diff(sv, x) - sp.diff(bb, y)
    rho = mx*om_x + my*om_y
    rhob = sp.conjugate(rho).subs({sp.conjugate(bb): bb, sp.conjugate(sv): sv})
    rhob = sp.exp(-I*bb)/es*(om_x) - I*sp.exp(-I*bb)/es*om_y
    f = sp.Function('f')(x, y)
    # commutator identity [m, mbar] f = i rho mbar f + i rhob m f
    FF = {bb: [x, y], f: [x, y]}
    check_num(f"A4a {name}: [m,mbar] = i rho mbar + i rhob m",
          mop(mbop(f)) - mbop(mop(f)) - (I*rho*mbop(f) + I*rhob*mop(f)), FF, [x, y, R])
    # Gauss: Im(mbar rho) = -K - |rho|^2   i.e. (mbar rho - m rhob)/(2i) = -K - rho rhob
    check_num(f"A4b {name}: Im(mbar rho) = -K - |rho|^2",
          (mbop(rho) - mop(rhob))/(2*I) + Kval + rho*rhob, {bb: [x, y]}, [x, y, R])
    # force: div(m (x) m) = -2 i rho m ; closedness on the leaf <=> m(rho) = i rho^2.
    # Cross-check against A2/A3: W = e^{2ib}, closedness = d_zb(W_zb + 2 s_zb W) = 0.
    Wb = sp.exp(2*I*bb)
    dzb = lambda h: (sp.diff(h, x) + I*sp.diff(h, y))/2
    clo2 = dzb(dzb(Wb) + 2*dzb(sv)*Wb)
    # claim: clo2 is a nonzero multiple of (m(rho) - i rho^2)
    # claimed exact relation:  clo2 = -(1/2) i e^{2 s} e^{i b} ... determined numerically below
    lam = sp.symbols('lam')
    cand = -I*es**2/2  # from d(c phi) = (psi(m)/2) conj(phi)^phi, phi = e^{ib} e^s dz
    check_num(f"A4c {name}: d_zb(W_zb+2 s_zb W) = (-i e^{{2s}}/2)(m(rho) - i rho^2), W=e^{{2ib}}",
              clo2 - cand*(mop(rho) - I*rho**2), {bb: [x, y]}, [x, y, R])

# ---------------------------------------------------------------------------
# A5. Algebraic elimination (pure algebra of the derivation in INDEPENDENT-DERIVATION.md).
#     Unknowns at a point: rho (complex), s (real), K (real const).
#     Rules:  m(rho) = i rho^2,  mbar(rho) = A = s - i(K+|rho|^2),
#             m(rhob) = conj(A),  m(s) = rho(4 i s + 2K)   [derived],  mbar(s) = conj.
# ---------------------------------------------------------------------------
rh, rhb, s, Kc = sp.symbols('rho rhob s K')
kap = Kc + rh*rhb
A_ = s - I*kap
Ab = s + I*kap
m_rho, mb_rho = I*rh**2, A_
m_rhob, mb_rhob = Ab, -I*rhb**2


def m_of(expr, m_s):
    return (sp.diff(expr, rh)*m_rho + sp.diff(expr, rhb)*m_rhob + sp.diff(expr, s)*m_s)


def mb_of(expr, mb_s):
    return (sp.diff(expr, rh)*mb_rho + sp.diff(expr, rhb)*mb_rhob + sp.diff(expr, s)*mb_s)


# Step 1: from commutator on rho: m(A) = 3 i rho A - |rho|^2 rho ; with A = s - i kappa,
# solve for m(s):
ms = sp.symbols('ms')
eq = sp.Eq(m_of(A_, ms), 3*I*rh*A_ - rh*rhb*rh)
ms_sol = sp.solve(eq, ms)[0]
check("A5a m(s) = rho(4 i s + 2K)", ms_sol - rh*(4*I*s + 2*Kc))
m_s = rh*(4*I*s + 2*Kc)
mb_s = rhb*(-4*I*s + 2*Kc)
# Step 2: commutator on s:  m(mbar s) - mbar(m s) = i rho mbar s + i rhob m s
lhs = m_of(mb_s, m_s) - mb_of(m_s, mb_s)
rhs = I*rh*mb_s + I*rhb*m_s
constraint = sp.expand((lhs - rhs)/(-8*I))
check("A5b constraint  s^2 - K^2/2 + 2 K |rho|^2 = 0", constraint - (s**2 - Kc**2/2 + 2*Kc*rh*rhb))
# Step 3: apply m to the constraint
c2 = sp.expand(m_of(constraint, m_s))
# c2 = rho * ( ... ) ; solve real and imaginary parts with rho rhob = t real, s real
c2r = sp.expand(c2/rh)
t = sp.symbols('t', nonnegative=True)
sr, Kr = sp.symbols('s_r K_r', real=True)
c2t = sp.expand(c2r.subs(rh*rhb, t).subs({rhb: t/rh}).subs({s: sr, Kc: Kr}))
c2t = sp.simplify(c2t)
print("      m(constraint)/rho =", c2t)
re_, im_ = sp.re(c2t), sp.im(c2t)
sol = sp.solve([re_, im_, sp.expand(constraint.subs(rh*rhb, t).subs({s: sr, Kc: Kr}))],
               [sr, Kr, t], dict=True)
print("      real solutions (s, K, |rho|^2):", sol)
assert all(sp.simplify(sl.get(Kr, Kr)) == 0 for sl in sol), "nonzero K survived"
results.append("A5c elimination forces K = 0")
print("PASS A5c elimination forces K = 0 (either sign excluded)")


# ---------------------------------------------------------------------------
# A6. Positive and negative controls for the leafwise equation m(rho) = i rho^2.
#     Plane, frame Q (W = zbar/z, i.e. b = -arg z): equation holds, constraint s=0.
#     Sphere, same angle function b = -arg z in stereographic chart: equation fails.
# ---------------------------------------------------------------------------
for name, sv, expect_zero in [("plane Q frame", sp.Integer(0), True),
                              ("sphere with Q angle", sp.log(2/(1 + x**2 + y**2)), False),
                              ("plane P frame b = const", sp.Integer(0), True)]:
    es = sp.exp(sv)
    bq = -sp.atan2(y, x) if "Q" in name else sp.Rational(3, 7)
    mx, my = sp.exp(I*bq)/es, I*sp.exp(I*bq)/es
    om_x = -sp.diff(sv, y) - sp.diff(bq, x)
    om_y = sp.diff(sv, x) - sp.diff(bq, y)
    rho = mx*om_x + my*om_y
    mrho = sp.exp(I*bq)/es*(sp.diff(rho, x) + I*sp.diff(rho, y))
    res = sp.simplify(mrho - I*rho**2)
    if expect_zero:
        check(f"A6 {name}: m(rho) - i rho^2 = 0", res)
    else:
        val = sp.N(res.subs({x: sp.Rational(1, 3), y: sp.Rational(1, 5)}), 30)
        assert abs(val) > 1e-6, f"{name}: unexpectedly closed"
        results.append(f"A6 {name}: equation fails (negative control)")
        print(f"PASS A6 {name}: m(rho) - i rho^2 = {val} != 0 (negative control)")

print(f"\n{len(results)} Phase A checks passed.")
