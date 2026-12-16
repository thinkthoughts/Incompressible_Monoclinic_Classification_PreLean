"""Exact checks for the leaf obstructions; requires only SymPy."""
import sympy as s


def check_harmonic_modes():
    r = s.symbols("r", positive=True)
    for eps in [-1, 1]:
        for mode, f, coefficient in [
            (0, s.exp(eps*r), 1+eps/r),
            (1, s.exp(eps*r)*(eps-1/r), eps**3),
        ]:
            lap = s.diff(f, r, 2)+s.diff(f, r)/r-mode**2*f/r**2
            assert s.simplify(lap - coefficient*s.exp(eps*r)) == 0


def check_curl_elimination():
    M, M1, M2, r1, v1, cb, cb_dot, drift_anti = s.symbols(
        "M M1 M2 r1 v1 cb cb_dot drift_anti")
    rho, v, w = s.symbols("rho v w", positive=True)
    # cb, cb_dot, drift_anti represent conjugate c, D(conjugate c), d - bar(d).
    v2 = r1*v1 + 3*v1**2/v + rho*v**3/2*(
        2*w*cb + v*(cb_dot + drift_anti*cb))
    raw = 2*M*v2 + (3*M1-2*M*r1)*v1 + v*(M2-r1*M1)
    reduced = 6*M*v1**2/v + 3*M1*v1 + v*(M2-r1*M1)
    difference = rho*v**3*M*(2*w*cb+v*(cb_dot+drift_anti*cb))
    assert s.expand(raw-reduced-difference) == 0
    amp, amp_dot, omega, im_d = s.symbols(
        "amp amp_dot omega im_d", real=True)
    # At a point rotate c and its derivative together until c is real;
    # M*bar(c) and M*D(bar(c)) are invariant under this point evaluation.
    term = difference.subs({M:-2*rho*amp, cb:amp,
                            cb_dot:amp_dot-s.I*amp*omega,
                            drift_anti:2*s.I*im_d})
    assert s.simplify(s.im(term) - 2*rho**2*v**4*amp**2*(omega-2*im_d)) == 0


def check_meridian():
    c, j, P, k = s.symbols("c j P k")
    f = k-2*c
    xp = (4*c-2*k)*P+(2*k-3*c)*j
    yp = P**2+j*P+f*(k-3*c)

    def theta_derivative(F):
        return -j*s.diff(F, c)+c*s.diff(F, j)

    def X(F):
        return P*theta_derivative(F)+xp*s.diff(F, P)

    def Y(F):
        return f*theta_derivative(F)+yp*s.diff(F, P)

    def circle(F):
        return s.rem(s.expand(F), j**2+c**2-1, j).expand()

    # Check XP, YP independently from conservation and commutation in
    # meridian arclength variables, before multiplying by R.
    R, p = s.symbols("R p", nonzero=True)
    div_u = (k-c)/R
    N_theta = f/R

    def U0(F):
        return c*s.diff(F, R)+p*theta_derivative(F)

    def N0(F):
        return -j*s.diff(F, R)+N_theta*theta_derivative(F)

    Up = N0(div_u) - p*div_u - N_theta*p
    Np = U0(N_theta) + p**2 + N_theta**2
    assert circle((R*(c*p+R*Up)).subs(p, P/R)-xp) == 0
    assert circle((R*(-j*p+R*Np)).subs(p, P/R)-yp) == 0
    Q = circle(X(yp)-Y(xp)-(j-P)*xp-(3*c-k)*yp)
    expected = (972*(2*c-k)**5*(
        9*c**4*k**2-216*c**3*k**3+48*c**3*k
        +206*c**2*k**4+450*c**2*k**2+64*c**2
        -52*c*k**5-388*c*k**3-400*c*k
        +4*k**6+51*k**4+233*k**2))
    resultant = circle(s.resultant(Q, circle(X(Q)), P))
    assert s.expand(resultant - expected) == 0

    # Translation closure [U,N]p = -p Up - k Np.
    Up, Np = -2*k*p, p**2+k**2
    defect = s.diff(Np, p)*Up - s.diff(Up, p)*Np + p*Up + k*Np
    assert s.factor(defect - 3*k*(k**2-p**2)) == 0



def check_oblique_translation():
    x, y, m, lam = s.symbols("x y m lam", real=True)
    u = x - m*y
    vel = m*x + y
    g = 1 + m**2
    C = u*(u-1) - g*y**2
    A = (x+1)*vel
    B = 2*u+y*vel
    assert s.expand(C-((x-1)*u-y*vel)) == 0
    assert s.expand(C.subs(x,x-1)-C+2*(u-1)) == 0
    assert s.expand((x+1)*B-y*A-2*(x+1)*u) == 0
    assert s.expand(C.subs(x,x+1)-C-2*u) == 0
    TX = u*x*(2*x-1)*y
    res = s.resultant(C, TX, y)
    expected = -(1+m**2)*x**5*(x-1)*(2*x-1)**2
    assert s.factor(res-expected) == 0
    assert s.expand(C.subs(x,1)+y**2+m*y) == 0
    assert s.expand(TX.subs(x,1)-y*(1-m*y)) == 0
    mode_equation = lam**2-3*m*lam-2
    assert s.expand(B.subs({x:-1,y:lam})-mode_equation) == 0
    assert s.expand(C.subs({x:-1,y:lam})+mode_equation) == 0
    assert s.expand(C.subs({x:1+m*lam,y:lam}) + g*lam**2) == 0
    obstruction = (lam-m)**2-g
    assert s.factor(s.resultant(mode_equation,obstruction,lam)) == 1+m**2

    # Lowest power after clearing the lapse in Gauss, at each (x,y,t).
    E, p, F, Fy = s.symbols("E p F Fy", nonzero=True)
    a0, H, b0, b1, b2 = s.symbols("a0 H b0 b1 b2")
    v = F/E+a0+E*H
    w = p*(Fy-m*F)/E**2+b0/E+b1+b2*E
    rhs = E*v**3*w**2 - p**2*g*v**5/E
    assert s.factor((E**6*rhs).cancel().subs(E,0)
                    - F**3*p**2*((Fy-m*F)**2-g*F**2)) == 0

if __name__ == "__main__":
    check_harmonic_modes()
    check_curl_elimination()
    check_meridian()
    check_oblique_translation()
    print("PASS: two radial modes, curl elimination, both meridian systems, exact meridian and oblique resultants")
