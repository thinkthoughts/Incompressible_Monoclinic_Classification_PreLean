"""Local algebra of the three review questions, using manuscript inputs."""
import sympy as s


def equal(a, b):
    if s.cancel(a-b) != 0:
        raise ValueError((a,b))


# C1. At g=0 the directional derivative of L includes 6 beta h Kpsi.
b, h, g, l = s.symbols('b h g l')
L = b**2+6*b*g+1-(3*h+l)**2
K = (h*L.diff(g)-g*L.diff(h))*b + L.diff(b)*(-(3*h+2*l)*g-(4*h+2*l)*b)
ends = []
for sign in (1,-1):
    at = {h:sign,g:0}
    R = s.resultant(L.subs(at),K.subs(at),b)
    equal(R,4*(l+2*sign)**2*(l+4*sign)**2*(2*l+sign)**2)
    ends.append(R)
equal(s.gcd(*ends),4)
x,c,t = s.symbols('x c t')
equal(s.diff(-((1+c*c)*x-c*c)/(c*t*(1-x)),x),-1/(c*t*(1-x)**2))
print('C1 endpoint gcd and angular obstruction PASS')

# C2. Row differentiation modulo the radial Codazzi curl.
R, m = s.symbols('R m')
A = s.Matrix([[0,1],[(m+R-1)/R**2,1-3/R]])
def derivative(row):
    return (row.diff(R)+row*A).applyfunc(s.cancel)


B = s.Matrix([[2*R+m,2*R**2]])
dB = derivative(B)-B
P = (R**2*(derivative(dB)-dB)+(3*R-R**2)*dB+(1-R-m)*B).applyfunc(s.factor)
equal(P[0],-R*(2*m*R-m+2*R-2))
equal(P[1],-2*R**2*(m+R-1))
F = P.col_join(derivative(P)).det().expand()
equal(s.gcd(s.Poly(F,m,domain='QQ(R)'),s.Poly(P[1]*F.diff(R),m,domain='QQ(R)')).monic().as_expr(),m)
v,w,a,d = s.symbols('v w a d')
equal((w*s.eye(2)/2+v*s.Matrix([[a,d],[d,-a]])).det(),w*w/4-v*v*(a*a+d*d))
print('C2 shape determinant and radial operator gcd PASS')

# C3. Two germs with identical projected crossing but distinct last readings.
z,u,p,Q = s.symbols('z u p Q')
for sign in (1,-1):
    equal((z*w-u).subs({u:sign*z,w:sign}),0)
    equal((u*u-z*z).subs(u,sign*z),0)
# K leading system in independent U_r,V_0 directions.
M = s.Matrix([[1,p-3*u],[0,-p/2]])
equal(M.det(),-p/2)
equal((M.inv()*s.Matrix([0,Q]))[1],-2*Q/p)
equal((-3*b*x*(x+16*b*b))/(b*x*(x+16*b*b)),-3)
print('C3 graph separation and conditional K coefficients PASS')
