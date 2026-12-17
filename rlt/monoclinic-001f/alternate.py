"""Direct Cartesian cross-checks at z-dependent opening or r-dependent opening."""
import sympy as s
import sys

x,y,z = xyz = s.symbols('x y z', real=True)
r = s.sqrt(x*x+y*y)
u = s.Matrix([x,y,0])/r
v = s.Matrix([-y,x,0])/r
w = s.Matrix([0,0,1])


def div(T):
    return sum((T[:,i].diff(a) for i,a in enumerate(xyz)),s.zeros(3,1))


def curl(f):
    J = f.jacobian(xyz)
    return s.Matrix([J[2,1]-J[1,2],J[0,2]-J[2,0],J[1,0]-J[0,1]])


def grad(p):
    return s.Matrix([p.diff(a) for a in xyz])


def check(a,b):
    if (a-b).applyfunc(s.simplify) != s.zeros(3,1):
        raise ValueError(a-b)


if sys.argv[1]=='pressure':
    a,b,c,d = s.symbols('a b c d')
    check(div(a*u*u.T+b*v*v.T+c*(u*v.T+v*u.T)),
          grad((a-b)*s.log(r)+2*c*s.atan(y/x)))
    check(div(r**2*(a*u*u.T+b*v*v.T+d*(v*w.T+w*v.T))),grad((3*a-b)*r**2/2))
    check(div(s.diag(z,z**3,z**2)),grad(z**2))
elif sys.argv[1]=='obstructions':
    check(curl(div(2*z**2*u*u.T)),4*z*v/r)
    # Current images of the three reference unit directions.
    B = sum((t*t.T for t in [u+v,2*v,w/2]),s.zeros(3))
    check(curl(div(2*r**2*B)),16*w)
else:
    raise ValueError(sys.argv)
print('RESULT PASS')
