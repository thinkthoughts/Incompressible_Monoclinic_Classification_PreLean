"""Exact Cartesian checks. Each argument selects one obligation."""
import sys
import sympy as sp
from sympy import Matrix, cos, sin, sqrt

x, y, z = xyz = sp.symbols('x y z', real=True)
e, h, k = sp.eye(3).columnspace()


def field(name):
    return Matrix([sp.Function(name + str(i))(*xyz) for i in range(3)])


def D(a):
    return a * a.T


def S(a, b):
    return a*b.T + b*a.T


def force(T):
    return Matrix([sum(T[i,j].diff(t) for j,t in enumerate(xyz)) for i in range(3)])


def curl(f):
    return sum((axis.cross(f.diff(t)) for axis,t in zip((e,h,k), xyz)), sp.zeros(3,1))


def grad(p):
    return Matrix([p.diff(t) for t in xyz])


def zero(*items):
    for item in items:
        residual = sp.simplify(item)
        print(residual)
        if residual != item*0:
            raise ValueError(residual)


def pair(a, b, q):
    zero(a.dot(a)-1, b.dot(b)-1, a.dot(b)-q)


a, b = field('a'), field('b')
q = sp.symbols('q', real=True)
s = sqrt(1-q*q)
r = sqrt(x*x+y*y)
u, v = Matrix([x,y,0])/r, Matrix([-y,x,0])/r
case = sys.argv[1]
print(case, 'residuals')
if case == 'B1':
    zero(curl(x*h)-k, force(S(a,b))-force(S(a,b).T))
elif case == 'B2':
    J = a.jacobian(xyz)
    zero(force(D(a))-J*a-J.trace()*a)
elif case == 'B3':
    R = D(a+b)-D(a)-D(b)-S(a,b)
    zero(R, curl(force(R)))
elif case == 'B4':
    zero(curl(grad(sp.Function('p')(*xyz))))
elif case == 'B5':
    w = q*a+s*b
    zero(D(w)-q*q*D(a)-(1-q*q)*D(b)-q*s*S(a,b),
         S(a,w)-2*q*D(a)-s*S(a,b),
         D(cos(q)*a+sin(q)*b)-cos(q)**2*D(a)-sin(q)**2*D(b)-cos(q)*sin(q)*S(a,b),
         2*D((a+b)/sqrt(2))-D(a)-D(b)-S(a,b))
elif case == 'B6':
    change = Matrix([[1,0,0],[q*q,s*s,q*s],[2*q,0,s]])
    zero(change.det()-s**3, change.subs(q,0)-sp.eye(3))
elif case == 'B7':
    pair(u,(3*u+4*v)/5,sp.Rational(3,5))
    zero(force(D(u))-u/r, (u/r).dot(u/r)-1/r**2)
    for i,j in [(5,0),(3,4),(8,4)]:
        f = force(D((i*u+j*v)/5))
        p = ((i*i-j*j)*sp.log(r)+2*i*j*sp.atan(y/x))/25
        zero(f-grad(p), curl(f))
elif case == 'B8':
    w = cos(z)*e+sin(z)*h
    pair(k,w,sp.Integer(0))
    c = curl(force(D(k+w)))
    zero(force(D(k)),force(D(w)),c-sin(z)*e+cos(z)*h,c.dot(c)-1)
elif case == 'B9':
    w = cos(x)*e+sin(x)*h
    pair(e,w,cos(x))
    zero((w-cos(x)*e)/sin(x)-h)
    for T in (D(e),D(h),S(e,h)):
        zero(curl(force(T)))
    c = curl(force(D(w)))
    zero(c+2*sin(2*x)*k,c.subs(x,sp.pi/4)+2*k)
elif case == 'B10':
    f = v/r
    t = sp.symbols('t', real=True)
    g = cos(t)*e+sin(t)*h
    integrand = f.subs(dict(zip(xyz,g))).dot(g.diff(t))
    period = sp.integrate(sp.simplify(integrand),(t,0,2*sp.pi))
    print('period',period)
    zero(force(D((u+v)/sqrt(2)))-f,curl(f),period-2*sp.pi)
else:
    raise ValueError(case)
