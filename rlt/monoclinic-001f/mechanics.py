"""Exact calculations in local orthonormal bases. No upstream computation imports."""
import json
from pathlib import Path
import sympy as s

I = s.eye(3)
e, h, k = I.columnspace()
R, r = s.symbols("R r", positive=True)
X, Y, Z, K, d, a, b, c, g, t, delta = s.symbols('X Y Z K d a b c g t delta', real=True)
results = {}


def same(left, right):
    diff = s.simplify(left-right)
    if diff != 0*left:
        raise ValueError(diff)


def test(name, value):
    if not value:
        raise ValueError(name)
    results[name] = True


def gradient(outputs, coords, src=I, dst=I):
    return (dst*s.Matrix(outputs).jacobian(coords)*src.inv()).applyfunc(s.simplify)


def cyl(radius):
    return s.diag(1,radius,1)


# Independent signs allowed in the polynomial/rational identities below.
A, M, E, alpha, beta = s.symbols('A M E alpha beta', real=True, nonzero=True)
L = s.Matrix(3,3,s.symbols('l:9'))
q1 = s.sqrt(2*alpha*X+d)
q3 = s.sqrt(A*R**2+c)
F = [gradient(L*s.Matrix([X,Y,Z])+s.Matrix([a,b,c]),(X,Y,Z)),
     gradient([q1,beta*Y,Z/(alpha*beta)+g*Y],(X,Y,Z),I,cyl(q1)),
     gradient([alpha*R**2/2,beta*Y,Z/(alpha*beta)+g*Y],(R,Y,Z),cyl(R)),
     gradient([q3,t*Y+delta*Z,a*Y+b*Z],(R,Y,Z),cyl(R),cyl(q3))]
# F4 in Q-transported axes. Orientation of these axes contributes det Q.
for eps in (-1,1):
    radius = (eps*R**3+c)**s.Rational(1,3)
    sphere = s.diag(radius.diff(R),radius/R,radius/R)
    same(eps*sphere.det(),s.Integer(1))
    # A sphere has shape eigenvalues of equal magnitude 1/r.
    same(s.diff((radius/R)**3,R),-3*c/R**4)
    same(s.diag(1/r,1/r).det(),1/r**2)
    F.append(sphere)
F.append(gradient([A*R,M*Y+K*s.log(R/r),E*Z],(R,Y,Z),cyl(R),cyl(A*R)))
for matrix, target in zip(F,[L.det(),1,1,A*(t*b-delta*a),-1,1,A**2*M*E],strict=True):
    same(matrix.det(),target)
results['gradients'] = {key:str(value) for key,value in
                        zip(['F0','F1','F2','F3','F4-','F4+','F5'],F)}
u = s.symbols('u',positive=True)
same(F[3].subs({c:0,A:u**2,a:0,delta:0,t:M,b:E}),F[-1].subs({A:u,K:0}))
for sign in (-1,1):
    cart = s.Matrix([u*R*s.cos(sign*Y),u*R*s.sin(sign*Y),sign*Z/u**2])
    same(cart,s.diag(u,sign*u,sign/u**2)*s.Matrix([R*s.cos(Y),R*s.sin(Y),Z]))
test('wrong F3 volume',F[3].det().subs({A:1,t:2,b:1,delta:1,a:0})==2)
test('wrong F5 volume',F[-1].det().subs({A:1,M:2,E:1})==2)
test('negative A valid F3',F[3].det().subs({A:-1,t:-1,b:1,delta:0,a:0})==1)
test('negative ME factors valid',F[-1].det().subs({A:1,M:-2,E:-s.Rational(1,2)})==1)

# Geometry at regular points. Orient both bases with first axis normal
# for plane and shell blocks. The third axis is normal for polar blocks.
D = s.diag(2,2,s.Rational(1,4))
shear = I+e*h.T
bend = F[1].subs({alpha:1,beta:1,g:1,d:2,X:1})
opening = F[2].subs({alpha:1,beta:1,g:1,R:2})
tube = F[3].subs({A:1,c:3,t:2,b:1,a:1,delta:1,R:1})
spiral = F[-1].subs({A:1,M:2,K:1,E:s.Rational(1,2)})
plain = spiral-h*e.T
cases = [shear,s.diag(2,1,s.Rational(1,2)),D,D,I,I,I,bend,opening,tube,None,spiral,plain]
rows = json.loads(Path('../monoclinic-001d/freeze.json').read_text())['table10']
records = []
q = s.Rational(3,5)
for idx, (row,J) in enumerate(zip(rows,cases,strict=True),1):
    family,layout = row[:2]
    record = dict(row=idx,family=family,layout=layout)
    records.append(record)
    if J is None:
        test('F4 exclusion recorded',layout=='None' and idx==11)
        record['scope'] = 'conditional on regular-layer proposition'
        continue
    same(J.det(),s.Integer(1))
    normal = k if layout in ('Q','Uniform') else e
    first,second = (e,h) if normal==k else (h,k)
    N = [first,q*first+s.Rational(4,5)*second]
    m = J.inv().T*normal
    x,y = [J*n for n in N]
    same(x.cross(y),s.Rational(4,5)*m)
    B = J*J.T
    S = lambda x,y: x*y.T+y*x.T
    channels = [2*B,-2*B.inv(),2*x*x.T,2*S(x,B*x),2*y*y.T,2*S(y,B*y),q*S(x,y),s.zeros(3)]
    if layout!='Uniform':
        for T in channels:
            same(m.cross(T*m),s.zeros(3,1))
    # W = y1 + y4 + y8 + y9*y6, including the zero ninth channel.
    T = channels[0]+channels[2]+channels[6]+q**2*channels[4]+y.dot(y)*channels[7]
    radial = T[0,0]-T[1,1]
    angular = 2*T[0,1] if layout=='Q' else 0
    record.update(F=str(J),a1=str(x),a2=str(y),face=str(m),stress=str(T),
                  force_at_unit_radius_if_frozen=str([radial,angular,0])
                  if idx in (3,4,6,7,12,13) else 'see profile equations')
results['synthetic'] = records
same(spiral*e,e+h)
same(spiral.inv().T*e,e)
test('F5 tilted radius fails shell stress', (spiral*spiral.T)[0,1]==1)
test('F5 polar inclination changes', (spiral*e).cross(e)!=s.zeros(3,1))

# Cartesian divergence in a rotating basis via chain rule. Coefficients
# depend on physical radius. Keep the mixed derivative for controls.
theta = s.symbols('theta', real=True)
rot = s.rot_axis3(-theta)
rr,tt,zz,rt,tz = [s.Function(n)(r) for n in ('rr','tt','zz','rt','tz')]
T = s.Matrix([[rr,rt,0],[rt,tt,tz],[0,tz,zz]])
cart = rot*T*rot.T
force = rot.T*(cart.diff(r)*rot[:,0]+cart.diff(theta)*rot[:,1]/r)
same(force,s.Matrix([rr.diff(r)+(rr-tt)/r,rt.diff(r)+2*rt/r,0]))
same((T.subs(rt,0)).diff(r)*e,rr.diff(r)*e)
p = rr+s.Integral((rr-tt)/r,r)
same(p.diff(r),rr.diff(r)+(rr-tt)/r)
aa,bb = s.symbols('aa bb')
polar = aa*s.log(r)+2*bb*theta
same(polar.diff(r)*e+polar.diff(theta)*h/r,aa*e/r+2*bb*h/r)
same(polar.subs(theta,theta+2*s.pi)-polar,4*s.pi*bb)
# W=y4, u=(er+etheta)/sqrt(2). Dropping the mixed factor leaves 1/r.
same((2*bb/r-bb/r).subs(bb,1),1/r)
# Wrong rigid Q restoration: W=y9*y4 and q=Z on 0<Z<1.
same((2*Z**2/r).diff(Z),4*Z/r)
# F5 with a forbidden R pair. W=y1*y9.
# I1 is constant; q(R)=R locally. T=2r^2 B for A=1.
swirl = 2*r**2*(spiral*spiral.T)[0,1]
az = swirl.diff(r)+2*swirl/r
same((r*az).diff(r)/r,s.Integer(16))
results['exact'] = dict(shell=str(p),polar=str(polar),period='4*pi*bb',
                        wrong_Q_curl_theta='4*Z/r',wrong_R_curl_z='16')
print(json.dumps(results,indent=2,sort_keys=True))
