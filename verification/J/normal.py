"""Relative equations on the whole marked triangular family, in characteristic zero."""
from triangular import *
stack=sp.Matrix.vstack
def ex(A):return A.applyfunc(sp.expand)
def check(A):assert not any(ex(A)),ex(A)
def jac(funcs):
    return evals([f.diff(z) for f in funcs for z in coords[:23]]).reshape(len(funcs),23)
def line(j):return sp.eye(23)[j,:]
ph=[0,1,1,1,0,0,1,0,0]+[1,0,0,0,1,1,0,1,1]+[0,1,0,1,0]
Dph=sp.diag(*[I**j for j in ph])
T0=ex(Dph.inv()*T)
read=stack((line(0)-line(4)-line(1)-line(3))/2,line(2)+line(5),line(8),line(10),line(17))
pull=ex((read*T0).inv()*read)
idx=[i for i in range(23) if i not in [0,2,8,10,17]]
C=sp.eye(23)[:,idx]
C[0,:]=C[4,:]+C[1,:]+C[3,:]
C[2,:]=-C[5,:]
check(read*C)
R0=ex((sp.eye(23)-T0*pull)[idx,:])
check(R0*C-sp.eye(18));check(R0*T0)
JP,JM,JV=[ex(Dph.inv()*A*Dph) for A in (jac(h0)+I*jac(h1)-2*a*Es,jac(h0)-I*jac(h1),I*jac(V))]
P,Q,W=[ex(R0*G*C) for G in (JP,JM,JV)]
check(W*W);assert not W.free_symbols
check(evals(L0)-sp.Matrix([3*a,-3*I*a]))
check(evals(G0))
check(evals([brackets[0,2][2],brackets[1,2][2]])-sp.Matrix([a,-I*a]))
check(evals([dm,dn,t,jr,ji]))
# The two multipliers differ from -KJ/2 only by t times first readings.
for f in (2*dm+kr*jr-ki*ji,2*dn+kr*ji+ki*jr):
    assert not f.rem(t)
    assert all(sum(m)==sum(m[:9])==1 for m in f.quo(t))
print("Marked tangent splitting, connection residues and square-zero translation checked.")
def row(f):return ex(jac([f])*Dph*C)
tw=row(t); jp=row(jr)+I*row(ji); j0=row(jr)-I*row(ji)
b0=(line(2)-line(5))*C
d0=(line(1)+line(3))*C
e0=(line(3)-line(1))*C
F=a*a-Z/2
def px(A):return ex(A*P+F*A.diff(a))
def qx(A):return ex(A*Q)
constraint=stack(tw,jp,px(tw),qx(tw),qx(jp),px(px(tw)),px(qx(tw)),qx(qx(tw)),qx(qx(jp)),Q[0,:],Q[3,:],px(px(px(tw))))
readings=stack(d0,e0,b0,j0,px(j0)+3*a*j0,(px(e0)+2*a*e0+8*b0+2*j0)/2)
A0=stack(constraint,readings)
det0=A0.det(method='domain-ge')
assert det0==-2**21
print("Determinant of the full transverse matrix with y free:",det0)
L=ex(A0.inv(method="DM")[:,12:])
check(A0*L-stack(sp.zeros(12,6),sp.eye(6)))
check(L.diff(y)-W*L)
check(L.diff(y,2))
# Direct action of both horizontals on the six columns
physical=ex(A0*(P*L-F*L.diff(a)))
d,e,b,j,r,u=[sp.eye(6)[i,:] for i in range(6)]
rates=stack(-4*a*d,-2*a*e-8*b-2*j+2*u,-d-3*a*b-r/4,-3*a*j+r,
    10*a*d+6*Z*a*e+3*(5*Z+16*a**2)*b+(7*Z+18*a**2+4*s)*j/2
    +3*a*r/2+(-11*Z-30*a**2+4*s)*u/2,-3*a*u)
last=4*(56*Z+33*a**2)*d-12*Z*(-Z+7*a**2)*e-42*a*(-7*Z+16*a**2)*b-3*a*(-21*Z+42*a**2+4*s)*j-7*(3*a**2+8*s)*r-3*a*(25*Z-70*a**2+4*s)*u
check(physical[12:,:]-rates)
check(physical[9,:]+Z*d-s*r)
check(physical[11,:]-last)
check((Q*L)[11,:]-Z*d+s*r)
check((2*line(14)-line(16)+line(15)-2*line(11))*C*L-u)
print("Affine translation law, six rates and both obstructions checked.")
check(4*rates[2,:]+rates[3,:]+3*a*(4*b+j)+4*d)
red=sp.Matrix([0,0,-sp.Rational(1,4),1,0,0])
assert sp.expand((last*red)[0].subs(s,0)-21*a*(4*a*a-Z)/2)==0
assert last[4].subs(s,0)==-21*a**2
assert sp.cancel(F*sp.diff(a/F,a)/(a/F)+a+Z/(2*a))==0
check(rates.subs({Z:2*a**2,s:0})*(red+sp.eye(6)[:,4]*3*a)-sp.Matrix([0,0,0,0,a*a,0]))
print("Moving and nonzero stationary reductions checked.")
