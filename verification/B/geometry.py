"""Check the force bridge in the actual three-dimensional coordinate metric.
Coordinates are (z,w,t), with w the independent conjugate coordinate.
The density, shift, its conjugate and the lapse are independent before
the pressure equations are imposed. All derivatives here are unscaled.
"""
import sympy as S
def check(val):
    assert S.cancel(val)==0
z,w,t=S.symbols('z w t')
y=[z,w,t]
def field(name):
    return S.Function(name)(*y)
L,b,d,J,H=map(field,["L","b","bbar","J","Jbar"])
rho=L/(J*H)
q=1/(J*H)
# null coframe (dz-b dt, dw-d dt) and the real normal form
A=S.Matrix([[1,0,-b],[0,1,-d],[0,0,L]])
g=A.T*S.Matrix([[0,q/2,0],[q/2,0,0],[0,0,1]])*A
check(g.det()+rho**2/4)
g_inv=S.simplify(g.inv())
m=S.Matrix([0,2*H,0])
n=S.Matrix([b,d,1])/L
dual=S.Matrix([1,0,0])
for entry in g*(J*m+b*n/L)-dual: check(entry)
for entry in g*n-S.Matrix([0,0,L]): check(entry)
def div(X):
    return S.cancel(sum((rho*X[i]).diff(y[i]) for i in range(3))/rho)
def accel(X):
    # Levi-Civita acceleration, lowered Christoffel formula.
    lower=S.Matrix([sum(X[i]*X[j]*(g[j,k].diff(y[i])-g[i,j].diff(y[k])/2)
                     for i in range(3) for j in range(3)) for k in range(3)])
    return (X.jacobian(y)*X+g_inv*lower).applyfunc(S.cancel)
check(rho*div(L*n)-rho.diff(t)-(rho*b).diff(z)-(rho*d).diff(w))
force=accel(m)+div(m)*m
tangent=4*H*(L.diff(w)/(2*L)-J.diff(w)/J)
normal=-2*H*b.diff(w)/(L*J)
for entry in force-tangent*m-normal*n: check(entry)
trace=g*(-accel(n)-div(n)*n)
for entry in trace+div(L*n)*g*n/L-S.Matrix([L.diff(i) for i in y])/L:
    check(entry)
print("Direct Christoffel calculation verifies the tangential, normal and trace forces.")

# Check the real harmonic-angle alternatives directly using polar coordinates.
l,Sig=S.symbols("l Sig",positive=True)
A0,B0=S.symbols("A0 B0")
Z=S.symbols("Z",positive=True)
P=S.I*A0+B0/S.sqrt(Z)
check(Z*P.diff(Z)+P/2-S.I*A0/2)
for sign in (-1,1):
    def lap(f,j):
        return f.diff(l,2)+f.diff(l)/l-j**2*f/l**2
    c=S.exp(sign*l)
    check(lap(c,0)/c-1-sign/l)
    assert S.limit(S.cancel(lap(c*(sign-1/l),1)/c),l,S.oo)==sign
    # d log rho = e + *d theta for rho=exp(sign*l)/l
    check(S.diff(S.log(c/l),l)-sign+1/l)
    # Verify Vekua in polar coordinates, with the constant phase for sign -1.
    phi=S.symbols("phi", real=True)
    F=S.sqrt(c/l)*S.exp(-S.I*phi/2)*(1 if sign==1 else S.I)
    test=2*S.exp(S.I*phi)*(F.diff(l)+S.I*F.diff(phi)/l)-S.conjugate(F)
    assert S.simplify(test)==0
a,B=S.symbols("a B",real=True)
check((S.exp(a)*(A0+B*B0)).diff(a,2)+(S.exp(a)*(A0+B*B0)).diff(B,2)-S.exp(a)*(A0+B*B0))
print("Both radial signs, the harmonic modes and the radial flux profile agree.")
# A control outside the theorem's hypothesis on the flux.
F=S.exp(a/2)+S.I*S.exp(-a/2)
check(2*F.diff(a)-S.conjugate(F))
phase=S.conjugate(F)/F
assert S.simplify(S.diff(S.log(phase),a,2).subs(a,S.log(2)))!=0
print("Control: the linear equation alone allows nonharmonic phase.")
