"""Stretch matrices, exceptional parameters and radius read from the strain."""
import sympy as s
# Only the denominators indicated in the report are localized. All free
# constants, including shear components, may vanish subject to det F=1.
alpha,beta,gamma,A,C,k,d,a,b=s.symbols("alpha beta gamma A C k delta a b",real=True)
u=s.symbols("u",positive=True)
h=s.symbols("h",positive=True)  # current r in F3 before replacing r^2
def zero(expr): assert s.factor(s.cancel(expr))==0,expr

f1=s.Matrix([[alpha/s.sqrt(u),0,0],[0,beta*s.sqrt(u),0],[0,gamma,1/(alpha*beta)]])
f2=s.Matrix([[alpha*s.sqrt(u),0,0],[0,beta/s.sqrt(u),0],[0,gamma/s.sqrt(u),1/(alpha*beta)]])
f3=s.Matrix([[A*s.sqrt(u)/h,0,0],[0,k*h/s.sqrt(u),d*h],[0,a/s.sqrt(u),b]])
pencil=[(f1,alpha**2/u,beta**2*u+gamma**2+1/(alpha*beta)**2),
        (f2,alpha**2*u,(beta**2+gamma**2)/u+1/(alpha*beta)**2),
        (f3,A**2*u/(A*u+C),k**2*A+b*b+d*d*C+A*d*d*u+(k*k*C+a*a)/u)]
for row,(F,lam,H) in enumerate(pencil,1):
    B=F*F.T
    ev=lambda val:s.cancel(s.expand(val).subs(h**2,A*u+C).subs(h**-2,1/(A*u+C)))
    zero(ev(B[0,0])-lam)
    zero(ev(B[1,1]+B[2,2])-H)
    zero(ev(B[1:,1:].det())-F.det()**2/lam)
    assert B[0,1]==B[0,2]==0
    if row<3: zero(F.det()-1)
    else: zero(F.det()-A*(k*b-d*a))
# Nonzero residues certify nonidentical exceptional equations, independent
# of whether the formal pole lies on a physical radius.
for row,at in [(0,0),(1,0),(2,-C/A)]:
    _,lam,H=pencil[row]
    mismatch=lam+1/lam**2-H
    if row==0: zero(s.limit(u*mismatch,u,at)-alpha**2)
    if row==1: zero(s.limit(u**2*mismatch,u,at)-1/alpha**4)
    if row==2:
        zero(s.limit((u-at)*mismatch,u,at)+C)
        zero(s.limit((u-at)*(H+lam),u,at)+C)
_,lam,H=pencil[2]
zero(s.diff((lam+H).subs(C,0),u)*u**2-(A*d**2*u**2-a**2))
print("F1-F3 stretch matrices, the determinant test and all exceptional-parameter identities agree.")
# Cartesian angular derivative of the rotating cylindrical tensor.
p,m,j,t=s.symbols("p m j t",real=True)
B0=s.Matrix([[p,j,0],[j,m,0],[0,0,t]])
J=s.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
D=J*B0-B0*J
zero(D.norm()**2-2*((p-m)**2+4*j*j))
rot=s.Matrix([[s.cos(u),-s.sin(u),0],[s.sin(u),s.cos(u),0],[0,0,1]])
assert (s.diff(rot*B0*rot.T,u)-rot*D*rot.T).applyfunc(s.trigsimp)==s.zeros(3)
Ar,M,K,E=s.symbols("A_r M K E",real=True)
F5=s.Matrix([[Ar,0,0],[Ar*K,Ar*M,0],[0,0,E]])
B5=F5*F5.T
zero(F5.det()-Ar**2*M*E)
zero(B5[0,1]-Ar**2*K)
subs={p:B5[0,0],m:B5[1,1],j:B5[0,1]}
zero(((p-m)**2+4*j**2).subs(subs)-Ar**4*((1-K*K-M*M)**2+4*K*K))
print("The Cartesian derivative gives r^2 |grad B|^2 = 2 A_r^4 ((1-K^2-M^2)^2 + 4 K^2).")
