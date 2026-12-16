"""Small independent symbolic checks of opening identities; not a classification proof."""
import sympy as s
from math import comb
X,Y,Z,R=s.symbols('X Y Z R', real=True)
R=s.symbols('R',positive=True)
r=s.sqrt(R**2+2*R*X)
chi=s.Matrix([r*s.cos(Y/R),r*s.sin(Y/R),Z])
F=chi.jacobian([X,Y,Z])
assert s.simplify(F.det())==1
print('Bend: det F = 1')
F=s.Matrix([[1,s.Rational(3,10),s.Rational(13,20)],[0,1,0],[0,0,1]])
N=s.Matrix([0,0,1]); n=F.T.inv()*N; B=F*F.T
assert B*n==F*N and n==N and F*N!=n
print('Figure 6. F^{-T}N=e3; Bn=FN=(13/20,0,1)')
q=s.symbols('q',real=True); u=s.symbols('u',real=True)
N1=s.Matrix([1,0,0]); N2=s.Matrix([q,u,0])
h11,h12,h13,h22,h23,h33,t=s.symbols('h11 h12 h13 h22 h23 h33 t')
H=s.Matrix([[h11,h12,h13],[h12,h22,h23],[h13,h23,h33]])
C=s.eye(3)+t*H
I4=(N1.T*C*N1)[0]; I6=(N2.T*C*N2)[0]
I8=q*(N1.T*C*N2)[0]
dot=lambda A,B:s.trace(A.T*B)
assert s.simplify(s.diff(I8,t)-dot(q*(N1*N2.T+N2*N1.T)/2,H))==0
assert s.simplify(s.diff((I4-1)*I6,t).subs(t,0)-(q*q+u*u)*dot(N1*N1.T,H))==0
print('Mixed derivative: q S/2; at identity W=(I4−1)I6 gives T=2 N1⊗N1 for unit N2')
counts=[comb(8+d-1,d) for d in range(1,4)]
assert counts==[8,36,120] and sum(counts)-3-9==152
print('Degrees 1,2,3:',counts,'=164; subtract 3 pure angle and 9 isotropic =152 additional')
lam,k,beta=s.symbols('lambda k beta', positive=True)
F=s.diag(lam,lam,lam**-2); C=F.T*F
N1=s.Matrix([s.cos(k*Z),s.sin(k*Z),0]);N2=s.Matrix([s.cos(k*Z+beta),s.sin(k*Z+beta),0])
assert F.det()==1 and F*N1==lam*N1 and F*N2==lam*N2
assert s.trigsimp(N1.dot(N2))==s.cos(beta)
assert s.trigsimp(N1.dot(C*N1))==lam**2
a1,a2=F*N1,F*N2
B=F*F.T
S=lambda a,b:a*b.T+b*a.T
q=s.cos(beta)
Ts=[2*B,-2*B.inv(),2*a1*a1.T,2*S(a1,B*a1),2*a2*a2.T,2*S(a2,B*a2),q*S(a1,a2),s.zeros(3)]
assert all((T*N).diff(Z)==s.zeros(3,1) for T in Ts)
print('Repeated stretch: det F=1, a_i=lambda N_i, fixed angle and constant I4; T_j have constant normal column')

# Complete the remaining reading checks in the repeated-stretch drawing.
assert s.trigsimp(N2.dot(C*N2))==lam**2
assert s.trigsimp(a1.dot(B*a1))==lam**4 and s.trigsimp(a2.dot(B*a2))==lam**4
assert s.trigsimp(q*a1.dot(a2)-lam**2*q**2)==0
assert s.trace(B)==2*lam**2+lam**-4 and s.trace(B.inv())==2/lam**2+lam**4
assert s.diff(q**2,Z)==0
x,y,z=s.symbols('x y z')
def div(M):
    return s.Matrix([sum(M[i,j].diff(v) for j,v in enumerate((x,y,z))) for i in range(3)])
A,D,E,G=[s.Function(n)(z) for n in 'ADEG']
T=s.Matrix([[A,D,0],[D,E,0],[0,0,G]])
assert div(T)==G.diff(z)*N and div(T-G*s.eye(3))==s.zeros(3,1)
print('Flat layers. All eight readings constant for equal lateral stretch. General flat stack balanced by p=T33.')
# Radial pull in section 1.4, on x^2+y^2 > 0.
d=x*x+y*y
w=s.Matrix([-y,x,0])/s.sqrt(d)
p=-s.log(d)/2
assert (div(w*w.T)-s.Matrix([p.diff(i) for i in (x,y,z)])).applyfunc(s.simplify)==s.zeros(3,1)
print('Circular tension of unit magnitude: div(w tensor w) = grad(-log radius).')
# The third-order Taylor argument is separate from this count.
from itertools import combinations_with_replacement
terms=[u for degree in (1,2,3) for u in combinations_with_replacement((1,2,4,5,6,7,8,9),degree)]
assert len(terms)==164 and sum(set(u)=={9} for u in terms)==3
assert sum(set(u)<={1,2} for u in terms)==9
assert sum(not(set(u)=={9} or set(u)<={1,2}) for u in terms)==152
print('Direct enumeration agrees with binomial counts.')

