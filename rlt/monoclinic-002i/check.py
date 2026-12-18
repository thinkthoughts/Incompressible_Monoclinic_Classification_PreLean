"""Exact coordinate and compatibility checks. No Lean or upstream code is read."""
import json
import sys
from pathlib import Path
import sympy as m

rows = []
x,y,c,s,p,q,xx,xy,yy,K = m.symbols("x y c s p q xx xy yy K")
# g = f^(-2) I has Gaussian curvature 2K. The angle has arbitrary 2-jet.
f = (1+2*K*(x*x+y*y))/2
def D(i,z):
    return (z.diff((x,y)[i]) + (p,q)[i]*(c*z.diff(s)-s*z.diff(c))
            + (xx,xy)[i]*z.diff(p) + (xy,yy)[i]*z.diff(q))

def reduce_angle(z):
    return m.factor(m.rem(m.cancel(z).as_numer_denom()[0], s*s+c*c-1, s))

def check(name,z,negative=False):
    residual = reduce_angle(z)
    if (residual != 0) != negative:
        raise ValueError((name,residual))
    rows.append(dict(id=name,status="PASS",kind="mutation" if negative else "identity",
                     numerator=str(residual)))

def delta(i,j):
    return int(i==j)

def G(i,j,k):
    return (-delta(i,k)*D(j,f)-delta(j,k)*D(i,f)+delta(i,j)*D(k,f))/f

I = range(2)
U,V = f*m.Matrix([c,s]), f*m.Matrix([-s,c])
def along(w,z):
    return sum(w[i]*D(i,z) for i in I)
def X(z): return along(U,z)
def Y(z): return along(V,z)
def turn(w):
    return m.cancel(sum(V[k]*(along(w,U[k])+sum(G(i,j,k)*w[i]*U[j]
                         for i in I for j in I)) for k in I)/f**2)

def force(T):
    return m.Matrix([m.cancel(sum(D(i,T[i,j])+sum(G(i,l,i)*T[l,j]+G(i,l,j)*T[i,l]
                        for l in I) for i in I)/f**2) for j in I])

# T is contravariant. Lower the free index after covariant divergence.
a,b = turn(U),turn(V)
P,Q = force(U*U.T-V*V.T), force(U*V.T+V*U.T)
for i in I:
    check(f"bracket{i}",X(V[i])-Y(U[i])+a*U[i]+b*V[i])
for name,F,L,M in [("difference",P,2*b,2*a),("mixed",Q,-2*a,2*b)]:
    check(name+"U",F.dot(U)-L)
    check(name+"V",F.dot(V)-M)
    check(name+"Exterior",f**2*(D(0,F[1])-D(1,F[0]))-(X(M)-Y(L)+a*L+b*M))
check("Gauss",X(b)-Y(a)+a*a+b*b+2*K)
check("mixedHalf",Q.dot(V)-b,True)
check("signFlip",X(b)-Y(a)+a*a+b*b-2*K,True)

# Solve the closedness and bracket equations with C the half-trace.
A,B,C,L,M,N,O,H,J = m.symbols("A B C L M N O H J")
sol, = m.solve([L-O+2*A*B,N+M-A*A+B*B,N-M+A*A+B*B+2*K,L+O-2*C],
               (L,M,N,O),dict=True)
def dx(z): return m.expand(sol[L]*z.diff(A)+sol[N]*z.diff(B)+H*z.diff(C))
def dy(z): return m.expand(sol[M]*z.diff(A)+sol[O]*z.diff(B)+J*z.diff(C))
def bracket(z): return dx(dy(z))-dy(dx(z))+A*dx(z)+B*dy(z)
rates, = m.solve([bracket(A),bracket(B)],(H,J),dict=True)
check("XC",rates[H]+4*B*C-2*A*K)
check("YC",rates[J]-4*A*C-2*B*K)
def X1(z): return dx(z).subs(rates)
def Y1(z): return dy(z).subs(rates)
F = m.expand((X1(rates[J])-Y1(rates[H])+A*rates[H]+B*rates[J])/4)
S = A*A+B*B
check("commutatorC",F-(2*C*C+2*K*S-K*K))
check("lostFactor",F-(2*C*C+K*S-K*K),True)
check("radialContraction",(A*X1(F)+B*Y1(F))/4-3*K*C*S)
check("angularContraction",(A*Y1(F)-B*X1(F))/4-S*(4*C*C+K*(S+K)))
# First derivatives leave a pointwise branch. One more derivative removes it.
Z = m.Symbol("Z")
first = m.groebner([F,X1(F),Y1(F),Z*K-1],Z,A,B,C,K,order="grevlex")
check("firstOrderOnly",first.reduce(m.Integer(1))[1],True)
Grob = m.groebner([F,X1(F),Y1(F),X1(X1(F)),Y1(Y1(F)),Z*K-1],Z,A,B,C,K,order='grevlex')
check("elimination",Grob.reduce(m.Integer(1))[1])
check("flatConsistency",F.subs({A:0,B:0,C:0,K:0}))
# Appendix A near-example, theta in (0, pi).
t = m.Symbol("theta")
check("mixedExterior",m.diff(2*m.cos(t),t)+2*m.sin(t))
out = json.dumps(dict(sympy=m.__version__,records=rows),indent=2)+'\n'
if sys.argv[1:] == ["--record"]:
    Path("checks.json").write_text(out)
elif Path("checks.json").read_text()!=out:
    raise SystemExit("checks.json mismatch")
print("PASS",len(rows),"exact checks including",sum(r["kind"]=="mutation" for r in rows),"mutations")
