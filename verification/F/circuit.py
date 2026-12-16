"""Build the rational fields, denominator, and small target without any archive.
Use the global objects ring23, S, tau, fields, tests. The fields are tau times the
three physical fields. The tests are polynomial coefficients of three Wronskians.
"""
from state import sp, x, X, q, W, A, pairs, br, solve2, solve3, R, D, L, rhs
from equations import phase
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

r = sp.symbols("r:6")
names = [str(a) for a in x+q+r]
alg,*coords=ring(names,QQ)
ring23,*S=ring(names[:-1],QQ)
def poly(f):
    return alg.from_expr(sp.expand(f))
def proj(f):
    assert all(a[-1]==0 for a in f)
    return ring23.from_dict({a[:-1]:v for a,v in f.items()})
def dot(coeff,vec):
    return sum((QQ.convert(c)*p for c,p in zip(coeff,vec) if c),alg.zero)
def linear(M,vec):
    return [dot(M[i,:],vec) for i in range(M.rows)]
def diff(f,vel):
    return sum((f.diff(xi)*v for xi,v in zip(coords,vel) if v),alg.zero)
brackets={ij:[poly(c) for c in br[ij]] for ij in pairs}
def debts(T,first,last):
    out=[]
    for i,j in pairs:
        for k in range(first,last):
            out.append(diff(T[j][k],T[i])-diff(T[i][k],T[j])
                       -sum(brackets[i,j][l]*T[l][k] for l in range(3)))
    return out
T = [[poly(A[i][j]+W[i,j]) for j in range(9)] for i in range(3)]
assert linear(L,sum(T,[]))==[poly(v) for v in rhs]
F=linear(-solve2,debts(T,0,9))
for i in range(3):
    RR=linear(R[i],coords[18:])
    T[i]+=[F[9*i+j]+RR[j] for j in range(9)]
assert not any(debts(T,0,9))
G=linear(-solve3,debts(T,9,18))
for i in range(3):
    T[i]+=G[6*i:6*i+6]
res=debts(T,9,18)
den=-coords[0]-coords[4]
assert res[8].diff(coords[-1])==den
base=res[8]-den*coords[-1]
assert not base.diff(coords[-1])
def clear(f):
    a=f.diff(coords[-1])
    assert not a.diff(coords[-1])
    return den*(f-a*coords[-1])-a*base
assert not any(clear(f) for f in res)
tau=proj(den)
fields=[[proj(clear(f)) for f in row[:23]] for row in T]
weights=[1]*9+[2]*9+[3]*5
def test_w(f,expect):
    assert all(sum(m*w for m,w in zip(k,weights))==expect for k in f)
for row in fields:
    assert len(row)==23
    for f,w in zip(row,weights):
        test_w(f,w+2)
# Recheck the rational brackets after substitution. Derivative of denominators
# is included. The slots tested precede the unsolved bracket residuals.
def apply(i,f):
    return sum((f.diff(h)*v for h,v in zip(S,fields[i])),ring23.zero)
def defect(i,j,k):
    a,b=fields[i][k],fields[j][k]
    return (tau*(apply(i,b)-apply(j,a))-b*apply(i,tau)+a*apply(j,tau)
            -tau**2*sum(proj(brackets[i,j][l])*fields[l][k] for l in range(3)))
for i,j in pairs:
    assert all(not defect(i,j,k) for k in range(17))
print("69 numerator polynomials built. All lower debts and 51 substituted brackets vanish.")
# Real quotient. Use polynomial representatives for the fourth-power-of-length
# pair of shear numerators. Compute the differentials after common scaling.
t=-tau
g,h=S[6:8]
p,b=S[2],S[5]
aa,bb=-S[1]-S[3],S[0]-S[4]
G2=g*g+h*h
fractions=[(S[3]-S[1],t),(S[8],t),(G2,t*t),
           (g*p+h*b,G2),(g*b-h*p,G2),
           (t*(aa*(g*g-h*h)+2*bb*g*h),G2**2),
           (t*(bb*(g*g-h*h)-2*aa*g*h),G2**2)]
def zero_rates(vel):
    def d(f):
        return sum((f.diff(h)*a for h,a in zip(S[:9],vel)),ring23.zero)
    return [v*d(u)-u*d(v) for u,v in fractions]
phasecol=[proj(poly(v)) for v in phase(X)]
assert not any(zero_rates(S[:9]))
assert not any(zero_rates(phasecol))
assert phasecol[6]==h
# On x7 != 0 use t and x6 as the pivot rows. Rotate once if needed.
# Project each derivative by subtracting its scale and phase components.
# Keep x0,x1,x2,x3,x5,x7,x8. The 2-minors divide by the pivot determinant
# t*x7 to give precisely the 4-minors. Use their Wronskian combinations.
slots=[0,1,2,3,5,7,8]
def reduced(vel):
    dt=vel[0]+vel[4]
    return [t*h*vel[i]-h*dt*S[i]-(t*vel[6]-g*dt)*phasecol[i] for i in slots]
rates=[reduced([proj(f) for f in row[:9]]) for row in T]
tests={}
for i,j in pairs:
    for k in range(11):
        val=sum(((b-a)*(rates[i][a]*rates[j][b]-rates[i][b]*rates[j][a])
                 for a in range(7) for b in range(a+1,7) if a+b==k+1),ring23.zero)
        val=val.exquo(t*h)
        test_w(val,6)
        tests[i,j,k]=val
print("The seven ratios annihilate scaling and phase. Built 33 weight-six tests on t*x7 != 0.")
print("The tests are targets. No differential-ideal membership is assumed.")
# Generate the unsolved commutator tests too. Derivatives are rational with
# numerator fields and denominator tau, so defect() includes tau^3.
residuals={}
for i,j in pairs:
    for k in range(17,23):
        f=defect(i,j,k)
        if f:
            residuals[i,j,k]=f
            test_w(f,weights[k]+5)
print("Non-identically-zero cleared bracket entries:",len(residuals))
assert len(residuals)==17
# Sanity check the low-degree reduction on one exact algebraic input. The
# input is not asserted compatible. Recompute directly by ordinary minors.
mark=[2,1,-5,3,4,2,1,-3,1,-2,0,4,9,-1,2,11,5,2,0,0,5,-1,1]
def value(f):
    return sum(a*sp.prod(b**c for b,c in zip(mark,m)) for m,a in f.items())
for i,j in pairs:
    mat=sp.Matrix.hstack(*[sp.Matrix([value(e) for e in col]) for col in
                              [S[:9],phasecol,[proj(v) for v in T[i][:9]],
                               [proj(v) for v in T[j][:9]]]])
    for k in range(11):
        direct=0
        for a in range(7):
            for b in range(a+1,7):
                if a+b==k+1:
                    direct+=(b-a)*sp.Matrix.vstack(mat[0,:]+mat[4,:],mat[6,:],
                                           mat[slots[a],:],mat[slots[b],:]).det()
        assert direct==value(tests[i,j,k])
print("All weight-six coefficients cross-checked at a rational input using direct minors.")
