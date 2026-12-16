"""Locate the sole meromorphic direction and test the polar limit on the new cone."""
from frame import sp, x, X, q, W, A, pairs, br, solve2, solve3, R, D, L, rhs
from frame import phase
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

def trunk(f):
 return f-f.diff(coords[-1])*coords[-1]
h0,h1,n0=[[trunk(f) for f in row[:23]] for row in T]
V=[f.diff(coords[-1]) for f in T[2][:23]]
H=[h0,h1]
tau=den
def comm(a,b):
 return [diff(f,a)-diff(g,b) for g,f in zip(a,b)]
def modtau(f):return f.rem(tau)



assert all(not f.diff(coords[-1]) for h in T[:2] for f in h[:23])
assert V==[0]*17+[1,0,-4*coords[0]-2*coords[4],-coords[1]-coords[3],coords[7],-coords[6]]
assert all(not diff(den,v) for v in [V])
assert not diff(diff(base,V),V)
assert all(not (tau*trunk(f)-f.diff(coords[-1])*base) for f in res)
assert diff(tau,n0)==2*(coords[3]-coords[1])*tau
