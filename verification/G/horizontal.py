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
def at(f,pt):
 return sp.expand(sum(sp.Rational(c)*sp.prod(pt[i]**k for i,k in enumerate(m) if k) for m,c in f.items()))
# K+ = 2i, X = (1,-i,0)(1,-i,0)^t/2. The vertical orbit is affine.
m0=sp.Matrix([1,-sp.I,0])
Xstar=m0*m0.T/2
origin=list(Xstar)+[0]*15
lamb=sp.Symbol("lambda")
polar=[w+lamb*at(v,origin) for w,v in zip(origin,V)]+[0]
assert all(at(f,polar)==0 for h in H for f in h)
assert at(base,polar)==0
assert not any(at(f,origin) for f in n0)
print("Verified regular horizontal fields, the single normal pole and the vertical boundary line.")

# On tau=0, the variation of the equivariant lift of the state in direction V.
# In n^2 X the two shear entries will change by -2i K+ and 2i K- respectively.
Xsh=coords[:9]
first=[[diff(f,V) for f in w[:9]] for w in H+[n0]]
assert first==[[0]*9,[0]*9,[0]*8+[1]]
assert all(modtau(diff(diff(h[j],n0),V))==0 for h in H for j in (2,5))
# Use n^2 tau independent of q8 and n^2 x_j carried by n q_(j) for j=1..7.
var=[-diff(n0[13],V)]+[diff(n0[9+i],V) for i in range(1,8)]
assert list(map(modtau,var))==[coords[1]+coords[3],2*coords[4],
        coords[7]-coords[5],2*coords[4],-coords[1]-coords[3],
        coords[2]-coords[6],coords[7],-coords[6]]
assert not modtau(-var[1]-var[3]-2*(coords[0]-coords[4]))
assert not modtau(var[0]-var[4]-2*(coords[1]+coords[3]))
print("The vertical variation at zero twist has the stated limit in the equivariant lift.")
