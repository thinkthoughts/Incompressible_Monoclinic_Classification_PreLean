"""Independent exact checks of Section 11. Requires only the released TSV and SymPy.
The hyperplane enumeration is an audit of Lemma 11.6, not an assumption in its proof.
"""
import csv
from pathlib import Path
from itertools import combinations
from collections import Counter
from math import gcd
import sympy as s
if not __debug__: raise SystemExit('Use assertions.')
with Path(__file__).with_name('laws44.tsv').open() as f:
    rd=csv.reader(f,delimiter='\t')
    assert next(rd)==['degree','y1','y2','y4','y5','y6','y7','y8','y9']
    rows=[tuple(map(int,row)) for row in rd]
assert Counter(r[0] for r in rows)=={1:7,2:19,3:18}
assert [r[1:] for r in rows if r[0]==1]==[tuple(int(i==j) for i in range(8)) for j in range(7)]
sq={r[1:] for r in rows if r[0]==2}
cu={r[1:] for r in rows if r[0]==3}
extra=(1,0,3,0,3,0,0,3)
assert len(sq)==19 and len(cu)==18 and sq-cu=={extra}
# Independently differentiate curl div of the centred stress in coordinates.
# For each derivative pair only the constant matrix can contribute at the mark.
x=s.symbols('x:3')
g=s.Matrix(s.symbols('g:3'))
a,b,c,d,e,f=s.symbols('a b c d e f')
T=s.Matrix([[a,b,c],[b,d,e],[c,e,f]])
H=s.Matrix(3,3,s.symbols('h:9'))
v=s.Matrix(x)
u=g.dot(v)+(v.T*H*v)[0]/2
origin=dict.fromkeys(x,0)
# Expand the derivatives by Leibniz once at the centre. This also permits
# arbitrary first and second derivatives of the stress matrix.
w=u**2/2
assert w.subs(origin)==0 and all(w.diff(X).subs(origin)==0 for X in x)
dw=s.Matrix(3,3,lambda i,j:w.diff(x[i],x[j]).subs(origin))
assert dw==g*g.T
df=T*dw # component i, derivative direction j
rot=s.Matrix([df[2,1]-df[1,2],df[0,2]-df[2,0],df[1,0]-df[0,1]])
assert (rot-g.cross(T*g)).expand()==s.zeros(3,1)
print("Centred curl in three coordinates and all nonlinear degrees checked.")
# Worked example. Test all eight linear stresses and the failure of K^2/2.
r,ell=s.symbols('r ell',positive=True)
q=s.sqrt((1+s.sqrt(1-r**2))/2)
v1=s.Matrix([1,0,0]); v2=s.Matrix([q,r/(2*q),0])
assert s.simplify(v2.dot(v2)-1)==0
A=v1*v1.T;B=v2*v2.T;C=q*(v1*v2.T+v2*v1.T)
def curl_force(T):
    return s.Matrix([0,-T[2,0],T[1,0]]).diff(r,2)/ell**2
for M in (2*s.eye(3),-2*s.eye(3),2*A,4*A,2*B,4*B,C,s.zeros(3)):
    assert s.simplify(curl_force(M))==s.zeros(3,1)
assert s.simplify(curl_force(q**2*C)[2]-r*(2*r**2-3)/(4*ell**2*(1-r**2)**s.Rational(3,2)))==0
print("Identity example. Eight linear stresses pass and the square of the coupling fails for 0 < r < 1.")
# Collect the 17 square forms independent of I5. A row in the first 5 columns
# multiplies the derivatives of (H,K,y1,U,y9). Its first 4 entries multiply
# forces in that order, since T9=0. Double rows to keep integer arithmetic.
def project(t):
    a,b,c,d,e,f,g,h=t
    assert b==f==d==0
    return (c-e,2*g,2*a,c+e,2*h)
R=sorted(project(t) for t in sq if not t[3])
assert len(R)==17 and s.Matrix(R).rank()==5
targets=[list(s.eye(4).row(i)) for i in (0,1,3)]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def normals(R):
    # Every proper span of zero rows extends to one spanned by four rows.
    # Compute an exact normal by signed minors. Ignore dependent tuples.
    for B in combinations(R,4):
        A=s.Matrix(B)
        z=[(-1)**j*int(A[:,[k for k in range(5) if k!=j]].det(method='domain-ge')) for j in range(5)]
        m=gcd(*z)
        if not m:continue
        if next(k for k in z if k)<0:m=-m
        out=tuple(k//m for k in z)
        assert all(dot(t,out)==0 for t in B)
        yield out
def analyze(R):
    hyps=set(normals(R))
    ranks=Counter()
    fail=[]
    for z in sorted(hyps):
        # Rows off the hyperplane must be active. May discard all the others.
        acts=[list(r[:4]) for r in R if dot(r,z)]
        rank=s.Matrix(acts).rank()
        ranks[rank]+=1
        if s.Matrix(acts+targets).rank()!=rank:fail.append(z)
    return len(hyps),dict(sorted(ranks.items())),fail
n,ranks,bad=analyze(R)
assert n and not bad
print(f"{len(R)} square forms. {n} maximal zero patterns checked. Active-force ranks {ranks}.")
print("Every active span contains H, K and U for every nonzero five-reading rate.")
# Show why testing the fourth value matters in this force argument.
# Rate (0,0,1,-1,1) gives Z_0'=1 and Z_1'=Z_2'=0, hence only f1
# among unshifted Z forces is located if the extra square is removed.
R.remove(project(extra))
rate=(0,0,1,-1,1)
active=[list(r[:4]) for r in R if dot(r,rate)]
assert all(not r[3] for r in active) and dot(project(extra),rate)
print("Without the last square, rate (0,0,1,-1,1) leaves U outside this span.")
print("This is a linear-algebra witness only. No realizability or minimality is inferred.")
