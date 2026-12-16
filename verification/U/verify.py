import sympy as s
from sympy import Matrix as M
from pathlib import Path
import solve
import hashlib,subprocess,sys,tempfile,contextlib
assert __debug__
solve.examples()
solve.riccati_family()
H,gv,raw=solve.compute()
wg=solve.wg
b,x,h,y,u,p,l,d,w,j,r=xs=s.symbols(solve.varnames)
inds=[0,1,2,3,4,5,6,7,9]
vs=[xs[i] for i in inds]
ws=[wg[i] for i in inds]
def base(rows,order=xs):
 pol=[s.Poly(y0,*order,domain=s.QQ).as_dict() for y0 in rows if y0!=0]
 if not pol:return []
 mm=sorted(set().union(*pol),reverse=True)
 B=M([[q.get(m,0) for m in mm] for q in pol])
 C,P=B.rref()
 return [s.Poly.from_dict({m:y0 for m,y0 in zip(mm,a0) if y0},*order).as_expr() for a0 in C[:len(P),:].tolist()]

def early(k):
    a=raw[k]
    if k<9:return base(a)
    mp=[s.Poly(t,*xs).as_dict() for t in raw[k-2]]
    mm=sorted(set().union(*mp))
    return base([sum(v*t for t,v in zip(a,co) if t and v) for co in M([[q.get(m,0) for q in mp] for m in mm]).nullspace()])
RR=[early(k) for k in range(7,11)]
assert [len(a) for a in RR]==[1,4,13,5]
zero={w:0,r:0}
roots={k:base([v.xreplace(zero) for v in rr]) for k,rr in enumerate(RR,7)}
assert [len(a) for a in roots.values()]==[1,4,12,5]
assert len(base(roots[8]+[gv[10].xreplace(zero)]))==4
assert not any(v.xreplace(zero) for v in [H[8],H[10],gv[8]])
f0,g0=[[t[i].xreplace(zero) for i in inds] for t in [H,gv]]
print("Specialization and residual spans checked.",flush=True)
from sympy.polys.rings import ring
D,*xx=ring(vs,s.QQ)
hf,gf=[[D.from_expr(t) for t in a] for a in [f0,g0]]
def drv(f,t):return sum((r0*f.diff(i) for i,r0 in enumerate(t)),D.zero)
roots={i:[D.from_expr(q) for q in a] for i,a in roots.items()}
def pwr(m):return sum(j*k for j,k in zip(m,ws))
def coeff(t):return sum(j<<(6*k) for k,j in enumerate(t))
from math import lcm,gcd
from pathlib import Path
def gen0():
 for i,rr in roots.items():
    for j,q in enumerate(rr):yield str(100*i+j),q
def make(words):
 dic=dict(gen0())
 for v in words:
    if v not in dic:dic[v]=drv(dic[v[:-1]],hf if v[-1]=='H' else gf)
    g=dic[v]
    norm=lcm(*(int(c.denominator) for c in g.values()))
    co={coeff(mm):int(c*norm) for mm,c in g.items()}
    a=gcd(*co.values())
    out={m:c//a for m,c in co.items()}
    print(pwr(next(iter(g))),len(out),*(v for m,c in sorted(out.items()) for v in [m,c]))

def certify(second=False):
    with tempfile.TemporaryDirectory(dir='.') as name:
        inp=Path(name)/'rows'
        with inp.open('w') as fh, contextlib.redirect_stdout(fh):make(Path('words2.txt' if second else 'words.txt').read_text().split())
        assert hashlib.sha256(inp.read_bytes()).hexdigest()==('afbc33ae5e3e0de7492625c14e53c4fbb42880099c8dffda6e2d0dc5d1315265' if second else '5074a856623f0fcd981811dbec38b728b4b06a68643f6e5f1fc0fee6ecab1e4a')
        exe=Path(name).resolve()/'power'
        subprocess.run(['g++']+(['-DSECOND'] if second else [])+['-O3','-std=c++17','power.cpp','-o',exe],check=True)
        with inp.open('r') as fh:subprocess.run([exe],stdin=fh,check=True)
certify()

# Second certificate
def deriv(t,v=H):return s.expand(sum(g*t.diff(i) for i,g in zip(xs,v)))
Q=r-3*u*w
assert s.expand(deriv(Q)+6*b*Q+2*d*w)==0
assert s.expand(H[5]+6*b*p-2*d)==0 and not H[8]
assert [f.diff(y) for f in H]==[0]*9+[-d/4,0]
assert all(not g.diff(j) for i,g in enumerate(H) if i not in [6,9])
assert H[6].diff(j)==-4 and any(g.diff(l,2) for g in RR[1])
assert H[4].subs(b,0)==(2*l+x*x)/4
bz={b:0,h:0,u:3*p/8,l:-x*x/2,d:0,w:0,r:0}
assert s.expand(H[7].subs(bz))==-p*x/2
assert s.expand(H[1].subs(bz))==p
assert s.expand(gv[0].subs({b:0,h:0}))==(2*l+x*x)/8

su={d:0,r:3*u*w}
def ev(f):return s.expand(f.xreplace(su))
F=ev(H[7]);J=ev(H[9]);P=ev(gv[5])
def DH(f):return ev(sum(v*f.diff(t) for v,t in zip(H,xs)))
vs=(b,x,h,w,u,p,l,j)
ws=(1,2,2,2,3,3,4,5)
D,*xx=ring(vs,s.QQ)
hf=[D.from_expr(ev(H[xs.index(z)])) for z in vs]
gf=[D.zero]*8
def coeff(t):return sum(j<<(6*k) for k,j in enumerate(t))
def pwr(m):return sum(j*k for j,k in zip(m,ws))
def drv(f,t):return sum((r0*f.diff(i) for i,r0 in enumerate(t)),D.zero)
def extra():
 roots={5:[F],7:[ev(gv[7]).subs(y,0)]}
 for k in range(7,11):
    for v in RR[k-7]:
        q=ev(v)
        for i in range(3):
            t=q.coeff(y,i)
            if t:roots.setdefault(k-2*i,[]).append(t)
 return {k:[D.from_expr(f) for f in base(rows)] for k,rows in sorted(roots.items())}
roots=extra()

assert not any(t.has(y) for t in [ev(H[xs.index(z)]) for z in vs])
assert not any(s.degree(t,y)>2 for a in RR for t in a)
certify(True)

# Pressure-free charts. In ev and hh, r now stands for Q.
su={p:0,d:0,r:3*u*w+r}
def ev(f):return s.expand(f.subs(su))
def dr(f):return s.expand(sum(g*f.diff(t) for g,t in zip(hh,xs)))
hh=[ev(f) for f in H[:10]]+[ev(deriv(Q))]
def rr(k):return base([ev(t) for t in raw[k]])
assert s.expand(hh[10]+6*b*r)==0
assert s.expand(hh[7].subs({b:0,h:0,u:0,l:-x*x/2}))==-r/3
assert s.expand(hh[6].subs({b:0,h:0,u:0,l:-x*x/2,r:0}))==-4*j

F=hh[7];R=s.solve(F,r)[0]
gp=ev(gv[5])
J=s.solve(gp.subs(r,R),j)[0]
def clean(v):return s.factor(v.subs(r,R).subs(j,J).subs(b,1))
B=[dr(F),dr(gp),rr(7)[0],*rr(8)]
K=[s.expand(clean(v)) for v in B]
rows=[]

for t in K+[s.expand(clean(dr(v))) for v in B[:3]]:
 z=s.reduced(t,[K[0]],l,h,u,x,y,w,domain=s.QQ)[1]
 assert not z.has(w,y)
 if z:rows.append(z)
rows+=[K[0]]
print('Testing three affine charts.',flush=True)
for t in [x,l,u]:
 I=s.groebner(rows+[j*t-1],j,l,u,h,x,domain=s.QQ,order='grevlex')
 for a in [x+16,h+2,u-8,l+32]:assert not I.reduce(s.expand(a*a))[1]
 print('Nonzero',t,'checked.',flush=True)
for pt in [{x:0,u:0,l:0},{x:-16,u:8,l:-32,h:-2}]:
 assert not s.expand(clean(r).subs(pt)) and not s.expand(clean(j).subs(pt))
def check(Q,S,k=1):
 # clear coefficients up to degree k
 def row(a):
    return {(i,*m):n for i,t in enumerate(a) for m,n in s.Poly(t,w,y).terms() if n}
 rows=[row(t) for t in Q.tolist()]
 sols=[row(t) for t in S.tolist()]
 for j in range(k+1):
    rg=[{(i,u+j0,v+l0):t for (i,u,v),t in r.items()} for j0 in range(j+1) for l0 in range(j+1-j0) for r in rows]
    mm=sorted(set().union(*rg,*sols))

    pv=M([[t.get(m,0) for m in mm] for t in rg+sols]).T.to_DM().rref()[1]
    print(j,len(mm),len(pv),[t-len(rg) for t in pv if t>=len(rg)],flush=True)
    if max(pv)<len(rg):return True
 return False

aA={b:0,h:0,u:0,p:0,d:0,x:1,l:-s.S.Half,j:0,r:0}
aC={b:1,h:-2,u:8,p:0,d:0,l:-32,x:-16,j:0,r:24*w}
aD={b:1,h:-2,u:0,p:0,d:0,l:0,x:0,j:0,r:0}
aB={**aD,h:-3,y:0,w:0}
rrr=sum(RR,[])
def jet(f,sol,K):
  # symbolic w,y only via poly
  a=s.Poly(f,*xs).as_dict()
  v=[0]*len(K)
  for m,t in a.items():
    if any(m[i]>(1 if i in K else 0) for i,q in enumerate(xs) if sol.get(q)==0):continue
    for n,i in enumerate(K):
        if not m[i]:continue
        z=t*m[i]
        for j,k in enumerate(m):
            if k-(i==j):z*=sol.get(xs[j],xs[j])**(k-(i==j))
        v[n]+=z
  return [s.expand(t) for t in v]
for sol,k in [(aA,1),(aC,0),(aD,0),(aB,0)]:
 K= [i for i in range(11) if i not in [k,3,8] and (i!=2 or sol not in (aD,aB))]
 A=M([jet(f,sol,K) for f in rrr])
 v=M([jet(f,sol,K) for f in H])
 v=(s.eye(11)-s.diag(*wg)*M(xs).subs(sol)*s.eye(11)[k,:]/wg[k])*(v-s.diag(*wg)*s.eye(11)[:,K]*H[k].subs(sol))
 V=v[K,:]
 if sol in (aA,aC):
    assert all(not s.expand(f.subs(sol)) for f in H)
    if sol==aA:assert check(M.vstack(A,V),s.eye(8))
    else:
        V[-1,:]=V[-1,:]-24*v[8,:]
        print("C determinant",s.factor(V.det(method="domain-ge")),flush=True)
        assert s.factor(V.det(method='domain-ge')).is_number and V.det(method='domain-ge')!=0
 elif sol==aD:assert check(A,V+6*s.eye(7))
 else:
    Z=s.Symbol('Z')
    assert s.factor(V.charpoly(Z).as_expr())==(Z+8)**2*(Z+12)*(Z+16)**2*(Z**2+27*Z+144)
print('All stationary tests and the Riccati spectrum checked.')
# The affine family over the stationary plane.
normal=[2,4,5,6,7,9,10]
chosen=[0,1,2,4,5,6,7]
z0={h:-2*b*b,p:0,u:-b*x/2,d:0,l:-6*b*b*x-x*x/2,j:0,r:-3*b*w*x/2}
assert not any(s.expand(H[k].xreplace(z0)) for k in chosen)
assert s.expand(gv[1].xreplace(z0)+3*b*x*(x+16*b*b))==0
det=M([jet(H[k],{**z0,b:0,x:0,u:0,h:0,l:0,r:0},normal) for k in chosen]).det()
print('Separation determinant',det)
assert det.is_number and det!=0
tt={x:0,h:-3*b*b,u:0,p:0,l:0,d:0,j:0,r:0}
B=M([jet(H[k],tt,K) for k in K])
assert B[1,3]==s.S.Half and B[2,4]==2
assert not any(B[a,t] for a in [1,2] for t in [5,6])
assert B[[3,4],[5,6]].det()!=0
print("All checks passed.")
