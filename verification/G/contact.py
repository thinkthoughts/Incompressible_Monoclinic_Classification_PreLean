"""Exact transverse tangent-cone calculation at the null-centre orbit."""
from horizontal import *
def tidy(A):
 M=sp.polys.matrices.DomainMatrix.from_Matrix(A.applyfunc(sp.expand)).convert_to(sp.QQ_I)
 G,piv=M.rref()
 return G.to_Matrix()[:len(piv),:]
def evaluate(f,pt):
 return sum((sp.Rational(c)*sp.prod(p**k for p,k in zip(pt,m) if k) for m,c in f.items()),sp.S.Zero).expand()
def xy(pt):
 def val(f):return evaluate(f,pt)
 def jac(f):return sp.Matrix([[val(f.diff(g)) for g in coords[:23]]])
 B=jac(base)
 assert val(base)==0 and val(tau)==-1 and all(not val(z) for h in H+[n0] for z in h)
 mats=[sp.Matrix.vstack(*[jac(f) for f in h]) for h in H+[n0]]
 mats[2]-=sp.Matrix([val(v) for v in V])*B/val(tau)
 rows=[]
 for i,j in pairs:
    C=mats[j]*mats[i]-mats[i]*mats[j]-sum((val(poly(br[i,j][k]))*mats[k] for k in range(3)),sp.zeros(23))
    rows.extend(C.tolist())
 L=tidy(sp.Matrix(rows))
 for d in range(15):
    print('rank',d,L.rows)
    J=tidy(sp.Matrix.vstack(L,*[L*m for m in mats]))
    if J.rows==L.rows:break
    L=J
 print("dim",23-L.rows)
 K=sp.Matrix.hstack(*L.nullspace())
 print("projection",K[:9,:].rank())
 return K,mats
b=sp.Matrix([1,0,sp.I])
K,mats=xy(list(b*b.T)+[0]*15)

Q=K*K[:9,:].inv()
J=[(m*Q)[:9,:] for m in mats]
HH=sp.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
X0=b*b.T
EP=sp.Matrix.hstack(sp.Matrix(list(X0)),sp.Matrix(list(X0*HH-HH*X0)))
assert Q.shape==(23,9) and Q[9:,:]*EP==sp.zeros(14,2)
assert all(m*Q==Q*j for m,j in zip(mats,J))
from itertools import combinations_with_replacement as comb
xx=sp.symbols("y:9")
zz=sp.Matrix(xx)
pt=list(X0)+[0]*15
def jet(f):
    out=0
    for m,c in f.items():
        ls=[i for i,v in enumerate(m) for k in range(v)]
        inds=[j for j,i in enumerate(ls) if not pt[i]]
        if len(inds)>2:continue
        z=sp.Rational(c)
        for j in range(len(ls)):
            if j in inds: z*=tans[ls[j]]
            else:z*=pt[ls[j]]
        if len(inds)==2:out+=z
        if len(inds)==1:out+=z*sum(tans[i]/pt[i] for i in ls if pt[i])
        if len(inds)==0:out+=z*sum(tans[ls[i]]*tans[ls[j]]/(pt[ls[i]]*pt[ls[j]]) for i in range(len(ls)) for j in range(i+1,len(ls)))
    return sp.expand(out)
tans=list(Q*zz)
assert all(not i for i in (Q[:9,:]-sp.eye(9)))
def djet(f):return sum(evaluate(f.diff(g),pt)*z for g,z in zip(coords,tans))
def sjet(f):return evaluate(f,pt)
bb1,bb2=djet(base),jet(base)
B=[sp.Matrix(list(map(jet,h))) for h in H+[n0]]
B[2]+=(sp.Matrix(list(map(sjet,V)))*(bb2+djet(tau)*bb1)+sp.Matrix(list(map(djet,V)))*bb1).applyfunc(sp.expand)
# full perturbation w := last14 - Qlast * xchange
Ds=[j*zz for j in J]
def deriv(row,d):return (row.jacobian(xx)*d).applyfunc(sp.expand)
def op(A):return A[9:,:]-Q[9:,:]*A[:9,:]
def hcat(L):return sp.Matrix.vstack(*L)
def sel(x):return x[9:,9:]
reds=[]
for i,j in pairs:
    R=mats[j]*mats[i]-mats[i]*mats[j]
    r=mats[j]*B[i]-mats[i]*B[j]+deriv(B[j],Ds[i])-deriv(B[i],Ds[j])
    for k in range(3):
        c=poly(br[i,j][k])
        R-=sjet(c)*mats[k]
        r-=sjet(c)*B[k]+djet(c)*Q*Ds[k]
    assert R*Q==sp.zeros(23,9)
    reds.append(R[:,9:].row_join(r.applyfunc(sp.expand)))
R=hcat(reds)
# Keep all nine first-coordinate variations until the final projection.
mon=[a*b for a,b in comb(xx,2)]
def put(A):
    return sp.Matrix([[F.coeff_monomial(m) for m in mon] for F in [sp.Poly(f,xx) for f in A]])
def hom(z):
    return put(sp.Matrix(mon).jacobian(xx)*z)
Ms=[op(A)[:,9:].row_join(put(op(b))).col_join(sp.zeros(len(mon),14).row_join(hom(z)))
    for A,b,z in zip(mats,B,Ds)]
T=tidy(R[:,:14].row_join(put(R[:,14:])))
for n in range(3):
    print("Quadratic step",n,"rank",T.rows,"normal rank",T[:,:14].rank())
    if n<2:T=tidy(hcat([T]+[T*m for m in Ms]))
assert T.rows==21 and T[:,:14].rank()==14
pols=T[14:,14:]*sp.Matrix(mon)
for pol in pols:
    assert (sp.Matrix([pol]).jacobian(xx)*EP).applyfunc(sp.expand)==sp.zeros(1,2)
a,b,c,d,e,f,g=sp.symbols('a b c d e f g')
pols=[sp.expand(w.subs(dict(zip(xx,[0,0,a-e-sp.I*g,b-sp.I*d,c,d,e,f,g])))) for w in pols]
assert all(sp.expand(F.subs({a:0,b:0,f:0}))==0 for F in pols)
assert -a*f in pols
for u in (a,f):
    for v in (a,b,f):
        if u==v:continue
        vs=[x for x in [a,b,c,d,e,f,g] if x not in (u,v)]
        assert list(sp.groebner([p.subs({u:0,v:1}) for p in pols],*vs,order='grevlex'))==[1]
print("Quadratic support after removing the two orbit directions is the four-plane a=b=f=0.")
# Independent substitution of an explicit line into the original rational fields.
# Truncated coefficient arithmetic uses only one scalar parameter at a time.
def checkjet(f,vel):
    a0=a1=a2=sp.S.Zero
    for mon,c in f.items():
        c0,c1,c2=sp.Rational(c),sp.S.Zero,sp.S.Zero
        for i,k in enumerate(mon):
            for _ in range(k):
                c0,c1,c2=c0*pt[i],c1*pt[i]+c0*vel[i],c2*pt[i]+c1*vel[i]
        a0+=c0
        a1+=c1
        a2+=c2
    return [sp.expand(r) for r in (a0,a1,a2)]
for vector in ([1,2,-3,1,0,1,4,2,6],[0,-1,2,1,3,-1,-3,0,1]):
    vel=list(Q*sp.Matrix(vector))+[0]
    B0,B1,B2=checkjet(base,vel)
    t0,t1,t2=checkjet(tau,vel)
    r1=-B1/t0
    r2=(-B2-t1*r1)/t0
    for k,row in enumerate(H+[n0]):
        second=[]
        for j,f in enumerate(row):
            val=checkjet(f,vel)[2]
            if k==2:
                c0,c1,_=checkjet(V[j],vel)
                val+=c0*r2+c1*r1
            second.append(sp.expand(val))
        assert (sp.Matrix(second)-B[k].subs(dict(zip(xx,vector)))).applyfunc(sp.expand)==sp.zeros(23,1)
print("Quadratic Taylor coefficients checked by univariate substitution.")
