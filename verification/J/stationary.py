"""Stationary union. Construct higher readings by two constant linear solves."""
from pole import *
from functools import lru_cache
A,a,e,s,y=ring("a e s y",QQ)
b=-a*e/4
d=(3*a**2*e-e**2)/4
mark=[(1+d)/2,(d-1-e)/2,(a+b)/2,(d-1+e)/2,-(1+d)/2,(a-b)/2,a+b,a-b,s]+[A.zero]*8+[y]+[A.zero]*5
Hstar=a*e*(e-4*a**2)
ph=[0,1,1,1,0,0,1,0,0]+[1,0,0,0,1,1,0,1,1]+[0,1,0,1,0]
@lru_cache(None)
def point(m):
    z=A.one
    k=0
    for i,l in enumerate(m):
        if l:
            z*=mark[i]**l
            k+=l*ph[i]
    return (-z if k%4>=2 else z),k%2
def ev(f):
    z=[A.zero,A.zero]
    for m,w in f.items():
        v,l=point(m)
        z[l]+=v*w
    return z
def raw(f,m):
    t0=ev(f)
    assert not t0[1-m%2]
    return t0[m%2]*(-1 if m%4>1 else 1)
def horiz(i,k):
    r=raw(h0[i],ph[i]);t0=raw(h1[i],ph[i]-1)
    return r+k*t0-(2*a if k==1 else a*e/2)*(1+(i>=9)+(i>=18))*mark[i]
def solve_stationary(I,J):
    # k runs over + then - . Pivot rows are chosen by exact Gaussian reduction.
    rows=[(k,i) for k in (1,-1) for i in I]
    def entry(i,k,j):
        f=h0[i].diff(coords[j]);g=h1[i].diff(coords[j])
        assert f.is_ground and g.is_ground
        return sp.Rational((raw(f,ph[i]-ph[j])+k*raw(g,ph[i]-ph[j]-1)).LC)
    B=sp.Matrix([[entry(i,k,j) for j in J] for k,i in rows])
    piv=B.T.rref()[1]
    assert len(piv)==len(J)
    inv=B[list(piv),:].inv()
    v=[-horiz(rows[p][1],rows[p][0]) for p in piv]
    for h,j in enumerate(J):
        mark[j]=sum((QQ.convert(c)*f for c,f in zip(inv[h,:],v)),A.zero)
    point.cache_clear()
    print("Graph pivot rows", [rows[p] for p in piv])
solve_stationary(range(9),range(9,17))
solve_stationary(range(9,18),range(18,23))
for k in (1,-1):
    assert not (raw(L0[0],0)+k*raw(L0[1],-1)-3*(2*a if k==1 else a*e/2))
    for i in range(23):
        assert not horiz(i,k).rem(Hstar),(k,i,horiz(i,k))
    assert not (horiz(0,k)-horiz(4,k)-horiz(1,k)-horiz(3,k))
for f in P0+G0+[t,jr,ji]:
    assert all(not z.rem(Hstar) for z in ev(f))
print("Both marked fields, spin laws and multipliers verified on all three curves.")
at_origin=[v.compose(a,A.zero).compose(e,A.zero) for v in mark]
assert at_origin==[A.one/2,-A.one/2,0,-A.one/2,-A.one/2,0,0,0,s,0,-s,0,-s,s,0,0,0,y,0,2*s**2-y,2*s**2-y,0,0]
idx=[i for i in range(23) if i not in (0,2,3,8,17)]
C=sp.eye(23)[:,idx];C[3,:]=C[1,:];C[0,:]=C[4,:]+2*C[1,:];C[2,:]=-C[5,:]
assert not any((C[0,:]-C[4,:]-C[1,:]-C[3,:]).col_join(C[2,:]+C[5,:]).col_join(C[3,:]-C[1,:]))
def res0(f):return f.compose(a,A.zero).compose(e,A.zero).as_expr()
def dx(i,k):
    R=[]
    for j in range(23):
        R.append(res0(raw(h0[i].diff(coords[j]),ph[i]-ph[j])+k*raw(h1[i].diff(coords[j]),ph[i]-ph[j]-1)))
    return sp.Matrix([R])*C
rows=[(sp.eye(23)[0,:]+sp.eye(23)[4,:])*C,(2*sp.eye(23)[5,:]-sp.eye(23)[7,:]-sp.eye(23)[6,:]+2*sp.eye(23)[2,:])*C]
rows=[r.row_join(sp.zeros(1,1)) for r in rows]
for k in (1,-1):
    scale=(dx(0,k)-dx(4,k)-dx(1,k)-dx(3,k))/2
    for i in range(23):
        if i in [8,17]:continue
        r=dx(i,k)-scale*(1+(i>=9)+(i>=18))*res0(mark[i])
        hval=res0(horiz(i,k).quo(Hstar))
        if i in (10,12,13): # q1=-s, q3=-s, q4/i=s
            sg=1 if i==13 else -1
            r-=sg*(dx(8,k)-scale*res0(mark[8]))
            hval-=sg*res0(horiz(8,k).quo(Hstar))
        if i in (19,20):
            r-=4*res0(mark[8])*(dx(8,k)-scale*res0(mark[8]))-(dx(17,k)-2*scale*res0(mark[17]))
            hval-=4*res0(mark[8])*res0(horiz(8,k).quo(Hstar))-res0(horiz(17,k).quo(Hstar))
        rows.append(r.row_join(sp.Matrix([hval])))
E=sp.Matrix.vstack(*rows)
E=E.applyfunc(sp.expand)
sel=[0,1,2,3,4,5,7,8,10,11,12,13,14,15,16,17,18,21,24]
det=sp.factor(E[sel,:].det(method="domain-ge"))
print("Stationary matrix",E.shape,"selected determinant",det)
assert det==3072*sp.Symbol("s")
