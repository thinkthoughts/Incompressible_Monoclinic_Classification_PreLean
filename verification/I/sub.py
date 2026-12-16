from pole import *
from functools import lru_cache
import sys
cmode=sys.argv[1]=='c' # both Js zero otherwise K- zero
vars="a b d e j s q0 q1 q2 q3 q4 q5 q6 q7 y r0 r1 r2 r3 r4"
A,*variables=ring(vars,QQ)
a,b,d,e,j,s,*qr=variables
if cmode:j=A.zero
else:d=A.zero
one=A.one
mark=[(1+d)/2,(d-1-e)/2,(a+b)/2,(d-1+e)/2,-(1+d)/2,(a-b)/2,(2*a+2*b+j)/2,(2*a-2*b-j)/2,s]+qr
ph=[0,1,1,1,0,0,1,0,0]+[1,0,0,0,1,1,0,1,1]+[0,1,0,1,0]
@lru_cache(None)
def point(m):
 z=one; k=0
 for i,l in enumerate(m):
    if l:z*=mark[i]**l;k+=l*ph[i]
 if k%4>=2:z=-z
 return z,k%2
def ev(f):
 z=[A.zero,A.zero]
 for m,w in f.items():
    y,l=point(m);z[l]+=y*w
 return z
def show(f,l=0):
 z=ev(f)
 assert not z[1-l],z
 return z[l]
def solve(rows,piv):
 for i in piv:
    v=variables[i+6]
    for row in rows:
        c=row.diff(v)
        if c and c.is_ground:break
    else:continue
    z=v-row/c.LC
    for k in range(len(mark)):
        if mark[k].diff(v):mark[k]=mark[k].compose(v,z)
    rows=[r.compose(v,z) if r.diff(v) else r for r in rows]
    point.cache_clear()
 return [r for r in rows if r]
def hder(forms):
 out=[]
 for u in (h0,h1):
    for f,g in forms:
        r,i=ev(diff(f,u))
        x,y=ev(diff(g,u))
        assert not ((r-y) and (i+x)), "mixed row cannot be split over C"
        out+= [r-y,i+x]
 return [f for f in out if f]
forms=[(t,alg.zero),(jr,ji),(jr,-ji) if cmode else (kr,-ki)]
def dha(forms):
 return [(diff(f,u),diff(g,u)) for u in (h0,h1) for f,g in forms]
r1=solve(hder(forms),[2,5,0,1,4,3,6,7])
