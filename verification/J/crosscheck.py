"""Check (8) again before evaluation using the complex field polynomials.
Use the path (a,e)=(v,v) and an arbitrary order-three perturbation.
H(v,v)=v^3-4v^4, so its cubic coefficient is 1. This reproduces the
entire selected submatrix including the last column, without division by H.
"""
import stationary as st
from stationary import sp, C, ph, mark, h0,h1,coords,sel
from functools import lru_cache
v=sp.Symbol("v")
w=sp.symbols('w:18')
I=sp.I
a,e=sp.symbols('a e')
cols=C*sp.Matrix(w)
# Truncated series with polynomial coefficients
series=[]
for j,p in enumerate(mark):
    f=sp.expand(p.as_expr().xreplace({e:v,a:v})+v**3*cols[j])
    series.append(tuple(I**ph[j]*f.coeff(v,k) for k in range(4)))
zero=(0,0,0,0)
def add(t,u):
    return tuple(a+b for a,b in zip(t,u))
def mul(t,u):
    return tuple(sum(t[l]*u[k-l] for l in range(k+1)) for k in range(4))
def scale(c,t):
    return tuple(c*a for a in t)
def sub(t,u):
    return add(t,scale(-1,u))
@lru_cache(None)
def mono(m):
    z=(1,0,0,0)
    for j,k in enumerate(m):
        for _ in range(k):z=mul(z,series[j])
    return z
def field(f):
    z=zero
    for m,c in f.items():z=add(z,scale(sp.Rational(c),mono(m)))
    return z
rows=[add(series[0],series[4]),
      add(sub(scale(2,series[5]),series[7]),scale(I,sub(series[6],scale(2,series[2]))))]
for sign in [1,-1]:
    raw=[scale(I**(-ph[i]),add(field(f),scale(I*sign,field(g)))) for i,(f,g) in enumerate(zip(h0,h1))]
    alpha=scale(sp.Rational(1,2),sub(sub(raw[0],raw[4]),add(raw[1],raw[3])))
    vel=[sub(f,scale((1+(i>=9)+(i>=18))*I**(-ph[i]),mul(alpha,series[i]))) for i,f in enumerate(raw)]
    for i,f in enumerate(vel):
        if i in [8,17]:continue
        if i in [10,12]:f=add(f,vel[8])
        if i==13:f=sub(f,vel[8])
        if i in [19,20]:f=add(sub(f,scale(4,mul(series[8],vel[8]))),vel[17])
        rows.append(f)
for i,row in enumerate(rows):
    assert all(sp.expand(x)==0 for x in row[:3])
    assert sp.expand(row[3]-(st.E[i,:]*sp.Matrix(list(w)+[1]))[0])==0
print("Independent cubic substitution checked all 44 rows over the complex coordinates.")
