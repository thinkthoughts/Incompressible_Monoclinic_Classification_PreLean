from frame import sp,x,X,Y,L,rhs,phase
I=sp.I
B=sp.Matrix([[1,1,0],[I,-I,0],[0,0,I]])
d,e,g,h,p,l,s,t,k=sp.symbols("d e g h p l s t k")
a=sp.symbols('a:3');b=sp.symbols('b:3')
# x0-x4 = d, x3-x1=i*e, K+/i=k
M=sp.Matrix([[(t+d)/2,I*(d-k-e)/2,I*p],[I*(d-k+e)/2,(t-d)/2,l],[I*g,h,s]])
D=B.T.inv()*sp.Matrix.vstack(*[(a[j]*M-b[j]*I*phase(M)).reshape(1,9) for j in range(3)])
EQ=(L*sp.Matrix(list(D))-rhs.subs(dict(zip(x,list(M))))).applyfunc(sp.expand)
z=[-1,1,0]
C={}
for i,j in [(0,1),(0,2),(1,2)]:
 u,v=B[:,i],B[:,j]
 C[i,j]=(B.inv()*((M.T*u).cross(v)-(M.T*v).cross(u))).applyfunc(sp.expand)
 for w in (a,b):
    EQ=EQ.col_join(sp.Matrix([(a[i]+z[j]*b[i])*w[j]-(a[j]+z[i]*b[j])*w[i]-C[i,j].dot(sp.Matrix(w))]))
def rational(f):
    P=sp.Poly(f,*a,*b,d,e,g,h,p,l,s,t,k)
    if not P.is_zero and P.LC().has(I):f=sp.expand(f/I)
    assert not f.has(I),str(f)
    return f
def system(T=1,K=2):
 return [rational(v.subs({t:T,k:K}).expand()) for v in EQ]
from itertools import combinations_with_replacement as cmb
v=[*a,*b,d,e,g,h,p,l,s]
mons=[m for w in range(4) for m in cmb(range(13),w)]
lo=sum(len(m)<3 for m in mons)
index={m:i for i,m in enumerate(mons)}
actions=[[index[tuple(sorted(m+(j,)))] for m in mons[:lo]] for j in range(13)]
def flat(f):
 return {index[tuple(i for i,y in enumerate(m) for _ in range(y))]:sp.QQ.convert(c) for m,c in sp.Poly(f,*v).terms() if c}
def elim(E):
 rows={}
 def red(f):
    while f:
        lm=max(f)
        if lm not in rows:
            rows[lm]={k:c/f[lm] for k,c in f.items()}
            return lm
        c=f[lm]
        for i,y in rows[lm].items():
            u=f.get(i,0)-y*c
            if u:f[i]=u
            elif i in f:del f[i]
    return -1
 ids=[red(f) for f in E]
 while ids:
    old=ids
    ids=[]
    for k in old:
        if k<0 or k>=lo:continue
        for J in actions:
            p0=red({J[i]:y for i,y in rows[k].items()})
            if 0<=p0<lo:ids.append(p0)
    print(len(rows),sum(i<lo for i in rows))
 return rows
def table():
 rows=elim([flat(f) for f in system()])
 free=sorted(set(range(len(mons)))-set(rows))
 assert max(free)<lo
 from functools import lru_cache
 @lru_cache(None)
 def mod(k):
    if k in free:return sp.eye(len(free))[:,free.index(k)]
    return sum((-c*mod(i) for i,c in rows[k].items() if i!=k),sp.zeros(len(free),1))
 return [sp.Matrix.hstack(*[mod(J[k]) for k in free]) for J in actions]

if __name__=='__main__':
    ms=table()
    eye=sp.eye(14)
    assert ms[0].rows==14
    assert all(u*w==w*u for u in ms for w in ms)
    # Each of the 24 input equations holds identically on the multiplication table.
    def check(f):
        val=0*eye
        for ex,c in sp.Poly(f,*v).terms():
            term=c*eye
            for A,n in zip(ms,ex):
                if n:term=term*A**n
            val+=term
        assert val==0*eye
    for f in system():check(f)
    for i in range(6):assert ms[i]**14==sp.zeros(14)
    assert (ms[v.index(s)]+eye)**14==sp.zeros(14)
    assert (ms[v.index(d)]-sp.Rational(5,4)*eye)**14==sp.zeros(14)
    assert (ms[v.index(e)])**14==sp.zeros(14)
    # With zero characters and d=5/4, e=0, s=-1, solve the residual equations exactly.
    repl={**dict.fromkeys(a+b,0),d:sp.Rational(5,4),e:0,s:-1}
    sol=sp.groebner([u.subs(repl) for u in system()],g,h,p,l,order='lex')
    print("Residual basis",list(sol))
    assert list(sol)==[g-3*l,h-l,p-3*l,l**2-sp.Rational(1,8)]
    for eps in (-1,1):
        T0=eps*sp.sqrt(2)/4
        q0=M.subs({**repl,k:2,t:1,g:3*T0,h:T0,p:3*T0,l:T0})
        assert q0==q0.T and q0.rank()==1 and q0*q0==sp.zeros(3)
    print("All rotation and scale characters vanish. Two normalized Heisenberg marks remain.")
