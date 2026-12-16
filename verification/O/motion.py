"""Delayed pencil, resonance checks, horizontal velocities and weighted lines."""
from graded import *
import graded as g
weights=[1,2,2,2,3,3,3,2,4,4,5,4]
def wt(j):return sum(a*b for a,b in zip(weights,j))
def degree(f):return max((wt(j) for j in f),default=-100)
def top(f,d):return P.from_dict({j:q for j,q in f.items() if wt(j)==d})
def pencil(rows):
    g.init(rows)
    parity=lambda row:set(sum(i<10 for i in j)%2 for j,_ in row)
    for Q0 in [g.H,g.G,g.D,g.R]:
        for i,h in enumerate(Q0):
            if Q0 is not g.D or i<20:assert all(any(j<20 for j in mm) for mm,_ in h)
            assert len(parity(h))<=1
            if Q0 is not g.R:assert parity(h)<={int((i<10)==(Q0 is g.D))}
    assert not any(l.F[20,:20])
    X=ker(closure(l.Re,l.Fe))
    assert s.expand(rep(l.Fe,X).charpoly(q).as_expr()-(q-2)**3*(q-4)**2)==0
    ds=[s.factor(g.B[i:i+11,:].det(method='domain-ge')) for i in range(2)]
    print("odd minors",ds)
    assert s.Poly(s.gcd(*ds),q).monic().as_expr()==s.expand((q-1)**2*(q-3)**4*(q-5)**2)
    V=setup()
    for r in range(2,8):
        eq=go(V,r)
        print('weight',r,'residual dimension',len(eq))
        assert len(eq)==[0,0,0,1,1,2][r-2]
        if r in [5,6]:
            j=e if r==5 else n
            u=lin(eq[0],j)
            assert degree(u)<=r-1
            repl(V,{j:u})
    assert sorted(map(degree,eq))==[6,7]
    assert all(degree(h)<=j for j in range(1,6) for h in V[j])
    for i in [2,3,4,5]:
        ix,xs=free[i]
        for j,u in zip(ix,xs):
            if u in [e,n]:continue
            assert (V[i-1][20] if j==10 else V[i][j+10*(1-i%2)])==u
    return V,eq

groups={1:[None,a],2:[t,k,v,y],3:[b,c,d],4:[m,z]}
def vdir(vv,X,r):
    if X==None:return mul(r,vv)
    return [f.diff(X) for f in vv]
def tang(rows,limit=7,V=None):
    ops={}
    hz={}
    res={}
    for r in range(2,limit+1):
        h=part(rows,V,r)
        for i,hh in hz.items():h=sub(h,mul(part(g.det,V,r-i)[0],hh))
        hz[r]=h
        for i,op in ops.items():
            for u,s0 in op.items():
                if s0 and u in sum([groups[j] for j in groups if j<r-i],[]):
                    h=sub(h,mul(s0,vdir(V[r-i],u,r-i)))
        now=[(r-j,u) for j in sorted(groups) if j<r and (r-j)%2 for u in groups[j]]
        col=[vdir(V[r-i],u,r-i) for i,u in now]
        # pivot where the derivative has constant value
        C=Mat([[s.Rational(f.get((0,)*12,0)) for f in rr] for rr in col]).T
        idx=piv(C.T)
        assert len(idx)==len(now)
        L=eye(22)[idx,:]
        T=C[idx,:].inv()*L
        diff=[sub(dot(T,cc),[int(i==j)*one for j in range(len(now))]) for i,cc in enumerate(col)]
        Q=Mat([[x.as_expr() for x in w] for w in diff])
        assert not any((Q**len(now)).applyfunc(s.expand))
        A=dot(T,h)
        for j in range(10):
            corr=dot(T,h)
            for l,c0 in enumerate(col):
                if A[l]:
                    corr=sub(corr,mul(A[l],dot(T,c0)))
            if not any(corr):break
            A=add(A,corr)
        else:raise ValueError('inverse not unitriangular')
        for (i,u),x,vec in zip(now,A,col):
            ops.setdefault(i,{})[u]=x
            h=sub(h,mul(x,vec))
        rr=ind(h)
        res[r]=rr
    return ops,res
r=s.Symbol('r')
def system(i):
    h={}
    for x,j in zip(vars,ws):
        hh=U[x]+j*Rho*x
        h[x]=hh.as_expr()-j*r*x.as_expr() if i else top(hh,j+1).as_expr()-j*r*x.as_expr()
    h[None]=(Rho.as_expr() if i else top(Rho,2).as_expr())-r*i
    return h
vars=[a,k,t,v,y,b,c,d,m,z]
ws=[weights[P.gens.index(i)] for i in vars]
xx=list(map(lambda u:u.as_expr(),vars))
A,K,T,V,Y,B,C,D,M,Z0=xx
def fs(f,subs={}):return s.factor(f.xreplace(subs))
def eliminate(i):
 h=system(i)
 sub={}
 for X,x in [(K,None),(V,a),(B,k),(D,t),(C,v),(M,b)]+([(Z0,m)] if i else []):
    f=fs(h[x],sub)
    assert f.diff(X).is_number and f.diff(X)!=0
    y0=s.cancel(X-f/f.diff(X))
    assert X not in y0.free_symbols
    sub={k:s.expand(v.subs(X,y0)) for k,v in sub.items()}
    sub[X]=y0
 return sub, [fs(h[x],sub) for x in ([y,c,d,z] if i else [y,c,d,m,z])]

def norm(u):
    return s.Poly(u,*xx,r,domain=QQ).clear_denoms()[1].as_expr()
def run(rows):
    global U,Rho
    rec,eq=pencil(rows)
    oh,rh=tang(g.H,5,rec)
    og,rg=tang(g.G,6,rec)
    assert not any(rh.values()) and not any(rg.values())
    assert og[1][None]==1 and not any(u for j,u in og[1].items() if j is not None)
    U=oh[1];Rho=U.pop(None)
    assert Rho==2*(k+t)-6*a-1
    assert all(degree(U[x]+j*x*Rho)<=j+1 for x,j in zip(vars,ws))
    print('G3 in normalized a',factor(og[3][a]))
    for i in [0,1]:
        S,E0=eliminate(i)
        print('chart P =',i,'first row',E0[0])
        bounds=[f for f in eq if i or degree(f)==6]
        obs=[s.expand((f if i else top(f,degree(f))).as_expr().xreplace(S)) for f in bounds]
        hs=E0+obs
        def gb(extra,X0):
            G0=s.groebner([norm(h.xreplace(extra)) for h in hs],*X0,order='grevlex',domain=s.QQ)
            if G0.is_zero_dimensional:
                G0=G0.fglm('lex')
            print(extra, [s.factor(f) for f in list(G0)[-3:]])
            return G0
        if not i:
            print('P zero',E0[1].subs(r,0).factor(),E0[2].subs(r,0).factor())
            print('t=r=0', {k:s.factor(v.subs({r:0,T:0})) for k,v in S.items()})
            assert all(fs(h,{r:0,T:0})==0 for h in hs)
            assert list(gb({r:0,A:1,T:-6},[Y,Z0]))==[1]
            G0=gb({r:1},[T,Y,Z0,A])
            assert s.expand(G0[-1]-A*(A-s.S.Half))==0
            for j in (s.S.Zero,s.S.Half):
                assert list(gb({r:1,A:j},[T,Y,Z0]))==[T,Y,Z0]
        else:
            assert list(gb({r:-s.S.Half},[T,Y,A]))==[1]
            u0=s.solve(E0[0],Y)[0]
            G0=gb({Y:u0},[T,A,r])
            assert s.expand(G0[-1]-(r-s.S.Half)**3*(r-s.Rational(5,4)))==0
            for j in [s.S.Half,s.Rational(5,4)]:
                G1=gb({r:j},[T,Y,A])
                av=-s.Rational(1,4) if j==s.S.Half else -s.Rational(3,8)
                for f in [T,Y,A-av]:assert G1.reduce(f**6)[1]==0
    return rec,eq,oh,og
