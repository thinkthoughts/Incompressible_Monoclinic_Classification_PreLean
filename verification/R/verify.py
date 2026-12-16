"""Exact checks for the pressure divisor. Run with Python 3.12 and SymPy 1.14."""
import json
from functools import lru_cache
from pathlib import Path
import sympy as s
from sympy import Matrix as M, Rational as Rat
if not __debug__:raise ValueError("Assertions required")
data=json.loads(Path(__file__).with_name("deck.json").read_text())
X=s.symbols('P a t k v y b c d m z')
P,a,t,k,v,y,b,c,d,m,z=X
wt=[1,1,2,2,2,2,3,3,3,4,4]
assert data["names"]==list(map(str,X)) and wt==data["weights"]
E=M([j*h for h,j in zip(X,wt)])
def un(row,j):
    assert all(sum(wt[i] for i in ids)==j and bot>0 for n,bot,*ids in row)
    return s.expand(sum((Rat(n,bot)*s.prod(X[i] for i in ids) for n,bot,*ids in row),s.S.Zero))
U=M([un(r,h+1) for r,h in zip(data['U'],wt)])
W=M([un(r,h+3) for r,h in zip(data['W'],wt)])
R=un(data['R'],3)
f6,f7=[un(r,j) for j,r in enumerate(data["constraints"],6)]
assert U.rows==11 and W.rows==9
cols=[[un(r,j) for r in block] for j,block in enumerate(data['columns'],1)]
assert len(cols)==5 and all(len(x0)==22 for x0 in cols)
def ck(expr):
    v0=s.cancel(expr)
    assert v0==0,s.factor(v0)
def solve(F,u):
    f=F.diff(u)
    assert f!=0 and not f.has(u)
    return s.cancel(u-F/f)
def derive(f,V):return s.expand(sum(f.diff(u)*vv for u,vv in zip(X,V)))
def Ud(f):return derive(f,U)
def Wd(f):
    assert not f.has(m,z)
    return derive(f,W)
def check_orbits():
    h=s.Symbol('h')
    vec=M([s.S.Half,-s.S.Half,0,-s.S.Half,-s.S.Half,0,0,0,1,0,-1,0,-1,1,0,0,0,-2,0,4,4,0,0,-8])
    for j,row in enumerate(cols[:3],1):
        for i,slot in enumerate([2,5,6,7,11,14,15,16,21,22,1,3,4,9,10,12,13,18,19,20,17,23]):
            vec[slot]+=row[i]*h**j
        for i in [19,20]:vec[i]-=row[20]*h**j
    @lru_cache(None)
    def ev(ids,i):
        if not ids:return int(i==0)
        return sum(vec[ids[0]].coeff(h,j)*ev(ids[1:],i-j) for j in range(i+1))
    def ev0(row):
        return sum(s.expand(sum(Rat(n0,d0)*ev(tuple(mm),i) for n0,d0,*mm in row))*h**i for i in range(4))
    raw=[ev0(x0) for x0 in data['orbit']]
    alpha=raw[1::2]
    assert raw[7]==0 and raw[6].coeff(h,0)==-1
    def tr(f):return sum(h**j*s.expand(f).coeff(h,j) for j in range(4))
    beta=[tr((u-p/2)*(-1-(raw[6]+1))) for u,p in zip(raw[::2],alpha)]
    for i in range(3):ck(tr(raw[2*i]-alpha[i]/2-beta[i]*raw[6]))
    mat=M(3,3,[s.I**r*val for r,val in zip([0,1,1,1,0,0,1,0,0],vec)])
    C=M([[1,1,0],[s.I,-s.I,0],[0,0,s.I]])
    def br(i,j):
        ai,aj=C[:,i],C[:,j]
        return (C.inv()*((mat.T*ai).cross(aj)-(mat.T*aj).cross(ai))).applyfunc(s.expand)
    A=tr(br(0,1)[0]+alpha[1]-beta[1])
    B=tr(br(0,1)[1]-alpha[0]-beta[0])
    dh=tr(br(0,2)[0]+alpha[2]-beta[2])
    ck(A.coeff(h,1)+P)
    ck(B.coeff(h,1)+P+6*a)
    ck(dh.coeff(h,2)-3*P**2/4-3*P*a-6*a**2-2*v+y/2)
    ck(A.coeff(h,3)+P*dh.coeff(h,2)+R)
    for i in (0,1):
        for j in (0,1):
            f=br(i,2)[j]+int(i==j)*(alpha[2]+(2*j-1)*beta[2])
            ck(f.coeff(h,1))
        ck((-br(i,2)[2]+alpha[i]).coeff(h,2))
    print('Slice brackets through weight four verified')
def comparison():
    h=s.Symbol('h')
    dic={P:0,t:0,k:0,b:3*a**3+a*v-a*y/4,c:3*a**3+a*v-a*y/4,
         d:6*a**3+2*a*v-a*y/2,m:6*a*a*v+2*v*v-y*v/2}
    vec=[sum(j[i].xreplace(dic)*h**r for r,j in enumerate(cols,1)) for i in range(22)]
    A=2*vec[0]; Z=4*vec[16]; Y=vec[20]-2; u=(Z-6*A*A)/8
    tt=[A/2,A/2,A,A,A/2,-A/2,A,-A,A*(Y-1),A*(Y-1),0,0,0,u,-Z/4,-Z/4,Z/4,2*u,Z,Z]
    for g0,g1 in zip(vec,tt):
        p0=s.expand(g0-g1)
        for j in range(6):ck(p0.coeff(h,j))
    ck(Z.coeff(h,2)-8*(3*a*a+v))
    for key,value in dic.items():ck(Ud(key-value).xreplace(dic))
    for key,value in [(a,-2*(2*a*a+v)),(v,12*a*(2*a*a+v)),(y,0),(z,0)]:
        ck(Ud(key).xreplace(dic)-value)
    print('Four-parameter comparison invariant and matched through weight five')
T0=t+k
S0=b-c
lraw=Ud(T0)
tau=s.cancel((W[2]+W[3])/P)
Q=s.expand(6*W[1]-2*tau)
ck(W[0]);ck(U[0]+6*a*P+P**2-2*T0)
ck(4*tau+9*P**2*k+7*P**2*t-2*P**2*y+16*P*b-8*P*d-6*k*k-8*k*t-2*k*y-2*t*t-2*t*y)
ck(2*R+3*P**3+12*P**2*a+24*P*a*a-2*P*k+4*P*t+8*P*v+4*P*y-6*b+6*c)
ck(lraw.subs(P,0)-2*(-5*(b-c)+4*T0*a-12*a**3-4*a*k-4*a*v+a*y+2*d))
def defect(i):
    j0=int(i==7)
    # Use c-b for the last row, so both higher velocities cancel.
    u0=U[i]-j0*U[6]
    w0=W[i]-j0*W[6]
    return s.expand(Ud(w0)-Wd(s.expand(u0))+6*a*w0-Q*(E[i]-j0*E[6]))
def comm():
    for i,coef in enumerate([0,0,-Rat(1,4),Rat(1,4),Rat(1,16),-Rat(5,4)]):
        ck(defect(i)-coef*f6)
    print('Bracket rows, including the radial correction, verified')
S,J,l,x,q,H=s.symbols('S J l x q H')
def field(f,D):return s.factor(sum(f.diff(i)*j for i,j in D.items()))
def divchart(T):
    sub={P:0,t:T-k,y:J-2*k-T,b:S+c}
    def dr(f):return s.factor(f.xreplace(sub))
    sol=solve(dr(lraw)-l,d)
    assert sol.diff(l)==Rat(1,4)
    def rd(f):return s.factor(dr(f).subs(d,sol))
    L=list(map(rd,obs))
    D={i:rd(o) for i,o in zip(X,W) if i in (a,k,v,c)}
    D.update({J:rd(W[5]+2*W[3]),S:rd(W[6]-W[7]-f6/16),l:rd(Wd(lraw))})
    for i,rate in {k:-2*S*(2*k-3*T),J:-6*S*J,a:(J*T+2*k*k-2*T*T)/4,
          l:6*T*(T*T-k*k),S:(T*T*J-8*S*S-3*S*l+6*T*k*k-6*T*T*k-2*T**3)/2}.items():
        ck(D[i]-rate)
    return L,D,sol

def riccati():
    Z=s.symbols('Z')
    DS=8*S*S/15+S*l/5-Rat(1,6)
    ck(DS.subs(S,Z/l).expand().coeff(l,0).subs(Z,Rat(5,6)))
    ck((DS.subs(S,-3*l/8+Z/l)+Rat(3,8)).expand().coeff(l,0).subs(Z,Rat(25,24)))
    ck(8*Rat(-15,8)**2/15+Rat(-15,8))
    print('Riccati residues verified')

def nonzero_twist():
    L,D,ds=divchart(1)
    ck(L[0].diff(z)-Rat(8,3))
    zs=solve(L[0],z)
    cs=solve(D[v]-x,c)
    ck(D[v].diff(c)-4)
    def sub(f):return s.factor(f.subs(z,zs).subs({c:cs,m:q+2*v*v}))
    L1=[sub(f) for f in L[1:]]
    D1={i:sub(h) for i,h in D.items()}
    D1[x]=s.factor((D1[c]-field(cs,D1))/cs.diff(x))
    ck(D1[x].diff(q)-2*(J-8))
    # Both rate variables zero, I=J=0.
    bad={k:Rat(3,2),J:0,a:H-l/12}
    F,G,B=[s.factor(h.subs(bad)) for h in L1]
    g=s.factor(D1[x].subs(bad))
    p1=s.factor((G+16*B)/(-384*S))
    ck(p1.diff(q)-1)
    ck(g.diff(q)+16)
    p2=s.factor(F-p1*F.diff(q))
    d0={S:-4*S**2-3*S*l/2+Rat(5,4),l:-Rat(15,2),v:x,x:g+16*p1}
    def ft(f):return sum(f.diff(i)*h for i,h in d0.items())
    def num(f):
        a0,b0=s.fraction(s.cancel(f))
        assert not b0.free_symbols-{S} and s.Poly(b0,S).length()==1
        return a0
    u=num(p2); du=num(ft(u))
    for item in [u,du,s.cancel(g+16*p1)]:
        assert s.Poly(s.fraction(item)[0],v,x).total_degree()<=1
    det=s.expand(u.diff(v)*du.diff(x)-u.diff(x)*du.diff(v))
    nv=s.expand(u.diff(x)*du-du.diff(x)*u+v*det)
    nx=s.expand(du.diff(v)*u-u.diff(v)*du+x*det)
    err=s.expand(ft(nv)*det-nv*ft(det)-nx*det)
    for h in (det,nv,nx,err):assert h.free_symbols<={S,l,H}
    for title,h in [('linear determinant',det),('differentiated numerator',err)]:
        pp=s.Poly(h,S,l)
        assert s.gcd_list(pp.coeffs()).is_number
        print(title,'primitive in the constant H, degree',pp.total_degree())
    # Stationary rates S=0.
    sub1={S:0,J:-6*k*k+6*k+2}
    F,G,B=[s.factor(h.subs(sub1)) for h in L1]
    sx={x:3*a*(k*k-k-1)-3*k*l/4}
    ck(G+16*B-96*(x-sx[x]))
    kt={i:s.factor(D1[i].subs(sub1).subs(sx)) for i in (a,l,v,k)}
    def act(f):return field(f,kt)
    error=s.factor(D1[x].subs(sub1).subs(sx)-act(sx[x]))
    delta=k*k-k+1
    ck(error.diff(q)+12*delta)
    def release(f):
        g0=f.subs(sx)
        return s.factor(g0-g0.diff(q)/error.diff(q)*error)
    ck(F.diff(q)-4*(12*a+l)*delta)
    f=release(F)
    assert s.denom(s.cancel(F.diff(q)/error.diff(q))).is_number
    h=act(f)
    j=act(act(act(s.factor(delta*release(G)))))
    assert h.free_symbols==j.free_symbols=={k}
    assert s.Poly(s.gcd(h,j),k).monic().as_expr()==k**2-k
    print('Constant k polynomials',h,j,'monic gcd k(k-1)')
    ck(f.subs(k,1)+3*l)
    big={k:1,l:0,v:H-3*a**2}
    ck(release(G).subs(big)+64*a*(2*H-1))
    big={**big,J:2,S:0,x:-3*a,q:solve(error.subs(big),q)}
    state={P:0,a:a,k:1,t:0,y:-1,v:big[v],c:cs.subs(big),
           m:(q+2*v**2).subs(big),d:ds.subs(big)}
    state[b]=state[c]
    state[z]=zs.subs(big).subs(state)
    ck(u7.xreplace(state).subs(H,Rat(1,2))+98)
    small={a:0,k:0}
    ck(f.subs(k,0)-10*a)
    ck(release(G).subs(small)-64*l*(13*v+9)/3)
    small[v]=-Rat(9,13)
    small[q]=solve(error.subs(small),q)
    small.update({J:2,S:0,x:0})
    state={P:0,a:0,k:0,t:1,y:1,v:small[v],c:cs.subs(small),
           m:(q+2*v**2).subs(small),d:ds.subs(small)}
    state[b]=state[c]
    state[z]=zs.subs(small).subs(state)
    ck(state[z]-Rat(1,2))
    ck(state[b]);ck(state[c]);ck(state[d]-l/4);ck(state[m]-Rat(571,338))
    ck(u7.xreplace(state)+(39*l**2+1478)/13)
    print('Nonzero T excluded at pressure zero')  # T scaled to one over C

def zero_twist():
    L,D0,sol=divchart(0)
    D0[c]=s.factor(D0[c]+L[0]/32)
    ck(D0[v]-(-J*l+16*S*k)/8)
    F=s.factor((L[2]+16*L[3]+12*a*L[0])/24)
    ck(F.diff(m)+16*S)
    ck(L[1]+3*a*L[0]/4-3*F/2+l*(J**2-2*J*k+8*S*a+8*k**2+2*z)/6)
    sm=solve(F,m)
    expr=s.factor(L[0].subs(m,sm))
    ck(expr.diff(c)+16*(4*S+l))
    cc=solve(expr,c)
    test=s.factor((field(cc,D0)-D0[c]).subs(c,cc))
    num=s.cancel(test*96*S*(4*S+l)**2)
    assert s.denom(num)==1
    ck(num.diff(a,2)/2-2304*S**2*k**2*(2*S+l))
    ck(num.diff(v,2));ck(num.diff(v,a))
    ck(num.subs(k,0)-S**2*(3072*S**3-1344*S**2*l-1488*S*l*l-252*l**3))
    print('At l=1 and S=-3/8 numerator',num.subs({k:0,l:1,S:-Rat(3,8)}))
    assert num.subs({k:0,l:1,S:-Rat(3,8)})!=0
    i,j,r,A,B=s.symbols('i j r A B')
    val=test.subs({l:0,S:r**2,k:i*r**2,J:j*r**3,a:A-i*i*r*r/8,v:B-i*r*r/2})
    cp=s.Poly(s.cancel(-192*val/r**4),r)
    assert cp.degree()==4
    ck(cp.nth(4)-27*i**6);ck(cp.nth(0).subs(i,0)+384)
    print('S nonzero, l zero, quartic checked')
    # S=0, l=1
    aa={k:0,S:0,l:1}
    ck(F.subs({S:0,l:1})+3*k*k)
    Lr=[s.factor(f.subs(aa)) for f in L]
    ck(Lr[0].diff(c)+16)
    solc=solve(Lr[0],c)
    solz=-J**2/2
    ob=s.factor(Lr[2].subs({c:solc,z:solz}))
    ck(D0[c].subs(aa)+J*a/8)
    sm=solve(solc-a*v-q,m)
    ck(solc.diff(m)+J/3)
    q0=(-8*J*a+96*a**3+17)/32
    ck(s.factor(ob.subs(m,sm)).diff(v)-Rat(256,3)*J*(q-q0))
    base={P:0,t:0,k:0,y:J,b:c,d:sol.subs(aa)}
    vals={c:a*v+q0,m:sm.subs(q,q0),z:solz}
    const=23*J**3+192*J**2*a**2-1092*J*a+1173
    ck(ob.subs(vals)+const/(3*J))
    ck(u7.xreplace(base).subs(vals)-(2*a*const+9*J**2)/(8*J))
    # At J=0 the U derivative of f7 need not help. Its second derivative does.
    ck(ob.subs(J,0)+8*(48*a**2*v+3*a-8*m+16*v**2))
    dic={J:s.S.Zero,m:solve(ob.subs(J,0),m),c:solc.subs(J,0),z:0}
    val2=Ud(obs[2]).xreplace(base).xreplace(dic)
    ck(val2-80*(99*a*a+26*v)/3)
    at={i:s.sympify(s.sympify(i.xreplace(base)).xreplace(dic)).subs(v,-99*a*a/26) for i in X}
    ck(Ud(u7).xreplace(at)+3)
    print('l=1, S=0, both J cases checked')
    # S=l=0 and k=1
    aa={k:1,S:0,l:0}
    cs=H+3*a**3+a*(-J/4+v+Rat(3,2))
    ck(field(cs,D0).subs(aa)-D0[c].subs(aa))
    fs=[s.factor(f.subs(aa).subs(c,cs)) for f in L]
    ck(fs[0].subs(J,0)-32*(3*a*a+v))
    ck(fs[0].diff(m)+16*J/3)
    u=s.cancel(fs[2].subs(m,solve(fs[0],m))*(-3*J/32))
    cc=s.Poly(u,a)
    ck(cc.nth(3)-72*J*(J+4))
    ck(cc.nth(1).subs(J,-4)+144)
    print('k=1 translation checked')


def final_reduction():
    r,B=s.symbols('r B')
    R0=-y*v+12*a*a*v-2*m+4*v*v
    B0=y*a-12*a**3-4*a*v+4*c
    sub={P:0,t:0,k:0,b:c,d:6*a**3+2*a*v-a*y/2}
    uv={c:solve(B0-B,c),m:solve(R0-r,m)}
    def rd(f):return s.factor(s.sympify(f.xreplace(sub)).xreplace(uv))
    ck(rd(f6)-8*r*y/3)
    ck(rd(obs[2])+8*(-24*B*a*a*y+16*B*r-8*B*v*y+B*y*y-24*a*r*y)/3)
    ck(rd(u7).subs({B:0,y:0})+8*r*z/3)
    h=rd(Ud(obs[2]))
    ck(h.subs({B:0,y:0,z:0})+1280*r*r/3)
    ck(h.subs({r:0,y:0})+1280*B**2*(3*a*a+v)/3)
    ck(h.subs({r:0,y:24*a*a+8*v})-256*B**2*(3*a*a+v))
    values={i:rd(i).subs({r:0,y:0,v:-3*a*a}) for i in X}
    coeff=Ud(obs[2])
    value=sum(coeff.diff(x0).xreplace(values)*u.xreplace(values) for x0,u in zip(X,U))
    ck(value+768*B**3)
    print('Final relative equations and cubic coefficient checked')

if __name__=='__main__':
    check_orbits()
    comparison()
    comm()
    obs=[f6,f7,Ud(f6),defect(7)]
    u7=Ud(f7)
    riccati()
    nonzero_twist()
    zero_twist()
    final_reduction()
    print('All exact checks passed.')
