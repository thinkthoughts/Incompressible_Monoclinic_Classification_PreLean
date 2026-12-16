"""The D_{-2} cone. Exact arithmetic on shifted frame polynomials."""
import json
from pathlib import Path
from functools import lru_cache
import sympy as sp
from sympy.polys.rings import ring
from sympy import QQ,Matrix as Mat
if not __debug__:raise ValueError('Enable assertions')
stack=Mat.vstack
one=sp.eye(24)
S=Mat([sp.S.Half,-sp.S.Half,sp.S.Half,-sp.S.Half,-sp.S.Half,sp.S.Half,-1,-1,0,sp.Rational(1,4)]+[0]*14)
weights=[1]*9+[2]*9+[3]*6
E=sp.diag(*weights)
raw=json.loads(Path(__file__).with_name("contact.json").read_text())
def read(label):return [[(tuple(mm),QQ(n,d)) for n,d,*mm in row] for row in raw[label]]
H,G,T,Z,ff=map(read,('H','G','N','Z','eq'))
def constant(rows):return Mat([sp.Rational(dict(row).get((),0)) for row in rows])
def jac(rows):return Mat([[sp.Rational(dict(row).get((j,),0)) for j in range(24)] for row in rows])
def basis(R):return R[list(R.T.rref()[1]),:]
def close(R,fields):
    B=basis(R)
    while True:
        C=basis(stack(B,*[B*f for f in fields]))
        if C.rows==B.rows:return C
        B=C
def ker(M):return Mat.hstack(sp.zeros(M.cols,0),*M.nullspace())
def ck(f):assert sp.expand(f)==0,sp.factor(f)
def chk(M):assert not any(M.applyfunc(sp.expand))
A=jac(H)-4*E-5*jac(Z)
R=jac(ff)
U=Mat.hstack(E*S,constant(Z))
J=one[[0,2],:]
Q=one-U*(J*U).inv()*J
F=-Q*A/2
K=ker(stack(close(R,[A]),J))
chk(constant(ff));chk(constant(H)-4*E*S-5*constant(Z))
chk(constant(G));chk(constant(T))
assert R[0,23]==-2
tn=jac(T)
tn=tn.col_join(-R[:1,:23]*tn/R[0,23])
l=sp.Symbol('lambda')
def spectrum(K):
    B=one[list(K.T.rref()[1]),:]
    chk(F*K-K*(B*K).inv()*B*F*K)
    return sp.factor(((B*K).inv()*B*F*K).charpoly(l).as_expr())
reduced=ker(stack(close(R,[A,jac(G),tn]),J))
sp0=(l-2)*(l-3)**2*(l-4)*(l-5)**4*(l-6)**2*(l-7)*(l-8)
ck(spectrum(reduced)-sp0);ck(spectrum(K)-sp0*(l-8))
print("Contact, orbit slice and both spectra checked.")
def mtx(k):return stack(A+2*k*one,R,J).row_join(stack(U,sp.zeros(18,2)))
@lru_cache(None)
def mat(r):
    B=(F-r*one)**4*K
    V=K*ker(B)
    ix=list(V.T.rref()[1])
    if ix:V=V*V[ix,:].inv()
    k=V.cols
    C=mtx(r).row_join(stack(2*V,sp.zeros(18,k))).col_join(one[ix,:].row_join(sp.zeros(k,2+k)))
    js=list(C.T.rref()[1])
    assert len(js)==C.cols,(r,C.cols,len(js))
    inv=C[js,:].inv()*sp.eye(C.rows)[js,:]
    chk(inv*C-sp.eye(C.cols))
    return ix,V,C,inv
assert [mat(n)[0] for n in range(1,9)]==[[],[6],[3,6],[1],[1,3,5,6],[1,3],[1],[1,3]]
def build():
    h=[row[:] for row in H+ff]+[[],[]]
    for j in range(24):
        h[j].extend([((j,),QQ(-4*weights[j])),((24,j),QQ(weights[j])),((24,),QQ.convert(E[j,j]*S[j]))])
        for mm,w in Z[j]:h[j].extend([(mm,-5*w),((25,)+mm,w)])
    return h
def counter(A,yc):
    @lru_cache(None)
    def val(m,k):
        if not m:return A.one if k==0 else A.zero
        if k<len(m):return A.zero
        if len(m)==1:return yc[k][m[0]] if k<len(yc) else A.zero
        return sum((yc[j][m[0]]*val(m[1:],k-j) for j in range(1,min(k-len(m)+2,len(yc))) if yc[j][m[0]]),A.zero)
    def ev(H,k,mindeg=0):
        return [sum((val(m,k)*c for m,c in h if mindeg<=len(m)<=k),A.zero) for h in H]
    return ev
def columns(rows):
    ms=sorted(set(m for h in rows for m in h))
    B=Mat([[sp.Rational(r.get(m,0)) for m in ms] for r in rows]) if ms else sp.zeros(len(rows),0)
    return ms,B
def fromcols(A,ms,B):
    return [A.from_dict({m:QQ.convert(z) for z,m in zip(row,ms) if z}) for row in B.tolist()]
names='a b c d e f g h i j k l m'
wg=(2,3,3,4,5,5,5,5,6,6,7,8,8)
D,*xs=ring(names,QQ)
def mv(B,xx):
 return [sum((q*QQ.convert(u) for q,u in zip(xx,row) if u and q),D.zero) for row in B.tolist()]
def dr(dd,x):return sum((q*x.diff(i) for i,q in enumerate(dd) if q),D.zero)
def calc(end):
 yc=[None]
 H=build()
 dd=[];rels=[]
 for k0 in range(1,end+1):
  ix,V,C,inv=mat(k0)
  rhs=counter(D,yc)(H,k0,2)
  rest=[-g0 for g0 in rhs]+xs[len(dd):len(dd)+len(ix)]
  tmp=mv(inv,rest)
  sol=tmp[:]
  while any(tmp):
   der=[-2*dr(dd,u0) for u0 in tmp[:24]]
   tmp=mv(inv[:,:24],der)
   sol=[g0+v0 for g0,v0 in zip(sol,tmp)]

  dd.extend(sol[26:]);yc.append(sol[:26])
  rest[:24]=[g0-2*dr(dd,u0) for g0,u0 in zip(rest[:24],sol[:24])]
  chk=[g0-v0 for g0,v0 in zip(mv(C[:,:26],sol[:26]),rest)]
  new=[g0 for g0 in chk if g0]
  ms,ar=columns(new)
  if ms:rels.extend(fromcols(D,ms,basis(ar).rref()[0]))
  if k0<=8:assert not new
  if k0==10:initial=rels[:]
  if k0==12:r12=rels[:]
 return yc,dd,rels,initial,r12
def partial(row,i):
 return [(m[:m.index(i)]+m[m.index(i)+1:],u*m.count(i)) for m,u in row if i in m]
def along(row,field):
 d={}
 for j in range(len(field)):
  for m,u in partial(row,j):
   for m1,v in field[j]:
    ids=tuple(sorted(m+m1))
    d[ids]=d.get(ids,0)+u*v
 return [(m,u) for m,u in d.items() if u]
def check8(yc):
 ev=counter(D,yc[:9])
 def run(h0):
  der=[partial(h0,j) for j in range(24)]
  cols=[ev(der,j) for j in range(9)]
  coln=[ev(T,j) for j in range(9)]
  return [(sum((v*w for j in range(n+1) for v,w in zip(cols[j],coln[n-j])),D.zero),cols[n][-1]) for n in range(9)]
 h1,h2=run(along(ff[0],H)),run(ff[0])
 return [sum((h1[i][0]*h2[n-i][1]-h1[i][1]*h2[n-i][0] for i in range(n+1)),D.zero).as_expr() for n in range(9)]
X=sp.symbols(names)
a,b,c,d,e,f,g,h,i,j,k,ll,m=X
yc,delta,relations,initial,r12=calc(14)
print("Reconstructed signed columns through 14, keeping both possible Jordan blocks.")
def linspan(rows,target):
    if not target:return
    poly=[sp.Poly(y,*X,domain=sp.QQ).as_dict() for y in [*rows,target]]
    ms=sorted(set().union(*poly))
    B=Mat([[row.get(t,0) for t in ms] for row in poly])
    assert len(B[:-1,:].rref()[1])==len(B.rref()[1]),target
xi=5*a*b-e+2*f
assert [g0.as_expr() for g0 in delta[:11]]==[0,0,0,0,2*xi,xi,0,sp.expand(-3*xi/2),0,0,sp.expand(-7*a*xi)]
linspan([g0.as_expr() for g0 in initial],xi*(45*a*b-19*e+18*f+g))
zeta=20*a**2*d-65*a*b*b+68*a*b*c-5*a*i+31*a*j-34*b*f-7*b*g+19*b*h+17*c*f-6*d**2-2*ll+10*m
s5={e:5*a*b+2*f}
for y0,v0 in zip(delta[-2:],[5,1]):ck(22*y0.as_expr().xreplace(s5)+v0*zeta)
extra=check8(yc)
assert not any(extra[:8])
ck(11*extra[8].xreplace(s5)-4320*zeta)
s8={**s5,ll:sp.expand(ll+zeta/2)}
linspan([t.as_expr().xreplace(s8) for t in r12],b**4)
print("Jordan corrections, the normal derivative of H(h0), and the b fourth power checked.")
s9={**s8,b:sp.S.Zero,e:2*f}
def rr(q):return sp.expand(q.xreplace(s9).subs(b,0))
vs=[a,c,d,f,g,h,i,j,k,m]
vw=[2,3,4,5,5,5,6,6,7,8]
A0,*us=ring(vs,QQ)
simple=[None]+[[A0.from_expr(rr(x.as_expr())) for x in row] for row in yc[1:]]
def solve_velocities():
    ev=counter(A0,simple)
    def act(M,xx):
        return [sum((q*QQ.convert(z0) for q,z0 in zip(xx,row) if z0 and q),A0.zero) for row in M.tolist()]
    lin=Mat([sum(row[n] for row in simple[1:9]).as_expr() for n in range(23)]).jacobian(vs).subs(dict.fromkeys(vs,0))
    B=lin.row_join(U[:23,:])
    ix=list(B.T.rref()[1])
    assert ix==[0,1,2,3,5,6,7,8,9,10,11,17]
    solve=B[ix,:].inv()*sp.eye(23)[ix,:]
    resid=[rr(t.as_expr()) for t in relations]
    def velocities(field,deg):
        vel=[[A0.zero]*12]
        for n in range(1,14):
            rhs=ev(field,n)
            for j0 in range(1,n):
                prev=vel[j0]
                nu=n-j0
                if prev[-1]:rhs=[w-u*prev[-1] for w,u in zip(rhs,ev(Z,nu))]
                if prev[-2]:rhs=[w-u*prev[-2]*q for w,u,q in zip(rhs,simple[nu],weights)]
                for jj,wt0 in enumerate(vw):
                    if prev[jj]:
                        assert nu+wt0<=14
                        rhs=[w-u.diff(jj)*prev[jj] for w,u in zip(rhs,simple[nu+wt0])]
            sol=act(solve,rhs);vel.append(sol)
            residual=[u-v0 for u,v0 in zip(rhs,act(B,sol))]
            resid.extend(y0.as_expr() for y0 in residual if y0)
        return [vel[w0+deg][i0].as_expr() for i0,w0 in enumerate(vw)]
    return velocities(T,3),velocities(G[:23],5),resid
v1,v2,rows=solve_velocities()
def op(f0,vector):return sp.expand(sum(f0.diff(u)*v for u,v in zip(vs,vector)))
I0=6*a*d-i+3*j
J0=i-j
K0=84*a*f+29*c*d+12*k
B0=6*a*c+f/3+2*h
C0=op(B0,v1)
ck(C0-(200*a*a*d-6*a*c*c+26*a*i+234*a*j+671*c*f/3-6*c*g-2*c*h-60*d*d+80*m))
def transport(I,J,K,B,C):
    return [
        (3*B/2+4*f+3*g,-K/3),
        (6*J,0),
        (c*d,0),
        (c*f,(63*B*g-450*J*d+7*K*c-720*f*f+126*g*g)/120),
        (2*c*g,-2*g*g),
        (2*I*c,-I*(9*B+6*f+16*g)/2),
        (-I*c/2+J*c+4*d*f,-I*(24*B+16*f+71*g)/40),
        ((27*B*g+450*J*d+13*K*c+720*f*f+54*g*g)/10,-4*K*g),
        (C,-2*B*g)]
for h0,(u0,v0) in zip([a,c,d,f,g,I0,J0,K0,B0],transport(I0,J0,K0,B0,C0)):
    ck(op(h0,v1)-u0);ck(op(h0,v2)-v0)
ck(op(C0,v1)-(-73*B0*I0-12*B0*J0+B0*c**2-8*I0*a*c+4*I0*f/3-839*I0*g/6+368*J0*f-48*J0*g+20*K0*d/9-16*a*d*f-6*c**2*g+20*c*d**2))
print("Both motions recovered. All ten transport rows checked.")
I1,J1,K1,B1,C1=sp.symbols("I J K B C")
def convert(p):
 return sp.expand(p.xreplace(transform))
transform={}
for t0,u0,w0 in [(J0,J1,i),(I0,I1,j),(K0,K1,k),(B0,B1,h),(C0,C1,m)]:
    p0=convert(t0)-u0
    x0=sp.expand(w0-p0/p0.diff(w0))
    transform={key:sp.expand(value.subs(w0,x0)) for key,value in transform.items()}|{w0:x0}
for n0,u0 in zip([I0,J0,K0,B0,C0],[I1,J1,K1,B1,C1]):ck(convert(n0)-u0)
def wt1(q):
    return sum(v*w for v,w in zip(sp.Poly(q,*vs).monoms()[0],vw))
table={n0:[convert(t) for t in rows if t and wt1(t)==n0] for n0 in [11,12,13,14]}
X=(a,c,d,f,g,I1,J1,K1,B1,C1)
def tests(I,J,K,B,C):
    def check(n0,sub,*fs):
        ls=[sp.expand(t.xreplace(sub)) for t in table[n0]]
        for u0 in fs:linspan(ls,u0)
    check(11,{},I*g,I*(3*B+2*f))
    check(13,{},5*I*K+84*d*d*g)
    check(14,{},189*B*d*g+36*I*I*a-144*I*d*d-1350*J*d*d+2*K*K+21*K*c*d-2160*d*f*f+720*d*f*g+378*d*g*g)
    check(12,{K:0,g:0,f:0,B:0,C:0,a:0,d:0},48*I**2-327*I*J+28*I*c*c-798*J**2,I**2-35*I*J+4*I*c*c-114*J**2)
    check(12,{K:0,g:0,f:0,B:0,C:0,J:0,c:0},I*I)
    ss={I:0,K:0,g:0,f:0,J:0}
    check(12,ss,B*c*d,C*d)
    check(13,ss,B*d*d)
    check(13,{**ss,d:0},B*C)
    check(12,{I:0,K:0,d:0},108*B*a*g-11172*J*J+10080*a*f*f+216*a*g*g)
tests(I1,J1,K1,B1,C1)
print("All the required residuals verified by rational row membership.")
def setcase(sub):
    return [None]+[[D.from_expr(sp.sympify(convert(q.as_expr()).xreplace(sub))) for q in row] for row in simple[1:9]]
def finish_power(sub,end,pow0):
    curve=setcase(sub)
    for n0 in range(9,end+1):
        ix,V,C,inv=mat(n0)
        rhs=counter(D,curve)(build(),n0,2)
        sol=mv(-inv,rhs)
        residual=[y+u for y,u in zip(rhs,mv(C,sol))]
        curve.append(sol)
        if n0<end:assert not any(residual)
        else:
            assert any(residual)
            assert all(not p or not sp.cancel(p.as_expr()/pow0).free_symbols for p in residual)
    print("Nonzero multiple of",pow0,"at weight",end)
ss={I1:0,K1:0,J1:0,f:0,g:0,c:0,C1:0}
finish_power({**ss,B1:0},16,d**4)
finish_power({**ss,d:0,B1:2*h},15,h**3)
def compare():
    branch=setcase({I1:0,d:0,J1:0,K1:0,f:0,B1:-2*g,C1:-4*c*g})
    r0=sp.Symbol('r')
    array=S+sum((Mat([x0.as_expr() for x0 in row[:24]])*r0**i0 for i0,row in enumerate(branch[1:],1)),sp.zeros(24,1))
    def cut(p0):return sp.expand(sp.Poly(p0,r0).rem(sp.Poly(r0**9,r0)).as_expr())
    A=array[2]+array[5];D0=array[6];t=array[8];R0=-array[10]
    u=cut(A/2-(A-D0)*t);v=cut(A/2+(A-D0)*t)
    k0=cut((v-u)/2-(v-D0)*t)
    y0=cut(-2*R0*t)
    b0=cut(-2*t*t-y0+4*R0*t)
    a0=(-(1+2*t)*u*u+(1+2*t)*u*D0+(1-2*t)*v*v-(1-2*t)*v*D0-4*D0**2*t-2*t*t+2*R0*t)/2
    ht=sp.S.Half
    raw0=Mat([ht,-ht,u,-ht,-ht,v,D0,D0,t,(2*u*v-A*D0-D0**2-t+R0)/2,-R0,k0,-R0,R0,(u-v)*t-k0,D0*t,-D0*t,y0,a0,b0,b0,D0*(y0-t*t),D0*(y0-t*t),4*t**3-12*R0*t*t])
    for q in array-raw0:ck(cut(q))
    print("All 24 entries match the translating family through weight eight.")
compare()

def other_end():
    # The shift from D_{-2} to D_0 adds one in slots 6 and 7.
    def translate(row):
        p={}
        for ids,w in row:
            h0={():w}
            for n0 in ids:
                new={}
                for key,w0 in h0.items():
                    new[key+(n0,)]=new.get(key+(n0,),0)+w0
                    if n0 in [6,7]:new[key]=new.get(key,0)+w0
                h0=new
            for key,w0 in h0.items():p[key]=p.get(key,0)+w0
        return [(key,w0) for key,w0 in p.items() if w0]
    h0,g0,t0,z0,eq=([translate(row) for row in v0] for v0 in [H,G,T,Z,ff])
    s0=S.copy();s0[6]=s0[7]=0
    B=Mat.hstack(E*s0,constant(z0))
    A=jac(h0)-jac(z0);R=jac(eq);n0=jac(t0)
    chk(constant(h0)-B[:,1]);chk(constant(g0));chk(constant(t0));chk(constant(eq))
    assert R[0,23]==-1
    n0=n0.col_join(-R[:1,:23]*n0/R[0,23])
    F=-(one-B*(J*B).inv()*J)*A/2
    V=ker(stack(close(R,[A,jac(g0),n0]),J))
    Y=one[list(V.T.rref()[1]),:]
    op0=(Y*V).inv()*Y*F*V
    chk(V*op0-F*V)
    ck(op0.charpoly(l).as_expr()-l**5*(l-1)**7*(l+1)**2*(l-2))
    assert ker(stack(close(R,[A]),J)).cols==V.cols
    def space(j):
        M=V*ker((F-j*one)**4*V)
        ix=list(M.T.rref()[1])
        return ix,M*M[ix,:].inv()
    # The surviving positive ray is detected by an invariant linear form.
    ix1,W1=space(1)
    assert W1.cols==7
    chk(((one[1,:]-one[3,:])/3+one[5,:])*(F-one)*W1)
    ix0,W0=space(0)
    assert ix0==[1,3,5,6,9]
    Q=one-B*(J*B).inv()*J
    chk((F+one)*Q*jac(g0)*W0)
    assert (Q*jac(g0)*W0).rref()[1]==(2,)
    assert ker(Q*jac(g0)*W0)==sp.eye(5)[:,[0,1,3,4]]
    M=W0[:,[0,1,3,4]]
    for vel in [F,Q*jac(g0),Q*n0]:
        chk(vel*M-M*(vel*M)[[1,3,6,9],:])
    def mx(n):
        return stack(A+2*n*one,R,J).row_join(stack(B,sp.zeros(18,2)))
    assert ker(mx(-1)).T.rref()[1]==(6,)
    tangent=sp.zeros(24,1);tangent[6]=tangent[7]=1;tangent[9]=-sp.S.Half
    chk(stack(R,J,F+one)*tangent)
    tab=[row[:] for row in h0+eq]+[[],[]]
    for t in range(24):
        tab[t].extend([((24,t),QQ(weights[t])),((24,),QQ.convert(weights[t]*s0[t]))])
        for mon,cc in z0[t]:tab[t].extend([(mon,-cc),((25,)+mon,cc)])
    curve=[None]
    pos=0
    tests=[]
    for n in range(1,5):
        rhs=counter(D,curve)(tab,n,2)
        Z0=mx(n)
        ix=list(Z0.T.rref()[1]);js=list(ker(Z0).T.rref()[1])
        assert js==[[1,3,5,6],[1],[],[]][n-1]
        mat0=Z0[ix,:].col_join(sp.eye(26)[js,:])
        sol=mv(mat0.inv(),[-rhs[j] for j in ix]+xs[pos:pos+len(js)])
        curve.append(sol);pos+=len(js)
        ms,rels=columns([r0+t1 for r0,t1 in zip(rhs,mv(Z0,sol))])
        if ms:tests.extend([x.as_expr() for x in fromcols(D,ms,basis(rels).rref()[0])])
        assert len(tests)==[0,1,5,18][n-1]
    assert len(tests)==18
    assert [u0.as_expr() for u0 in curve[1][:9]]==[0,a,0,b,a+b,c,d,d-b,-3*a/4+b+c/2-d]
    for n,v0 in enumerate((a,b,c,d,e)):
        sub=dict.fromkeys((a,b,c,d,e)[:n],0)|{v0:1}
        gb=sp.groebner([u0.xreplace(sub) for u0 in tests],e,d,c,b,a,domain=sp.QQ,order='grevlex')
        assert list(gb)==([e,d] if n==2 else [1])
    print("D_0 spectrum and both signed ray tests verified.")
    print("The positive linear form and the four zero directions agree.")
    return M,B,s0,A,R,h0,g0,t0,z0,eq,tab
center_input=other_end()
