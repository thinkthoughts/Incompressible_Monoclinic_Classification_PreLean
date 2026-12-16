from cone import *

def go():
    lower=[]
    saved=[]
    for A,yc,pol in cone(5):
        k=len(yc)-1
        L=mtx(k);V=Mat.hstack(*L.nullspace())
        H=stack(V[:24,:],sp.zeros(18,V.cols))
        C=L.row_join(2*H)
        rhs=counter(A,yc[:-1])(shift(poly()),k,2)
        prev=[]
        for i,g in lower:
            def part(rest,idx=0):
                if not rest:yield A.one
                if rest>0:
                    for a0 in range(idx,8):
                        for b0 in part(rest-(1 if a0<3 else 2),a0):yield A.gens[a0]*b0
            prev += [g*x for x in part(k-i)]
        ms,B=columns(rhs+prev)
        ix=list(C.T.rref()[1]);js=list(C.rref()[1])
        Zs=-sp.eye(C.cols)[:,js]*C[ix,js].inv()*B[ix,:]
        def reduced(D,L):
            L=basis(L).rref()[0]
            E=D-D[:,list(L.rref()[1])]*L if L.rows else D
            return basis(E).rref()[0]
        prv=B[42:,:]
        rsl=reduced(C*Zs+B[:42,:],prv)
        lg=reduced(Zs[26:,:],stack(prv,rsl))
        more=reduced(ker(L.T).T*B[:42,:],stack(prv,rsl))
        eq=fromcols(A,ms,rsl)

        size=[3,5,4,2,1][k-1]
        assert V.cols==size and len(js)==26
        assert (len(pol),len(prev),rsl.rows)==[(0,0,0),(0,0,0),(2,0,2),(11,6,5),(17,37,2)][k-1]
        assert lg.rows==more.rows==0
        print("B weight",k,"nullity",size,"relations",rsl.rows,"no nilpotent term")
        lower.extend([(k,x) for x in eq])
        saved.append(([q.as_expr() for q in eq],[],[q.as_expr() for q in yc[-1]]))
    lam=sp.Symbol("lambda")
    assert sp.factor((Q*A_global).charpoly().as_expr())==lam**3*(lam-2)*(lam+2)**3*(lam+4)**5*(lam+6)**4*(lam+8)**3*(lam+10)*(lam+12)**2*(lam+14)*(lam+16)
    assert all(len(mtx(k).rref()[1])==26 for k in (6,7,8))
    return saved
A_global=A
from cone import *

Qp=QQ.convert
def eval_proj(yc,A,K):
    ev=counter(A,yc)
    H,Zsh,Hg=shift(normal+[[]]),shift(Z),shift(walk[1])
    M0=U[[0,2],:].inv()
    def proj(H):
        B=[(A.zero,A.zero)]; qs=[[A.zero]*24]
        Z0=[None]
        for n in range(1,K+1):
            q=ev(H,n)
            Z0.append(ev(Zsh,n))
            for i in range(1,n):
                y,z=B[i]
                q=[v-y*f*t-z*h for v,t,f,h in zip(q,yc[n-i],weights,Z0[n-i])]
            y,z=[sum((q[j]*Qp(M0[l,i]) for i,j in enumerate([0,2])),A.zero) for l in range(2)]
            B.append([y,z]);q=[v-y*Qp(U[i,0])-z*Qp(U[i,1]) for i,v in enumerate(q)]
            qs.append(q)
        return B,qs
    return *proj(H),*proj(Hg)
def normalize(yc,A,K):
    tn,tg,gn,gg=eval_proj(yc,A,K)
    q=[A.one/4];nu=[A.zero];sig=[A.one];z=[None]
    for k in range(1,K+1):
        x=yc[k]
        r1,r2=tn[k];w1,w2=gn[k]
        a=(x[3]-x[1]-x[0]-x[4])/2-x[8]+r1-r2
        b=(-x[24]-x[6]-x[7])/2
        c=(-x[0]+x[4]+x[1]+x[3])/4
        d=-x[2]+x[5]+w1-w2
        e=x[0]+x[4]
        f=(-x[24]-x[25]+x[2]+x[5])/2
        z.append((a,b,c,d,e,f))
        qq=-c;uu=a;ss=A.zero
        for i in range(1,k+1):
            a,b,c,d,e,f=z[i]
            qq+=(b-f)*q[k-i]+e*sum(q[j]*q[k-i-j] for j in range(k-i+1))
            uu+=d*q[k-i]+b*nu[k-i]+e*sum(q[j]*nu[k-i-j] for j in range(k-i+1))
            ss-=b*sig[k-i]+e*sum(q[j]*sig[k-i-j] for j in range(k-i+1))
        q.append(qq/(k+2))
        if k==1:
            # a_1+d_1/4 vanishes.
            assert not uu,uu
            nu.append(A.zero)
        else:nu.append(uu/(k-1))
        sig.append(ss/k)
    out=[None]
    for n in range(1,K+1):
        h=tg[n].copy()
        for i in range(n):h=[t+q[i]*v-nu[i]*(n-i)*j for t,v,j in zip(h,gg[n-i],yc[n-i])]
        out.append(h)
    norm=[None]+[[sum((sig[i]*out[n-i][j] for i in range(n)),A.zero) for j in range(23)] for n in range(1,K+1)]
    return norm,gg,q,nu,sig

def proof():
    pck=go()
    A,*xs=ring(names,QQ)
    yc=[None]+[[A.from_expr(t) for t in c[2]] for c in pck]
    V,H,q,v,sig=normalize(yc,A,5)
    assert not any(V[1])
    return pck,[None]+[[x.as_expr() for x in h] for h in V[1:]]
