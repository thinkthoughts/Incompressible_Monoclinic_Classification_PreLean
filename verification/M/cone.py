from mark import *
from functools import lru_cache
sel={1:[0,3,6],2:[1,2,3,4,6],3:[0,1,3,5],4:[0,1],5:[0]}
read=stack(trow,j,p,one[8,:],one[17,:],one[23,:],one[10,:]).row_join(sp.zeros(7,2))
def shift(H):
    rows=[]
    for row in H:
        r={}
        for m,c0 in row:
            d={():c0}
            for i in m:
                h={}
                for n,b in d.items():
                    if i<24 and S[i]:h[n]=h.get(n,QQ.zero)+b*QQ.convert(S[i])
                    u=tuple(sorted(n+(i,)))
                    h[u]=h.get(u,QQ.zero)+b
                d=h
            for n,b in d.items():r[n]=r.get(n,QQ.zero)+b
        rows.append([(n,c) for n,c in r.items() if c])
    return rows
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
names='a b c d e f g h i j k l m n o'
def cone(upto=6):
    A,*xs=ring(names,QQ)
    yc=[None]
    H=shift(poly())
    pos=0
    for k in range(1,upto+1):
        rhs=counter(A,yc)(H,k,2)
        L=mtx(k)
        ix=list(L.T.rref()[1])
        B=stack(L[ix,:],read[sel.get(k,[]),:])
        assert B.rows==26
        ms,R0=columns(rhs)
        inv=B.inv()
        sol=-inv[:,:len(ix)]*R0[ix,:]
        V=inv[:,len(ix):]
        check(L*V)
        W=basis(L*sol+R0).rref()[0]
        Xs=fromcols(A,ms,sol)
        P0=fromcols(A,ms,W)
        for b0,v0 in zip(xs[pos:pos+V.cols],V.columnspace()):
            Xs=[t0+b0*QQ.convert(d0) for t0,d0 in zip(Xs,v0)]
        yc.append(Xs)
        pos+=V.cols
        yield A,yc,P0
if __name__=='__main__':
    for A,yc,P0 in cone(7):
        print(len(yc)-1,'eq',len(P0),'terms',sum(map(len,yc[-1])),flush=True)
        for f in P0[:5]:print(sp.factor(f.as_expr()))

