"""The sliced B mark has strictly negative horizontal rates."""
from transfer import *
S=mark(sp.S.One,sp.S.One,sp.S.One,sp.S.Zero)
Z=rotation+[[]]
DZ=jac(Z,S)
F=jac(walk[0],S)-4*E-DZ
G=jac(walk[1],S)
R=jac(ff,S)
O=close(R,[F,G])
U0=Mat.hstack(E*S,evaluate(Z,S))
J=one[[0,2],:]
P=(J*U0).inv()*J
Q=one-U0*P
def test():
    x=sp.Symbol('x')
    assert char(ker(stack(O,J)),Q*F)==x*(x-2)*(x+2)**3*(x+4)**5*(x+6)**4*(x+8)**2*(x+10)
    # Vertical corrections along an arc, left as two unprojected unknowns.
    for rate in [2,0]:
        v=ker(stack(O,J,Q*F-rate*one))
        assert v.cols==1 and (trow*v)[0]
        v=v/(trow*v)[0]
        if rate==2:
            L=stack(F-4*one,R,J).row_join(stack(U0,sp.zeros(18,2)))
        else:
            L=stack(F,R,J,trow).row_join(stack(U0.row_join(v),sp.zeros(19,3)))
        rows=list(L.T.rref()[1])
        print("B rate",rate,"linear rank",len(rows),"pivots",rows)
        assert len(rows)==L.cols
        solve=L[rows,:].inv()

        V=[stack(S,sp.zeros(3,1)),stack(v,-P*F*v,Mat([0]))]
        # F_B already contains -Z. Both that term and the projection
        # correction use the full polynomial action on the higher slots.
        H=[h.copy() for h in walk[0]+ff]
        for i in range(24):
            H[i].append(((24,i),E[i,i]))
            H[i].extend((m,-z) for m,z in Z[i])
            H[i].extend(((25,)+m,z) for m,z in Z[i])
        final=2 if rate==2 else 4
        for k in range(2,final+1):
            @lru_cache(None)
            def val(m,n):
                if not m:return int(n==0)
                return sum(V[j][m[0]]*val(m[1:],n-j) for j in range(min(k,n+1)) if V[j][m[0]])
            y=Mat([sum(c*val(m,k) for m,c in h) for h in H]+[0]*(L.rows-40))
            for i in range(2,k):
                y[:24,:]+=V[i][26]*(k-i+1)*V[k-i+1][:24,:]
            sol=-solve*y[rows,:]
            er=L*sol+y
            if k<final:
                check(er)
                assert sol[26]==0
            else:
                assert er[24]==(-20 if rate==2 else sp.Rational(891,256))
                print("B degree",k,"first residual",er[24])
            V.append(stack(sol,Mat([0])) if rate==2 else sol)
            val.cache_clear()
        direct(V,rate)
    print("Full phase action and both B arc obstructions checked by direct substitution.")
def direct(V,rate):
    # Independently substitute the entire polynomial, including the last coefficient,
    # into the original fields. Do not use the assembled matrix or its residual.
    A,x=ring("x",QQ)
    u=[A.from_dict({(i,):QQ.convert(row[j]) for i,row in enumerate(V) if row[j]}) for j in range(27)]
    g=rate*x-u[26]
    @lru_cache(None)
    def mval(m):
        if not m:return A.one
        return u[m[0]]*mval(m[1:])
    def ev(row):return sum((mval(m)*QQ.convert(a) for m,a in row),A.zero)
    k=len(V)-1
    def zero(f,r):
        assert not any(c for (j,),c in f.items() if j<=r)
    for j in range(24):
        y=ev(walk[0][j])+(u[24]-4)*int(E[j,j])*u[j]+(u[25]-1)*ev(Z[j])-g*u[j].diff(x)
        zero(y,k)
    for h in ff:zero(ev(h),k-1)
    assert ev(ff[0]).get((k,),0)==QQ.convert(-20 if rate==2 else sp.Rational(891,256))
    if not rate:zero(u[0]+u[4]-x,k)
    for i in [0,2]:zero(u[i]-QQ.convert(S[i]),k)
if __name__=="__main__":test()
