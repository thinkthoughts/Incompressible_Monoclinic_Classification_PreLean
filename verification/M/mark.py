from station import *
Z=rotation+[[]]
S=T.subs({a:1,s:0,z0:0,y:0,W0:0})
A=jac(walk[0],S)-4*E-jac(Z,S)
G=jac(walk[1],S)
R=jac(ff,S)
N=jac(normal,S)
U=Mat.hstack(E*S,evaluate(Z,S))
J=one[[0,2],:]
P=(J*U).inv()*J
Q=one-U*P
def mtx(k):
    return stack(A+2*k*one,R,J).row_join(stack(U,sp.zeros(18,2)))
def poly():
    H=[[(m,QQ.convert(c)) for m,c in h] for h in walk[0]+ff]+[[],[]]
    for i in range(24):
        H[i].append(((24,i),QQ.convert(E[i,i])))
        H[i].append(((i,),-4*QQ.convert(E[i,i])))
        for m,z in Z[i]:
            H[i].append((m,-QQ.convert(z)))
            H[i].append(((25,)+m,QQ.convert(z)))
    return H
if __name__=='__main__':
    O=close(R,[A,G])
    for k in range(1,8):
        L=mtx(k)
        K=stack(O,J,Q*A+2*k*one)
        v=L.nullspace()
        print(k,len(v),len(K.nullspace()),[i for i in range(26) if i not in L.rref()[1]])
        if v:
            V=Mat.hstack(*v)[:24,:];print("stack",stack(p,j,trow,one[8,:],one[17,:],one[23,:])*V)
            print("e",V[:9,:]);print("G",(Q*G*V).rank())
    print([len(h) for h in poly()])
