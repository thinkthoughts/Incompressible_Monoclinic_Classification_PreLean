"""A_0(0) transverse directions, directly from the translated frame equations."""
import json
from pathlib import Path
import sympy as sp
if not __debug__:raise ValueError('Enable assertions')
Mat=sp.Matrix
raw=json.loads(Path(__file__).with_name("contact.json").read_text())
r=sp.S.Half
old=Mat([r,-r,r,-r,-r,r,-1,-1,0,r/2]+[0]*14)
s=Mat([r,-r,0,-r,-r,0,0,0,1, 0,-1,0,-1,1,0,0,0,0, 0,2,2,0,0,0])
I=sp.eye(24)
def linearize(name):
    rows=[]
    for h in raw[name]:
        value=sp.S.Zero
        der=[sp.S.Zero]*24
        for n,d,*mon in h:
            a=sp.Rational(n,d)
            value+=a*sp.prod(s[j]-old[j] for j in mon)
            for i,j in enumerate(mon):
                der[j]+=a*sp.prod(s[k]-old[k] for k in mon[:i]+mon[i+1:])
        rows.append([value]+der)
    a=Mat(rows)
    return a[:,0],a[:,1:]
def chk(M):assert not any(M)
def basis(A):return A[list(A.T.rref()[1]),:]
def ker(A):return Mat.hstack(*A.nullspace())
def height(A):
    Z=sp.eye(A.cols)
    out=[]
    while Z.rank() and len(out)<=8:
        Z=Z*A
        out.append(Z.rank())
    return out
(h,H),(g,G),(t,T),(z,Z),(f,R)=map(linearize,['H','G','N','Z','eq'])
chk(h);chk(g);chk(t+z[:23,:]);chk(f)
chk(R[:,23])
# In the recorded chart slide along E,Z to fix 0,8 then subtract the base tangent.
B=Mat.hstack(sp.diag(*([1]*9+[2]*9+[3]*6))*s,z)
P=I-B*B[[0,8],:].inv()*I[[0,8],:]
Y=I[:,17]-I[:,19]-I[:,20]
P=(I-Y*I[17,:])*P
tangents=Mat.hstack(B,Y,I[:,23])
chk(R*tangents)
for D in (T+Z[:23,:],H[:23,:],G[:23,:]):
    chk(P[:23,:23]*D*tangents)
idx=[j for j in range(23) if j not in (0,8,17)]
A=[D[:23,:23] for D in (T+Z[:23,:],H,G)]
rows=basis(R[:,:23])
while True:
    more=basis(Mat.vstack(rows,*[rows*M for M in A]))
    if more.rows==rows.rows:break
    rows=more
K=ker(rows[:,idx])
assert K.shape==(20,8)
sel=list(K.T.rref()[1])
mats=[]
for M in A:
    v=(P[:23,:23]*M)[idx,idx]*K
    L=K[sel,:].inv()*v[sel,:]
    chk(v-K*L)
    mats.append(L)
assert list(map(height,mats))==[[4,1,0],[6,4,2,1,0],[2,0]]
B=sp.eye(8)
for r in [6,4,2,1,0]:
    B=basis(Mat.vstack(*[B*M for M in mats]))
    assert B.rows==r
vec=sp.zeros(24,2)
for j,c in enumerate([{1:1,3:-1,10:-1,12:-1,13:1,19:4,20:4},
                      {2:1,5:1,6:2,7:2,11:1,14:-1,15:2,16:-2,21:-2,22:-2}]):
    for n,u in c.items():vec[n,j]=u
v=K*ker(Mat.vstack(*mats))
assert v.cols==2 and vec.rank()==2 and v.row_join(vec[idx,:]).rank()==2
print("A_0(0) relative kernel of dimension eight, joint ranks 6,4,2,1,0 and both fixed directions checked.")
