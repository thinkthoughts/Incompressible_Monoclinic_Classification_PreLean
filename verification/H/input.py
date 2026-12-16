from seeds import *
from pathlib import Path
# Coordinates x,q,r in a frame. Polynomial changes, with t=-tau.
xx=coords[:9]
t=-tau
D=H+[[t*f+base*v for f,v in zip(n0,V)]]
P=list(map(poly,list(phase(X))))
P+= [diff(P[5],h1)-h0[5]]+[diff(P[j],n0) for j in range(1,9)]
P+= [diff(P[j],n0) for j in [9,12,13,15,16]]
assert len(P)==23
assert P[17]==0
print("phase",list(map(len,P)))
def brackets17():
 out=[]
 for i,j in pairs:
    for k in range(18 if j==1 else 17,23):
        c=brackets[i,j]
        r=diff(D[j][k],D[i])-diff(D[i][k],D[j])
        if j==1:
            r-=c[0]*D[0][k]+c[1]*D[1][k]+D[2][k]
        else:
            r=t*r-diff(t,D[i])*D[2][k]-t*t*(c[0]*D[0][k]+c[1]*D[1][k])-t*c[2]*D[2][k]
        out.append(r)
 return out
if __name__=='__main__':
 R=brackets17()
 print("defect sizes",list(map(len,R)))
 with open("terms","w") as out:
    for f in sum(D,[])+P+R:
        print(len(f),file=out)
        for m,c in f.items():
            inds=[i for i,k in enumerate(m) for _ in range(k)]
            assert 23 not in inds
            print(c.numerator,c.denominator,len(inds),*inds,file=out)


# Two polynomial multipliers of the spin pole. Real and imaginary components
# are checked as polynomial identities over QQ before complexification.
dm=comm(h0,V)[18]
dn=comm(h1,V)[18]-diff(tau,h0)
kr=-coords[1]-coords[3]
ki=coords[0]-coords[4]
jr=2*coords[5]-coords[7]
ji=coords[6]-2*coords[2]
assert not modtau(2*dm+kr*jr-ki*ji)
assert not modtau(2*dn+kr*ji+ki*jr)
assert V[18]==0
assert all(not diff(v,V) for v in V)
print("Verified the two pressure multipliers of the spin derivative.")

