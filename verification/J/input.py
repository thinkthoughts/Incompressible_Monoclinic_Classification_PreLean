from seeds import *
from pathlib import Path
# Coordinates x,q,r in a frame. Polynomial changes, with t=-tau.
xx=coords[:9]
t=-tau
D=H+[[t*f+base*v for f,v in zip(n0,V)]]
P=list(map(poly,list(phase(X))))
P+= [diff(P[5],h1)-h0[5]]+[diff(P[j],n0) for j in range(1,9)]
P+= [diff(P[j],n0) for j in [9,12,13,15,16]]
assert P[17]==0
assert len(P)==23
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

