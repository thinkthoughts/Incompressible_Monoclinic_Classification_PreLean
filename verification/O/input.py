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
