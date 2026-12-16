from rates import *
P5=-96*a**2*b+30*a**2*U+12*a*d-21*a*e**2-12*a*e*Z-36*b*e-30*b*Z+14*e*U+11*U*Z-4*U*s-8*W
P9=96*a*b**2*d-36*a*d**2*e+30*a*d*Y-30*b**2*W-12*b*d**2+21*b*d*e**2-12*b*e*Y+8*d**2*U+14*d*e*W+4*d*W*s-11*W*Y
# eliminate W,Y
sub={W:sp.expand(W+P5/8)}
sub[Y]=sp.expand(Y-rels[7].xreplace(sub)/4)
dv=[a,e,b,s,Z,d,U]
wt=[weights[v.index(r)] for r in dv]
DP=[[sp.expand(f[v.index(r)].xreplace(sub)) for r in dv] for f in [hp,hm]]
generators=[P5,P9]+rels[5:]
eq=[sp.expand(r.xreplace(sub)) for r in generators if r]+[sp.expand(D(r,H).xreplace(sub)) for r in [P5,rels[7]] for H in [hp,hm]]
eq=[r for r in eq if r]
