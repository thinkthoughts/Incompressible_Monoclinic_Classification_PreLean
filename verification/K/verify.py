"""Exact checks for the stationary contact argument. Use python -B verify.py."""
import modes
import cubic
import direct
import nullfamily
from states import *
assert __debug__
def pressure():
    x=sp.symbols('u:24')
    vel=Mat([sum(a*sp.prod(x[i] for i in m) for m,a in f) for f in walk[0]])
    c=(x[0]-x[4]-x[1]-x[3])/2
    assert sp.expand((cubic.prow*vel)[0]+(x[2]+x[5])*(cubic.prow*Mat(x))[0]-2*c*(x[0]+x[4]))==0
    print("Pressure equation verified")
pressure()
for i in (1,5):modes.test(i)
cubic.test_cubic()
direct.direct()
nullfamily.test()
print("All stated symbolic checks passed.")
