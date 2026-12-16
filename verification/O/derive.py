from positive import *
from collections import defaultdict
order=od+ev+[17,23]
Rloc,*loc=ring(" ".join("z%d"%i for i in range(22)),QQ)
xb=one[:,order]
xb[:,20]=Y.diff(y)
red=one[order,:]*(one-Y.diff(y)*one[17,:])
red[20,:]=one[17,:]
assert red*xb==sp.eye(22)
def master():
    shift=[sum((QQ.convert(c)*b for b,c in zip(loc,row) if c),QQ.convert(d)+Rloc.zero) for row,d in zip(xb.tolist(),S)]
    @lru_cache(None)
    def val(m):
        if not m:return Rloc.one
        return val(m[1:])*shift[m[0]]
    def array(X):
        return [sum((val(m)*QQ.convert(c) for m,c in rr),Rloc.zero) for rr in X]
    scale=[w*x for w,x in zip(weights,shift)]
    rot=array(Z)
    det=scale[0]*rot[8]-scale[8]*rot[0]
    assert det == 1-loc[10]-loc[11]
    print('det',det)
    def proj0(vv):
        al=vv[0]*rot[8]-vv[8]*rot[0]
        be=scale[0]*vv[8]-scale[8]*vv[0]
        l=[det*x-al*u-be*v for x,u,v in zip(vv,scale,rot)]
        b=[sum((l[i]*QQ.convert(c) for i,c in enumerate(row) if c),Rloc.zero) for row in red.tolist()]
        return b
    fs=[proj0(array(h)) for h in [*walk,normal+[[]]]]
    fs[-1]=[-x for x in fs[-1][:-1]]
    def tup(x):
        return [(tuple(i for i,j in enumerate(m) for _ in range(j)),sp.Rational(c)) for m,c in x.items()]
    out=[[tup(t) for t in h] for h in [*fs,array(ff),[det]]]
    print([(len(h),sum(map(len,h))) for h in out])
    return out
