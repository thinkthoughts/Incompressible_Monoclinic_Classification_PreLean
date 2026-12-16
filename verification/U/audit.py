import json,sys
from pathlib import Path
from fractions import Fraction as R
raw=json.load(open(Path(sys.argv[1])/"contact.json"))
r=R(1,2)
old=[r,-r,r,-r,-r,r,-1,-1,0,r/2]+[0]*14
s=[r,-r,0,-r,-r,0,0,0,1, 0,-1,0,-1,1,0,0,0,0, 0,2,2,0,0,0]
def tr(h):
 f={}
 for n,d,*mm in h:
    p={():R(n,d)}
    for i in mm:
        q={}
        for k,v in p.items():
            q[k+(i,)]=q.get(k+(i,),0)+v
            if s[i]!=old[i]:q[k]=q.get(k,0)+(s[i]-old[i])*v
        p=q
    for k,v in p.items():f[k]=f.get(k,0)+v
 return [[v.numerator,v.denominator,*k] for k,v in sorted(f.items()) if v]
out={k:[tr(h) for h in rows] for k,rows in raw.items()}
assert out==json.load(open('zero.json'))
print('All signed input rows checked by translation.')
if len(sys.argv)>2:
    # Optional independent expansion directly from the uncentered EB circuit.
    from itertools import product
    from collections import defaultdict
    folder=Path(sys.argv[2]).resolve()
    sys.path.insert(0,str(folder))
    import station
    assert Path(station.__file__).parent.resolve()==folder
    def direct(row):
        coeffs=defaultdict(R)
        for m,c in row:
            c=R(int(c.p),int(c.q))
            for picks in product(*[((i,None) if s[i] else (i,)) for i in m]):
                a=c
                for i,k in zip(m,picks):
                    if k is None:a*=s[i]
                coeffs[tuple(sorted(k for k in picks if k is not None))]+=a
        return [[v.numerator,v.denominator,*k] for k,v in sorted(coeffs.items()) if v]
    H,G=station.walk
    for key,rows in [('H',H),('G',G),('N',station.normal),('Z',station.rotation+[[]]),('eq',station.ff)]:
        assert out[key]==[direct(t) for t in rows],key
    print('Independent expansion from the uncentered EB circuit checked.')
