"""Specialize the earlier Positive normal motion data to the curve chart."""
from pathlib import Path
import sympy as s
import json,sys,hashlib
def source(folder):
    v=(folder/"equations.txt").read_bytes()
    assert hashlib.sha256(v).hexdigest()=="8f5f48a55df72fed281f9cd2bd1a5198a0a2173ea7716e44e963b538db95946c"
    f=dict(line.split(" = ",1) for line in v.decode("ascii").splitlines() if " = " in line)
    a,T,k,v,y,S,c,d,m,z,t,b=s.symbols("a T k v y S c d m z t b")
    xs=[a,T,k,v,y,S,c,d,m,z]
    def read(n):
        return s.expand(s.sympify(f[n],locals={str(x):x for x in xs+[t,b]}).subs({t:T-k,b:S+c}))
    def change(prefix,final):
        h={x:read(prefix+str(x)) for x in [a,t,k,v,y,b,c,d,m,z][:final]}
        return [h[t]+h[k] if x==T else h[b]-h[c] if x==S else h[x] for x in xs[:final]]
    def row(p):
        return [[int(w.p),int(w.q),*mon] for mon,w in s.Poly(p,*xs,domain=s.QQ).terms()]
    for j,n in enumerate('a t k v y b c d m z'.split()):
        w=(1,2,2,2,2,3,3,3,4,4)[j]
        raw=read('H1_undivided_'+n)
        name=s.Symbol(n).subs({t:T-k,b:S+c})
        assert s.expand(raw-w*read('rho_H1')*name-read('U_'+n))==0
    out=[change('U_',10),change('W_',5),[read('f6'),read('f7')]]
    return json.dumps([[row(f) for f in h] for h in out],separators=(',',':')).replace('],','],\n')+'\n'
if __name__=='__main__':
    if not __debug__:raise ValueError("Enable assertions")
    dest=Path(__file__).with_name('curve.json')
    data=source(Path(sys.argv[1]))
    if sys.argv[2:]==['--write']:dest.write_text(data)
    else:assert dest.read_text()==data
    print("Normalized curves and the PM table agree.")
