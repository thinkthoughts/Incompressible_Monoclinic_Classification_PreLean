"""Extract only the terms of transverse degrees zero, one and two from PM."""
from pathlib import Path
import json, sys

def encode(rows):
    def monomials(h):
        return sorted([int(c.p), int(c.q), *m] for m,c in h
                      if sum(i<20 for i in m)<=2 and c)
    return ''.join(json.dumps([name,n,monomials(h)],separators=(',',':'))+'\n'
                   for name,Q in zip(['H','G','D','R','det'],rows)
                   for n,h in enumerate(Q))
if __name__=='__main__':
    pm=Path(sys.argv[1]).resolve()
    sys.path.insert(0,str(pm))
    import derive
    assert Path(derive.__file__).parent.resolve()==pm
    data=encode(derive.master())
    p=Path(__file__).with_name('transverse.jsonl')
    if sys.argv[2:]==['--write']:
        p.write_text(data)
    else:
        assert data==p.read_text()
        print("All three transverse degrees agree with the frame reconstruction.")

def check_table(pm,expected):
    import sympy as s
    from hashlib import sha256
    data=(pm/'equations.txt').read_bytes()
    assert sha256(data).hexdigest()=='8f5f48a55df72fed281f9cd2bd1a5198a0a2173ea7716e44e963b538db95946c'
    rows=dict(row.split(' = ',1) for row in data.decode('ascii').splitlines() if ' = ' in row)
    names="P a t k v y b c d m z".split()
    weights=[1,1,2,2,2,2,3,3,3,4,4]
    x=s.symbols(" ".join(names))
    R=s.zeros(20,11)
    for i in range(20):
        for j in range(1,6):
            raw=rows.get(f'weight_{j}_slot_{i}','0')
            f=s.Poly(s.sympify(raw,locals=dict(zip(names,x))),*x[1:],domain=s.QQ)
            for vec,u in f.terms():
                if not u:continue
                k=j-sum(w*q for w,q in zip(weights[1:],vec))
                assert k>=0
                exps=(k,)+vec
                assert sum(exps)>exps[5]+exps[10]  # at least one deviation
                if sum(exps)==1:
                    R[i,exps.index(1)]+=u
    Mat=R[:,[0,1,2,3,4,6,7,8,9]]
    if expected is not None:assert Mat==expected
    print("All 100 graded deviation slots compared with the positive-motion table.")
    return Mat
