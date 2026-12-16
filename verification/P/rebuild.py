"""Convert the normalized PM table into sparse homogeneous coefficients over Q."""
from pathlib import Path
import hashlib, json, sys
import sympy as s

names="P a t k v y b c d m z".split()
weights=[1,1,2,2,2,2,3,3,3,4,4]
anchor='8f5f48a55df72fed281f9cd2bd1a5198a0a2173ea7716e44e963b538db95946c'
def convert(source):
    raw=source.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==anchor, 'Expected the verified Positive Normal Motion table.'
    rows=dict(row.split(' = ',1) for row in raw.decode('ascii').splitlines() if ' = ' in row)
    x=s.symbols(' '.join(names))
    def restore(key,j):
        f=s.Poly(s.sympify(rows[key],locals=dict(zip(names,x))),*x[1:],domain=s.QQ)
        out=[]
        for vec,u in f.terms():
            k=j-sum(w*i for w,i in zip(weights[1:],vec))
            assert k>=0
            out.append([int(u.p),int(u.q),k,*vec])
        return out
    keys=['rho_H1']+['H1_undivided_'+n for n in names[1:]]+['f6','f7']
    values=[restore(key,j) for key,j in zip(keys,[i+1 for i in weights]+[6,7])]
    obj=dict(names=names,weights=weights,rows=dict(zip(['U_'+n for n in names]+['f6','f7'],values)))
    return json.dumps(obj,separators=(',',':')).replace('],','],\n')+'\n'
if __name__=='__main__':
    out=convert(Path(sys.argv[1]))
    if sys.argv[2:]==['--write']:
        Path('field.json').write_text(out)
    else:
        assert Path('field.json').read_text()==out
        print("The sparse field and constraints agree with PM term for term.")
