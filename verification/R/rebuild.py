"""Recreate the coefficient deck for the pressure divisor, from the trusted PM packet."""
import sys, json, hashlib
from pathlib import Path
import sympy as sp

def deck(folder):
    rows=(folder/'equations.txt').read_bytes()
    assert hashlib.sha256(rows).hexdigest()=='8f5f48a55df72fed281f9cd2bd1a5198a0a2173ea7716e44e963b538db95946c'
    expr=dict(t.split(' = ',1) for t in rows.decode('ascii').splitlines() if ' = ' in t)
    names='P a t k v y b c d m z'.split()
    weights=[1,1,2,2,2,2,3,3,3,4,4]
    X=sp.symbols(' '.join(names))
    def val(name):
        return sp.sympify(expr.get(name,'0'),locals=dict(zip(names,X)))
    def enc(f,j):
        terms=[]
        for vec,u in sp.Poly(f,*X[1:],domain=sp.QQ).terms():
            if not u:continue
            pw=j-sum(h*q for h,q in zip(weights[1:],vec))
            assert pw>=0
            seq=[i for i,r in enumerate([pw,*vec]) for _ in range(r)]
            terms.append([int(u.p),int(u.q),*seq])
        return sorted(terms)
    data={'names':names,'weights':weights}
    data['U']=[enc(val('rho_H1' if not i else 'H1_undivided_'+name),w+1)
               for i,(name,w) in enumerate(zip(names,weights))]
    data['R']=enc(val('rho_G3'),3)
    data['W']=[[]]+[enc(val('W_'+key),w+3) for key,w in zip(names[1:9],weights[1:9])]
    data['constraints']=[enc(val('f'+str(j)),j) for j in (6,7)]
    data['columns']=[[enc(val(f'weight_{j}_slot_{i}'),j) for i in range(22)] for j in range(1,6)]
    sys.path.insert(0,str(folder))
    import station
    assert Path(station.__file__).parent.resolve()==folder
    data['orbit']=[sorted([int(q.p),int(q.q),*ix] for ix,q in f[j])
                   for f in [*station.walk,station.normal,station.rotation] for j in (0,8)]
    return json.dumps(data,separators=(',',':')).replace('],','],\n')+'\n'
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions required')
    vals=deck(Path(sys.argv[1]).resolve())
    p=Path(__file__).with_name('deck.json')
    if sys.argv[2:]==['--write']:p.write_text(vals)
    else:
        assert vals==p.read_text()
        print('Coefficient deck matches the PM motion table and the frame rows.')
