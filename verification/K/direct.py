"""Independent recovery of the cubic relations from raw 24-variable equations.
No use of the recursive graph in cubic.solve. Truncate ambient Lie derivatives
only after differentiation (fields vanish at this point).
"""
from cubic import *
from collections import defaultdict
from itertools import combinations
def direct():
    # Term keys are sorted words of variable indices with repetitions.
    def clean(a):return {m:v for m,v in a.items() if v}
    def expand(f):
        out=defaultdict(lambda:QQ.zero)
        for m,v in f:
            for d in range(min(len(m),3)+1):
                for keep in combinations(range(len(m)),d):
                    a=QQ.convert(v)
                    for i,k in enumerate(m):
                        if i not in keep:a*=QQ.convert(p[k])
                    out[tuple(sorted(m[i] for i in keep))]+=a
        return clean(out)
    fields=[[expand(f) for f in row] for row in walk]
    eq=[expand(f) for f in ff]
    assert all(() not in f for f in eq+sum(fields,[]))
    @lru_cache(None)
    def image(i,m):
        out=defaultdict(lambda:QQ.zero)
        for a,k in enumerate(m):
            for word,v in fields[i][k].items():
                if len(word)+len(m)<=4:
                    out[tuple(sorted(m[:a]+m[a+1:]+word))]+=v
        return clean(out)
    def lie(f,i=0):
        out=defaultdict(lambda:QQ.zero)
        for m,v in f.items():
            for word,u in image(i,m).items():out[word]+=u*v
        return clean(out)
    rows=eq+[lie(f,i) for i in (0,1) for f in eq]
    for k in range(24):
        f={(k,):QQ.one}
        for _ in range(9):f=lie(f)
        rows.append(f)
    D=Mat([[sp.Rational(f.get((i,),0)) for i in range(24)] for f in rows])
    assert D.rank()==17
    ids=list(D.T.rref()[1])
    T=stack(U,D[ids,:]).inv()
    print("Direct ambient rows",ids)
    # There are no linear terms in this nonlinear correction.
    equations0=[[(m,a) for m,a in rows[j0].items() if len(m)>1] for j0 in ids]
    g=comb(T[:,:7],z)
    for k in (2,3):
        corr=compose(g,k,[equations0])[0]
        g=comb(T,z+[-f for f in corr])
    assert not any(compose(g,3,[[list(rows[j0].items()) for j0 in ids]])[0])
    g=[f+QQ.convert(a) for f,a in zip(g,p)]
    project(g)
    verify_rows(span(g))
if __name__=='__main__':direct()
