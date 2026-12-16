"""Regenerate the specialized cone data from The exit from type B."""
import json,sys,hashlib
from pathlib import Path
import sympy as s
if not __debug__:raise ValueError('Enable assertions')
from sympy.polys.rings import ring
names='x B F e g l i j m n o'
X=s.symbols(names)
x,B,F,e,g,l,i,j,m,n,o=X
aa,b,c,d,ee,f,gg,h,ii,jj,k,ll,mm,nn,oo=s.symbols('a b c d e f g h i j k l m n o')
sub={aa:0,b:1,c:x-1,d:0,f:2*x,h:B+2*x*(x-1),k:4*x*x+F/2+2*B-e/2}
def encode(st,V,G,Q5,Q6):
    def one(v):
        return [[int(w.p),int(w.q),*[a for a,t in enumerate(r) for _ in range(t)]]
                for r,w in s.Poly(v,*X,domain=s.QQ).terms() if w]
    data={'vars':names,'Q5':one(Q5),'Q6':one(Q6)}
    for key,vals in [('S',st),('U',V),('G',G)]:
        data[key]=[[one(u) for u in col] for col in vals[1:]]
    return json.dumps(data,separators=(',',':')).replace('],','],\n')+'\n'
def rebuild(folder):
    sys.path.insert(0,str(folder))
    import scaling as t
    assert Path(t.__file__).parent.resolve()==folder
    for A,cols,eq0 in t.cone(5):pass
    cols0=cols
    assert len(eq0)==17
    Q5=eq0[0].as_expr().xreplace(sub)
    A,*_=ring(names,s.QQ)
    cols=[None]+[[A.from_expr(s.expand(s.sympify(a0.as_expr().xreplace(sub)))) for a0 in col] for col in cols0[1:]]
    L=t.mtx(6)
    ix=list(L.T.rref()[1])
    assert len(ix)==26
    rhs=t.counter(A,cols)(t.shift(t.poly()),6,2)
    ms,rr=t.columns(rhs)
    sol=-L[ix,:].inv()*rr[ix,:]
    cols.append(t.fromcols(A,ms,sol))
    rest=t.fromcols(A,ms,t.basis(L*sol+rr).rref()[0])
    assert len(rest)==2
    Q6=next(w.as_expr() for w in rest if w.as_expr().has(o))
    def conv(z):return [None]+[[v.as_expr() for v in j0] for j0 in z[1:]]
    V,G,*_=t.normalize(cols,A,6)
    def reduced(u):return s.expand(u.as_expr())
    # Check the G4 radial term independently from the two slice corrections.
    tn,tg,gn,gg0=t.eval_proj(cols,A,6)
    d4=reduced(-cols[4][2]+cols[4][5]+gn[4][0]-gn[4][1])
    r3=reduced(G[4][8])
    g3x=reduced(G[4][10])-r3*(x-1)
    check=reduced(G[5][8])-2*g3x-4*x*r3-i*reduced(V[2][8])-3*x*r3-d4
    # The solved columns are representatives modulo the existing rows.
    assert s.expand(check)==0 or s.cancel(check/reduced(G[4][4])).is_polynomial(*X)
    return encode(conv(cols),conv(V),conv(G),Q5,Q6)
if __name__=='__main__':
    val=rebuild(Path(sys.argv[1]).resolve())
    p=Path(__file__).with_name('columns.json')
    if sys.argv[2:]==['--write']:p.write_text(val)
    else:
        assert val==p.read_text()
        print("Recomputed the scaling columns, frame fields and slice correction.")

