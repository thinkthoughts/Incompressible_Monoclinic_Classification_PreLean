"""Export the normalized equations, and check the substitutions at every nonzero-pressure point."""
import motion as m
from pathlib import Path
from sympy import Rational as Q, expand, S
def export(data, path='equations.txt'):
    V,eq,H,G=m.run(data)
    U=H[1]
    for i in (0,1):
        S0,rem=m.eliminate(i)
        cases=[(Q(1,2),-Q(1,4),-Q(3,16)),(Q(5,4),-Q(3,8),-Q(15,64))] if i else [(1,Q(1,2),-Q(3,4)),(1,0,0)]
        for rate,aval,vval in cases:
            sub={x:S.Zero for x in m.xx}
            sub.update({m.A:aval,m.V:vval,m.r:rate})
            assert all(expand(f.subs(sub))==0 for f in m.system(i).values())
            assert all(expand((f if i else m.top(f,m.degree(f))).as_expr().subs(sub))==0 for f in eq)
    with Path(path).open("w") as out:
        def show(name,f):print(name,'=',f.as_expr(),file=out)
        print("P=1 chart. The names are those of pp. 6-8. All formulas are rational polynomials.",file=out)
        print("O then I then alpha and beta, numbered 0 through 21, omitting zero entries.",file=out)
        for j in range(1,6):
            for i,f in enumerate(V[j]):
                if f:show("weight_%d_slot_%d"%(j,i),f)
        for f in eq:show("f%d"%m.degree(f),f)
        show("rho_H1",m.Rho)
        for j in m.vars:
            show("U_"+str(j),U[j])
            show("H1_undivided_"+str(j),U[j]+m.weights[m.P.gens.index(j)]*m.Rho*j)
        print("G3 readings determined through weight six.",file=out)
        for j,f in G[3].items():show('rho_G3' if j is None else 'W_'+str(j),f)
if __name__=="__main__":
    import derive
    export(derive.master())

