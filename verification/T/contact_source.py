"""Rebuild the Taylor polynomials at D_{-2} from the earlier EB frame code."""
from pathlib import Path
import sys,json
def source(folder):
    sys.path.insert(0,str(folder.resolve()))
    import station as st
    assert Path(st.__file__).parent.resolve()==folder.resolve()
    H,G=st.walk
    S=st.Mat([st.half,-st.half,st.half,-st.half,-st.half,st.half,-1,-1,0,st.half/2]+[0]*14)
    def expand(row):
        p={}
        for indices,c in row:
            f={():st.sp.Rational(c)}
            for i in indices:
                b={}
                for t,a in f.items():
                    if S[i]:b[t]=b.get(t,0)+a*S[i]
                    j=tuple(sorted((*t,i)))
                    b[j]=b.get(j,0)+a
                f=b
            for t,a in f.items():p[t]=p.get(t,0)+a
        return [[int(a.p),int(a.q),*t] for t,a in sorted(p.items()) if a]
    data={name:[expand(h) for h in group] for name,group in zip(['H','G','N','Z','eq'],[H,G,st.normal,st.rotation+[[]],st.ff])}
    return json.dumps(data,separators=(',',':')).replace('],','],\n')+'\n'
if __name__=='__main__':
    if not __debug__:raise ValueError("Enable assertions")
    dest=Path(__file__).with_name("contact.json")
    data=source(Path(sys.argv[1]))
    if sys.argv[2:]==['--write']:dest.write_text(data)
    else:assert dest.read_text()==data
    print("Shifted frame polynomials agree with EB.")
