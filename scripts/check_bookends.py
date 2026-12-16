"""Manuscript author texts and PDF links. Run this check with assertions enabled."""
import fitz,hashlib,re
from pathlib import Path
from folios import Folios
if not __debug__:raise SystemExit('Enable assertions.')
r=Path(__file__).resolve().parents[1]
doc=fitz.open(r/'release/Monoclinic.pdf')
f=Folios(doc)
assert f.labels==[str(i) for i in range(1,6)]+['i','ii','iii']+[str(i) for i in range(6,343)]
for p in doc:assert p.get_text().strip().splitlines()[-1]==p.get_label()
print('345 PDF pages. Printed numbers and PDF labels agree on 1–5, i–iii, 6–342.')
pre='Preface from the Human Author'
end='Concluding Remarks from the Human Author'
out=doc.get_toc(simple=False)
assert [t for _,t,_,_ in out[:3]]==['Contents',pre,'1 Introduction']
assert [t for _,t,_,_ in out[-2:]]==[end,'References']
for label,place,first in [(pre,2,'i'),('1 Introduction',2,6),(end,5,337),('References',5,339)]:
 row,=[x for x in out if x[1]==label]
 assert row[2]==1+f.index(first)
 q=doc[f.index(place)]
 assert row[3]['nameddest'] in [l.get('nameddest') for l in q.get_links() if l.get('page')==f.index(first)]
 if label in (pre,end,'References'):
  assert label+'\n'+str(first)+'\n' in q.get_text()
assert doc[f.index(336)].get_text().startswith('Appendix L')
for number,title in [('i',pre),('ii',pre),('iii',pre),(337,end),(338,end),(339,'References')]:
 assert doc[f.index(number)].get_text().startswith(title+'\n')
print('Outline, running titles and contents links locate both pieces, the Introduction and References.')
samples=[('preface','i','iii','Theorem',r'rigid','28.1',82,'theorem.211','81ba34f3d8140fed640536149049d87ebf1fc740cc5a405d7b7e1de0fed58bd9'),('concluding-remarks',337,338,'Figure','fig:proof-architectures','66',109,'figure.269','fb4d61d9a491e769005423ce92e8a29fcf3d3999457d0e1046e84847d6ace141')]
for file,start,stop,kind,key,n,target,dest,digest in samples:
 raw=(r/'paper'/(file+'.tex')).read_text()
 raw=re.sub(r'^\\(?:addcontentsline[^\n]*|newpage)\n','',raw,flags=re.M)
 raw=raw.replace(kind+r'~\ref{'+key+'}',kind+' '+n)
 assert hashlib.sha256(raw.encode()).hexdigest()==digest
 links=[link for i in range(f.index(start),f.index(stop)+1) for link in doc[i].get_links()]
 assert any(x['page']==f.index(target) and x['nameddest']==dest for x in links)
 assert kind+' '+n in doc[f.index(target)].get_text()
 print(file+'.tex agrees with the supplied source after reversing the layout and reference markup.',kind,n,'links to',target)

