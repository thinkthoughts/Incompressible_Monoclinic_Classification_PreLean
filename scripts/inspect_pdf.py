"""Check the built review PDF including all printed pages and internal destinations."""
from collections import Counter
from pathlib import Path
import re,csv
import numpy as np
import fitz
if not __debug__: raise SystemExit("Run with assertions.")
root=Path(__file__).resolve().parents[1]
pdf=root/'release/Monoclinic.pdf'
build=root/'build'
if not (build/'Monoclinic.pdf').exists():build=root/'docs/build'
elif pdf.read_bytes()!=(build/'Monoclinic.pdf').read_bytes():raise SystemExit('PDF differs from current build.')
log = build / 'Monoclinic.log'
source = log.read_text(errors='replace')
lines = source.splitlines()
for flag in ('undefined references','undefined on input line','multiply defined','multiply-defined','Overfull','Rerun to get','Missing character','destination with the same identifier','Token not allowed in a PDF','has been referenced but does not','LaTeX Error:','please rerun'):
    if flag not in source:
        continue
    hits = [i for i, line in enumerate(lines) if flag in line]
    print(f"{log.relative_to(root)} contains {len(hits)} occurrence(s) of {flag!r}.")
    for i in hits[:10]:
        # A warning may occur after an included file closed. Show the most
        # recent input as a hint, not as a claim about the offending file.
        inputs = re.findall(r'\(\./([^\s()]+\.tex)\b', '\n'.join(lines[:i+1]))
        hint = f" (last TeX input opened: paper/{inputs[-1]})" if inputs else ""
        print(f"\nLog line {i+1}{hint}")
        print('\n'.join(lines[max(0, i-2):i+7]))
    raise SystemExit(f"PDF check failed. See {log.relative_to(root)} for the full diagnostic.")
print('No unresolved references or destinations, duplicate labels, overfull boxes or missing glyphs in compiler log.')
from folios import Folios
doc=fitz.open(pdf)
folio=Folios(doc)
toc=doc.get_toc()
anchors=doc.resolve_names()
pages=[page.get_text() for page in doc]
assert all(1 < num <= len(doc) for _,_,num in toc)
assert not any(x in ''.join(pages) for x in ['??','pagebreak[','readmark{','undefined control sequence'])
assert all(len(t.split())>40 for t in pages),[(i+1,len(t.split())) for i,t in enumerate(pages) if len(t.split())<=40]
tex=sorted((root/'paper/sections').glob('*.tex'))+sorted((root/'paper/appendices').glob('*.tex'))
keys=[k for f in tex for k in re.findall(r'\\readmark\{((?:fig|tab):[^}]+)\}',f.read_text())]
assert len(set(keys))==len(keys)
ids=[k for k in keys if k.startswith('fig:')]
tables=[k for k in keys if k.startswith('tab:')]
layout=(root/'paper/preamble.tex').read_text()+'\n'+'\n'.join(f.read_text() for f in tex)
opts=re.findall(r'\\begin\{(?:figure|table)\}\[([^\]]*)\]',layout)
assert all(re.fullmatch(r'[!tbp]+',o) for o in opts),opts
inline='\n'.join(f.read_text() for f in tex)
proofkeys={'tab:'+a for a in re.findall(r'\\begin\{dataresult\}\{([^}]+)\}',inline)}
assert proofkeys.issubset(tables)
for kind,group in [('Figure',ids),('Table',[k for k in tables if k not in proofkeys])]:
 numbers=[int(i) for i in re.findall(kind+r' (\d+):','\n'.join(pages))]
 assert numbers==list(range(1,len(group)+1)),(kind,numbers)
assert [title.split()[0] for lv,title,_ in toc if lv==1 and re.match(r'^[IVX]+ ',title)]==['I','II','III','IV','V','VI','VII','VIII']
intro=next(i for _,name,i in toc if name=='1 Introduction')
indices=range(1,folio.index('i'))
contents='\n'.join(pages[i] for i in indices)
targets=Counter()
links=0
for num,pg in enumerate(doc):
 assert pages[num].strip().splitlines()[-1]==folio.labels[num],('printed page',num+1)
 assert not pg.get_images(),('unexpected raster object',num+1)
 for x0,y0,x1,y1,*_ in pg.get_text('words'):
  assert 50<x0<=x1<pg.rect.width-50 and 20<y0<=y1<pg.rect.height-20,(num+1,x0,x1,y0,y1)
 pix=pg.get_pixmap(matrix=fitz.Matrix(1,1),colorspace=fitz.csGRAY)
 # Look for ink touching a page edge, including diagrams and rules.
 a=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width)
 assert min(a[:18,:].min(),a[-17:,:].min(),a[:,:43].min(),a[:,-43:].min())>235,num+1
 for link in pg.get_links():
  if link['kind']==fitz.LINK_URI:continue
  dest=link.get('page',-1)
  assert 0<dest<len(doc),(num+1,link)
  if 'nameddest' in link:assert anchors[link['nameddest']]['page']==dest,(num+1,link)
  if num in indices:targets[dest+1]+=1
  links+=1
print(f'{len(doc)} printed page numbers checked. All pages rendered without raster artwork. Text and ink margins passed. {len(toc)} outline entries, {links} resolved internal links, {len(ids)} numbered figures and {len(tables)} tables.')
print(f'{len(indices)} contents pages. Each appendix needs an entry, a live link, an opening statement and its own roadmap in its opening sequence.')
apps=[(title[9],num) for lv,title,num in toc if title.startswith('Appendix ')]
assert ''.join(c for c,i in apps)=='ABCDEFGHIJKL'
for c,i in apps:
 assert re.search('Appendix '+c+r'\b(?:(?!Appendix ).){0,220}?\s'+folio.labels[i-1]+r'\b',contents,re.S),(c,i)
 assert targets[i] and 'Appendix '+c in pages[i-1]
 assert all(t in pages[i-1] for t in ['Hypotheses.', 'Claim.', 'Why it is needed.', 'Local notation.', 'Dependencies.']),c
 rp=anchors['road:'+c]['page']+1
 assert i<=rp<min(i+4,next((k for j,k in apps if k>i),len(doc)+1)),(c,rp)
 assert 'roadmap for Appendix '+c in pages[rp-1],c
 assert 'Conclusion for the classification.' in '\n'.join(pages[i-1:next((k-1 for j,k in apps if k>i),len(doc))]),c
 print(f'{c}  opening {folio.label(i-1)}  roadmap {folio.label(rp-1)}')
mp=dict(apps)
for k,lo,hi in [('case_tree',1,mp['A']),('case1',1,mp['A']),('geometry_bridge',mp['E'],mp['F']),('algebra',mp['G'],mp['H']),('D_parallel',mp['D'],mp['E']),('D_radial',mp['D'],mp['E']),('incidence',mp['I'],mp['J']),('I_counts',mp['I'],mp['J']),('J_dims',mp['J'],mp['K'])]:
 assert lo<anchors['road:'+k]['page']+1<hi,k
aux=(build/'Monoclinic.aux').read_text()
caps=re.findall(r'\\newlabel\{((?:fig|tab):[^}]+)\}\{\{([A-Z0-9.]+)\}\{(\d+)\}',aux)
for group in (ids,tables):
 assert [a for a,_,_ in caps if a in group]==group
assert len(caps)==len(keys)
def sequence(ext):
 s=[v.split() for v in (build/('Monoclinic.'+ext)).read_text().splitlines()]
 assert len(s)==len({a[0] for a in s})
 return {a[0]:(int(a[-2]),-int(a[-1])) for a in s}
pre,post=sequence('readpos'),sequence('figpos')
assert set(pre)==set(post)==set(keys)|{'road:'+k for k in re.findall(r'\\localguide\{([^}]+)\}',inline)}|{'road:'+c for c,i in apps}
zones=re.findall(r'PAPERFLOAT (top|bottom|float-page) (\S+) (\d+)',source)
zone={k:(a,int(i)) for a,k,i in zones}
assert len(zone)==len(zones) and set(zone)==set(post)|{'road:'+c for c,i in apps},set(zone)^set(post)
assert len(zones)==len(re.findall(r'\\begin\{(?:figure|table)\}', '\n'.join(f.read_text() for f in tex)))+layout.count(r'\plate{')+layout.count(r'\lowplate{')+layout.count(r'\plate[')+layout.count(r'\localguide{')+len(apps)+len(proofkeys)
# Each direct picture input, graphic and text table must live inside a registered float.
for f in tex:
 t=re.sub(r'(?<!\\)%[^\n]*','',f.read_text())
 for m in re.finditer(r'\\begin\{(figure|table|dataresult)\}(.*?)\\end\{\1\}',t,re.S):
  assert not re.search(r'\\begin\{(figure|table|dataresult)\}',m[2])
  if m[1]!='dataresult':assert r'\recordfloat{' in m[2]
 t=re.sub(r'\\begin\{(figure|table|dataresult)\}.*?\\end\{\1\}','',t,flags=re.S)
 assert not re.search(r'\\(?:begin\{(?:tabularx?|tikzpicture|longtable|picture)\}|includegraphics|roadpanel|roadplate|input\{(?:figures|roadmaps)/)',t),f
print('Source includes',len(proofkeys),'local result tables,',len(post)-len(keys),'guides. No unwrapped artwork or tabular inputs detected.')
data=[]
for k in zone:
 a,num=zone[k]
 if k.startswith('road:'):
  assert folio.label(anchors[k]['page'])==num,(k,num)
 if k in post:assert post[k][0]==num,(k,post[k][0],num)
 if k in pre:assert pre[k]<=post[k],(k,pre[k],post[k])
 def pos(v):
  return [v[k][0],round(doc[folio.index(v[k][0])].rect.height+v[k][1]*72/(65536*72.27),1)] if k in v else ['','']
 data.append([k,a,num,*pos(pre),pos(post)[1]])
for k,i,j in caps:
 assert post[k][0]==int(j),(k,i,j)
 assert ('Figure ' if k in ids else 'Table ')+i+':' in pages[folio.index(j)],k
with (root/'docs/registers/float_positions.tsv').open('w',newline='') as f:
 t=csv.writer(f,delimiter='\t',lineterminator='\n')
 t.writerow(['key','output routine','page','intro page','intro y (pt)','start y (pt)'])
 t.writerows(data)
print('All identifiers, predecessor positions, roadmap placements and caption pages agree.')
print('Output routine, including local and appendix maps:',dict(Counter(v[0] for v in zone.values())))
# A link in a math display once replaced a product with an appendix title.
for f in (root/'paper/appendices').glob('*.tex'):
 s=f.read_text()
 assert not any('Appendix~' in m for m in re.findall(r'\\\[(.*?)\\\]',s,re.S)),f
 assert not re.search(r'\\textbf\{(?:Theorem|Lemma)\.',s),f
nums=re.findall(r'\\newlabel\{(?:eq|e):[^}]+\}\{\{\{?([A-Z]\.[0-9]+[a-z]?)\}?}',aux)
assert len(set(nums))==len(nums) and len(nums)>80
for number in nums:
 assert '('+number+')' in ''.join(pages),number
print(len(nums),'technical equation tags in the print text.')
print('All indexed technical equation tags are distinct. These checks are editorial and do not prove the mathematics.')

# Physical check in PDF points, origin at page top. For each stack, remove
# only the measured float rectangles, then check *all* remaining body words.
scale=72/(65536*72.27)
boxes={k:(int(x)+int(y))*scale for k,x,y in (a.split() for a in (build/'Monoclinic.boxes').read_text().splitlines())}
assert set(boxes)==set(zone)
labels={k:v for k,v,_ in caps}
phys=[['page','object','label','edge','top pt','bottom pt','lead page','lead pt','other body first pt','other body last pt','stack','result']]
for num in sorted({n for a,n in zone.values()}):
 page=doc[folio.index(num)]
 band=sorted((page.rect.height+post[k][1]*scale,page.rect.height+post[k][1]*scale+boxes[k],a,k) for k,(a,n) in zone.items() if n==num)
 for lo,hi in zip(band,band[1:]):
  assert hi[0]>lo[1]-0.2,(num,lo,hi)
 centers=[(w[1]+w[3])/2 for w in page.get_text('words')]
 rest=[c for c in centers if 55<c<742 and not any(a-2<c<b+2 for a,b,_,_ in band)]
 for lo,hi,edge,k in band:
  assert 55<lo<hi<742,(num,k,lo,hi)
  if edge=='top': assert not rest or lo<min(rest),(k,lo,hi,min(rest))
  if edge=='bottom':assert not rest or hi>max(rest),(k,lo,hi,max(rest))
  if edge=='float-page':assert not rest
  group=[b for b in band if b[2]==edge]
  assert (group[0][0]<70 if edge in ['top','float-page'] else group[-1][1]>655),(k,edge,group)
  phys.append([num,k,labels.get(k,'guide'),edge,round(lo,2),round(hi,2),*pos(pre),round(min(rest),1) if rest else '',round(max(rest),1) if rest else '',len(group),'pass'])
with (root/'docs/registers/physical_zones.tsv').open('w',newline='') as f:csv.writer(f,delimiter='\t',lineterminator='\n').writerows(phys)
print(len(phys)-1,'measured boxes on',len({a[0] for a in phys[1:]}),'pages. No body text precedes a top stack or follows a bottom stack.')

