"""Editorial indices, no mathematical claims. Use printed folios, including the Roman preface."""
import sys,csv,re,unicodedata,collections,bisect
from pathlib import Path
import numpy as np,fitz
root=Path(__file__).resolve().parents[1]
reg=root/'docs/registers'
def read(p):
 with p.open() as f:return list(csv.reader(f,delimiter='\t'))
def save(name,rows):
 with (reg/(name+'.tsv')).open('w') as f:csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rows)
passes=[
 ('mechanics',r'pressure|angle|directions?|isotropic|strain|reference|forces?|normal stress|gradient|law|reading|volume|rigid|material|traction|incompress|line field|deform|stretch'),
 ('geometry',r'flat|layer|surface|plane|phase|screw|frame|curvature|bracket|constant rank|identity|metric|tangent|similarit|shear|twist|translation|spatial|normal |moving|lapse|trajectory|normality|integrab|motions?'),
 ('algebra',r'component|spectrum|closure|[Vv]aluation|divisor|residue|cone|orbit|polynomial|regular|filtration|formal|integral|branch|truncated|graded|weight|local ring|field extension|ideal|finite |irreducible|derivation|prime|rank|algebra|dimension')]
tests=[
 ('permission',r'divis|divid|denominator|nonzero|nonvanish|invert|unit\b|cancel|assum|on the open|on a smaller|dense|restriction|away from|exception'),
 ('move',r'it follows|hence|thus|consequent|therefore|suffices|yields|forces|only if|by continuity|this proves|by minimality|gives|implies|since|indeed|necessarily|exactly'),
 ('chart',r'chart|rescal|normaliz|convention|slice|opposite|sign|weight|on this calculation|coordinates|alias|representative'),
 ('lift',r'lift|contact|transport|project|whole curve|scheme|tangency|regularity|locally maximal|valuation|support|multiplicit|integral closure|finite map|divisor|orders? of|above infinity|normal cone'),
 ('external',r'theorem|proposition|corollary|lemma|appendix|figure|table|replay|calculation|verification|checked')]
def tags(txt,L):
 return ','.join(t for t,p in L if re.search(p,txt,re.I))
def normalize(t):return re.findall('[a-z]{3,}',unicodedata.normalize('NFKC',t).lower())
def grams(txt,n):
 w=normalize(txt);return [' '.join(w[i:i+n]) for i in range(len(w)+1-n)]
def audit(r):
 e="Current"
 pdf=fitz.open(r/'release/Monoclinic.pdf')
 rr=r/'docs/registers'
 locs=read(rr/'current_statements.tsv')[1:]
 keys=collections.defaultdict(list)
 for k,src,l,ad,p,*_ in locs:keys[int(p)].append(k)
 slots=collections.defaultdict(list)
 for k,zone,p,*extra in read(rr/'float_positions.tsv')[1:]:slots[int(p)].append((k,zone))
 ix=collections.defaultdict(set)
 for tex in sorted((r/'paper').rglob('*.tex')):
  if not (tex.parent.name in ['appendices','sections'] or tex.name in ('references.tex','preface.tex','concluding-remarks.tex')):continue
  for i,line in enumerate(tex.read_text().splitlines(),1):
   for gram in grams(re.sub(r'\$[^$]*\$|\\(?:ref|sref|cite|label|eqref|pageref)\{.*?\}',' ',line),4):
    ix[gram].add(tex.relative_to(r/'paper').as_posix()+':'+str(i))
 out=[['ordinal','printed page','page fragment','source candidate (four-word matches)','anchors on printed page','reading lenses','flags','rendered text fragment (automated extraction)']]
 rows=[['page','section in outline','number of words','first ink pt','last ink pt','unused tail pt','largest inner gap pt','gap starts pt','output boxes','boundary after','layout flag']]
 from folios import Folios
 folio=Folios(pdf)
 toc=pdf.get_toc()
 edges={p:t for lvl,t,p in toc if lvl==1 or t in ['1 Introduction','2 Literature review','References'] or t.startswith('Appendix ') or t.endswith('from the Human Author')}
 chapter={p:t for lvl,t,p in toc if lvl<=2}
 section='Title'; inventory=[]
 for no,page in enumerate(pdf,1):
  section=chapter.get(no,section)
  raw=page.get_text()
  pix=page.get_pixmap(colorspace=fitz.csGRAY)
  a=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width)
  yy=np.nonzero((a[62:729]<220).any(axis=1))[0]+62
  di=np.diff(yy); im=di.argmax()
  tail=int(728-yy[-1]);gap=int(di[im])
  edge=edges.get(no+1,'End' if no==len(pdf) else '')
  no=folio.label(no-1)
  zone=' '.join(k+'='+t for k,t in slots[no])
  flag=[]
  if tail>95:flag.append('boundary' if edge else 'short')
  if gap>41:flag.append('gap')
  if tail>45 and 'bottom' in zone:flag.append('check last bottom')
  rows.append([no,section,len(raw.split()),yy[0],yy[-1],tail,gap,yy[im],zone,edge,', '.join(flag)])
  txt=unicodedata.normalize('NFKC',raw.strip())
  txt=re.sub(r'(?<=[a-z])-\n(?=[a-z])','',txt)
  txt=re.sub(r'\s+',' ',txt).strip()
  sentences=re.split(r'(?<=[.?!])\s+(?=[A-Z0-9\(\[“])',txt)
  for i,u in enumerate(sentences,1):
   choices=collections.Counter(v for g in grams(u,4) for v in ix.get(g,[]) if len(ix[g])==1)
   best=choices.most_common(1);candidate=best[0][0] if best else ''
   out.append([len(out),no,i,candidate,','.join(keys[no]),tags(u,passes),tags(u,tests),u])
  assert ' '.join(sentences)==txt
 save('sentences',out)
 save('page_layout',rows)
 print(e,len(rows)-1,'pages',len(out)-1,'sentence fragments,',sum(bool(x[3]) for x in out[1:]),'with candidate original line')
 print('Flags',[(x[0],x[-1]) for x in rows[1:] if x[-1] and 'boundary' not in x[-1]])
 return rows
if __name__=='__main__':
 audit(root)
