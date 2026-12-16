"""Inspect glyphs against painted marks in figure and guide rectangles, in memory only."""
import fitz,csv,re,numpy as np,sys
from pathlib import Path
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
pdf=next((root/'release').glob('*.pdf'))
from folios import Folios
doc=fitz.open(pdf)
folio=Folios(doc)
g=fitz.open(pdf)
t=fitz.open(pdf)
rows=list(csv.reader(open(root/'docs/registers/physical_zones.tsv'),delimiter='\t'))[1:]
used=set()
def change(p):
 ids=p.get_contents()+[x[0]for x in p.get_xobjects()]
 for j in ids:
  if j in used:continue
  used.add(j)
  z=doc.xref_stream(j)
  if not z:continue
  g.update_stream(j,re.sub(rb'\bBT\b',b'BT 3 Tr ',z,flags=re.S))
  # Keep clip operators. Suppress path paint while retaining every glyph.
  chunks=re.split(rb'(\bBT\b.*?\bET\b)',z,flags=re.S)
  for a in range(0,len(chunks),2):chunks[a]=re.sub(rb'(?<!\S)(?:f|f\*|F|s|S|B|b|b\*|B\*)(?!\S)',b'n',chunks[a])
  t.update_stream(j,b''.join(chunks))
def render(p,cl):
 pm=p.get_pixmap(matrix=fitz.Matrix(scale,scale),clip=cl,colorspace=fitz.csGRAY)
 return np.frombuffer(pm.samples,dtype=np.uint8).reshape(pm.height,pm.width)
scale=5
for pg,k,i,edge,top,bot,*_ in rows:
 if k.startswith('tab:'):continue
 p=doc[folio.index(pg)];change(p)
 cl=fitz.Rect(64,float(top),548,float(bot))
 obj=render(g[p.number],cl)
 txt=render(t[p.number],cl)
 full=render(p,cl)
 # Simultaneous dark strokes, or glyph ink missing from the final image.
 conflict=((obj<222)&(txt<222)) | ((txt<145)&(full.astype(int)>txt.astype(int)+52))
 y,x=np.where(conflict)
 flags=[]
 if len(x):
  xy=np.c_[x+int(cl.x0*scale),y+int(cl.y0*scale)]/scale
  for u,v,u1,v1,w,*z in p.get_text('words',clip=cl):
   hits=((xy[:,0]>=u-.8)&(xy[:,0]<=u1+.8)&(xy[:,1]>=v-.5)&(xy[:,1]<=v1+.5)).sum()
   if hits>1: flags.append('%s@%d,%d(%d)'%(w,u,v,hits))
 print(k,pg,i,len(x),' '.join(flags[:16]),flush=True)

