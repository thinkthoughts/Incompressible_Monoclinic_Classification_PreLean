"""Screen glyph boxes. Ordinary kerning, math accents and font encodings also produce flags."""
import fitz,csv
from pathlib import Path
root=Path(__file__).resolve().parents[1]
from scipy.spatial import cKDTree
from folios import Folios
doc=fitz.open(root/'release/Monoclinic.pdf')
folio=Folios(doc)
for pg,key,num,edge,top,bot,*_ in list(csv.reader(open(root/'docs/registers/physical_zones.tsv'),delimiter='\t'))[1:]:
 if key.startswith('tab:'):continue
 group=[(u,x,y,X,Y)for line in doc[folio.index(pg)].get_texttrace() for u,_,pt,(x,y,X,Y) in line['chars'] if float(top)<(Y+y)/2<float(bot) and X-x>1 and chr(u).strip()]
 if not group:continue
 flags=[]
 for m,n in cKDTree([((a+c)/2,(b+d)/2)for u,a,b,c,d in group]).query_pairs(7):
  u,a,b,c,d=group[m];v,A,B,C,D=group[n]
  if (min(c,C)-max(a,A))>.25*min(c-a,C-A) and (min(d,D)-max(b,B))>.34*min(d-b,D-B):flags.append((chr(u)+chr(v),round(a),round(b)))
 if flags:print(key,len(flags),sorted(flags))
