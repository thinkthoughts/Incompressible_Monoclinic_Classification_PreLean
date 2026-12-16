"""Join every measured object to its insertion site, input asset and local introduction."""
from pathlib import Path
import re,csv
root=Path(__file__).resolve().parents[1]
base=root/'paper'
reg=root/'docs/registers'
def rd(k):
 with open(reg/(k+'.tsv')) as f:return list(csv.reader(f,delimiter='\t'))[1:]
fig={r[0]:r[5] for r in rd('figures')}
guides={r[0]:r[4] for r in rd('guide_review')}
site={};scope=[]
for f in sorted([*base.glob('sections/*.tex'),*base.glob('appendices/*.tex')]):
 lines=f.read_text().splitlines()
 for idx,s in enumerate(lines):
  m=re.search(r'\\(?:readmark\{((?:fig|tab|road):[^}]+)\}|smallmap\{([A-L])\})',s)
  if m:
   k=m[1] or 'road:'+m[2]
   assert k not in site
   start=next((j+1 for j in range(idx-1,-1,-1) if lines[j].strip() and not lines[j].startswith('%')),None)
   context=lines[start-1] if start else '(section opening)'
   if m[2]:context=s
   site[k]=[str(f.relative_to(root)),idx+1,context[:350]]
 full=f.read_text()
 for a in re.finditer(r'\\begin\{array\}',full):
  n=a.start()
  within=full[:n].rfind(r'\begin{dataresult}')>full[:n].rfind(r'\end{dataresult}')
  t=full[n:full.index(r'\end{array}',n)]
  scope.append([str(f.relative_to(root)),full[:n].count('\n')+1,'result table' if within else 'equation or relation system',' '.join(t.split())[:170]])
assert len(scope)==51
def save(k,o):
 with open(reg/(k+'.tsv'),'w') as f:csv.writer(f,delimiter='\t',lineterminator='\n').writerows(o)
save('array_review',[['source','line','treatment','excerpt']]+scope)
allrows=[['object','label','lead page','page','edge','insertion file','line','drawing or table source','local source context (TeX)']]
for pg,k,lab,edge,top,bot,ip,*_ in rd('physical_zones'):
 file,line,context=site.pop(k)
 asset=guides.get(k,fig.get(k,file))
 if asset.startswith('scripts/'):asset='paper/figures/'+k[4:]+'.pdf'
 if k=='fig:placements':asset='paper/figures/placements.tex'
 if k in ('tab:fixed','tab:atlas'):asset='paper/sections/atlas_rows.tex'
 assert (root/asset).is_file(),k
 allrows.append([k,lab,ip,pg,edge,file,line,asset,context])
assert not site,site
assets={r[7] for r in allrows[1:]}
assert r'\input{figures/mark_screw}' in (base/'sections/06_geometry.tex').read_text()
assets.add('paper/figures/mark_screw.tex')
for z in allrows[1:]:
 if z[0]=='fig:helix':z[7]+=' + paper/figures/mark_screw.tex'
for f in [*base.glob('figures/*.*'),*base.glob('roadmaps/*.tex')]:
 if f.name!='style.tex':assert str(f.relative_to(root)) in assets,f
save('object_inventory',allrows)
print(len(allrows)-1,'objects traced. All illustration and guide assets used.',len(scope),'array decisions.')

