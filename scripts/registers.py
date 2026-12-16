"""Update locators from the finished build. The released baseline columns are carried forward."""
import csv,re
from pathlib import Path
from collections import defaultdict
import fitz
root=Path(__file__).resolve().parents[1]
reg=root/'docs/registers'
def read(p):
 with (reg/(p+'.tsv')).open() as f:return list(csv.reader(f,delimiter='\t'))
def save(p,rows):
 with (reg/(p+'.tsv')).open('w',newline='') as f:
  csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rows)
files=sorted((root/'paper/sections').glob('*.tex'))+sorted((root/'paper/appendices').glob('*.tex'))
build=root/'build'
if not (build/'Monoclinic.pdf').exists():build=root/'docs/build'
aux=(build/'Monoclinic.aux').read_text()
from folios import Folios
pdf=fitz.open(root/'release/Monoclinic.pdf')
folio=Folios(pdf)
names=pdf.resolve_names()
records={}
for line in aux.splitlines():
 if not line.startswith(r'\newlabel{'):continue
 m=re.match(r'\\newlabel\{(.*?)\}\{\{(.*?)\}\{(\d+)\}\{(.*)\}\{([^{}]+)\}\{\}\}$',line)
 assert m,line
 k,n,p,title,anchor=m.groups()
 assert k not in records,k
 assert folio.label(names[anchor]['page'])==int(p),(k,p,anchor,names[anchor])
 records[k]=(n.strip('{}'),p,anchor,title)
files.extend([root/'paper/preface.tex',root/'paper/concluding-remarks.tex'])
defs={};uses=defaultdict(list)
for f in files:
 for no,t in enumerate(f.read_text().splitlines(),1):
  for k in re.findall(r'\\(?:readmark|label|shared)\{([^}]+)\}',t)+re.findall(r'\\proofmodule.*?\}\{(guide:[^}]+)\}',t)+re.findall(r'\\supportresult\{[^}]*\}\{([^}]+)\}',t):
   if k in records:defs.setdefault(k,[str(f.relative_to(root/'paper')),no,t.strip()])
  for k in re.findall(r'\\(?:eqref|ref|pageref|autoref)\*?\{([^}]+)\}|\\hyperref\[([^\]]+)\]|\\sref\{([^}]+)\}|\\(?:ap|route)\{([A-L])\}',t):
   a,b,c,d=k
   entry=a or b or ('s:'+c if c else 'app:'+d)
   if entry in records:uses[entry].append(f.stem+':'+str(no))
for f in sorted(files+list((root/'paper/figures').glob('*.tex'))+list((root/'paper/roadmaps').glob('*.tex'))):
 for no,t in enumerate(f.read_text().splitlines(),1):
  tag=(f.stem if f in files else f.relative_to(root/'paper').with_suffix('').as_posix())+':'+str(no)
  for a,b in re.findall(r'\\apps?(?:Full|Short)\{([A-L])\}(?:\{([A-L])\})?',t):
   for c in (a,b):
    if c:uses['app:'+c].append(tag)
  if f.stem=='incidence':
   for c in re.findall(r'\\IncidenceDestination\{([JK])\}',t):uses['app:'+c].append(tag)
  if f not in files:
   for k in re.findall(r'\\ref\{((?:app|s):[^}]+)\}',t):uses[k].append(tag)
assert set(records)==set(defs),set(records)-set(defs)
old=read('statements_21')
keys={r[0]:r for r in old[1:]}
assert not set(keys)-set(records),set(keys)-set(records)
header=old[0]
out=[]
for k,(file,no,ctx) in sorted(defs.items(),key=lambda item:item[1][:2]):
 n,p,a,t=records[k]
 out.append([k,file,no,n,p,a,keys[k][6] if k in keys else '',','.join(uses[k]),ctx])
current={a[0]:a for a in out}
base=[r[:5] for r in read('statements_21')[1:]]
save('current_statements',[header]+out)
prev=read('figures');pre={r[0]:r for r in prev[1:]}
figs=[];tabs=[]
# The current caption register gives the per-figure editorial treatment.
decisions={}
titles={a:b for f in files for a,b in re.findall(r'\\begin\{dataresult\}\{(.*?)\}\{(.*)\}$',f.read_text(),re.M)}
for k,(n,p,anchor,title) in records.items():
 if not k.startswith(('fig:','tab:')):continue
 name=k.split(':')[1]
 entry=[k,n,p,*current[k][1:3]]
 if k.startswith('tab:'):
  tabs.append(entry+[titles.get(name,title)]);continue
 if name=='transfer':src='paper/roadmaps/incidence.tex'
 elif name=='overview':src='paper/roadmaps/overview.tex'
 elif name=='placements':src='scripts/placement_grid.py'
 elif (root/('paper/figures/'+name+'.tex')).exists():src='paper/figures/'+name+'.tex'
 elif name in ('two_cones','cone','returnfan','leading','interpolate'):src='scripts/algebra_plates.py'
 elif name in ('torus_charts','cylinder_charts'):src='scripts/isothermic_figures.py'
 elif name in ('case_atlas','case_cell'):src='scripts/render_case_figures.py'
 elif name=='rigid_atlas':src='scripts/rigid_atlas.py'
 elif name.startswith('atlas_'):src='scripts/draw_atlas.py'
 elif name in ('bend','directors','curvature','normal','coordinates','textures','cone','directions'):src='scripts/illustrate.py'
 else:src='scripts/sections.py'
 assert (root/src).exists(),src
 note={'orders':'Ideal notation and pressure divisor','rate-section':'Remove the origin from the sampled points','deform':'Rescaled axes and limiting parabola'}.get(name,'Retained artwork and caption')
 figs.append(entry+[src,title,note])
save('figures',[prev[0][:6]+['caption','artwork and caption treatment']]+figs)
save('tables',[prev[0][:5]+['caption']]+tabs)
print(len(records),'anchors resolved,',len(base),'carried forward,',len(figs),'figures and',len(tabs),'tables.')

