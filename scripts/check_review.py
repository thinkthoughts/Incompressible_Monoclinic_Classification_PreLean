"""Check the frozen editorial and planning registers against this release. No proof verification."""
from pathlib import Path
import csv,sys,hashlib,re
import fitz
root=Path(__file__).resolve().parents[1]
r=root/'docs/registers'
if not __debug__:raise RuntimeError('Use python with assertions enabled.')
def rows(name):
 with (r/(name+'.tsv')).open() as f:return list(csv.reader(f,delimiter='\t'))[1:]
locs={v[0]:[v[3],v[4],v[1]+':'+v[2]] for v in rows('current_statements')}
old=rows('edition21_to_22')
assert len(old)==686 and set(locs)=={a[0] for a in old} and all(locs[a[0]]==[a[7],a[8],a[5]+':'+a[6]] for a in old)
seen=set()
for n,k,x,p,s,deps,claim,status in rows('declaration_plan'):
 assert locs[k]==[x,p,s],(k,x,p,s,locs[k])
 assert n not in seen and set(deps.split())<=seen,n
 seen.add(n)
for e in rows('contact_ledger'):
 assert locs[e[-4]]==e[-3:],e
paper=root/'paper'
for f,j,name,desc,i,line in rows('first_use'):
 assert (paper/'sections'/f).read_text().splitlines()[int(j)-1]==line,(name,j)
assert set(str(i) for i in range(1,45))=={v[4] for v in rows('first_use') if v[4]}
from folios import Folios
with fitz.open(root/'release/Monoclinic.pdf') as doc: labels=Folios(doc).labels
assert {v[1] for v in rows('sentences')}==set(labels)
assert [v[0] for v in rows('page_layout')]==labels
assert len(rows('contact_ledger'))==33 and len(seen)==50
bib=re.findall(r'\\bibitem\{([^}]+)\}',(paper/'references.tex').read_text())
entries=rows('citation_evidence')
assert [(k,str(i)) for i,k in enumerate(bib,1)]==[tuple(x[:2]) for x in entries]
assert len(bib)==len(set(bib))
cit={k:set() for k in bib}
for p in sorted([*paper.glob('sections/*.tex'),*paper.glob('appendices/*.tex')]):
 for i,line in enumerate(p.read_text().splitlines(),1):
  for group in re.findall(r'\\cite(?:\[[^\]]*\])?\{(.*?)\}',line):
   for k in group.split(','):cit[k].add(p.stem+':'+str(i))
assert all(cit[k]==set(links.split(', ')) for k,_,_,_,links,*_ in entries)
build=root/'build'
if not (build/'Monoclinic.pdf').exists():build=root/'docs/build'
aux=(build/'Monoclinic.aux').read_text()
assert {k:str(i) for i,k in enumerate(bib,1)}==dict(re.findall(r'\\bibcite\{([^}]+)\}\{(\d+)\}',aux))
labels=set(re.findall(r'\\newlabel\{([^}]+)\}',aux))
assert set(locs)==labels and len(labels)==686
print('Labels, planning order, reading ledger, contacts and',sum(map(len,cit.values())),'citation sites agree.')
pos={k:(i,a,ip) for k,a,i,ip,*_ in rows('float_positions')}
assert all((pg,a,ip)==pos[k] and out=='pass' and a in ('top','bottom') for pg,k,_,a,_,_,ip,*_,out in rows('physical_zones'))
for k,p,z,*etc in rows('guide_review'):assert pos[k][:2]==(p,z)
assert len(pos)==len(rows('object_inventory'))==174
assert {v[0] for v in rows('figures')+rows('tables')+rows('guide_review')}==set(pos)
assert all(0<=int(pg)-int(ip)<=1 for pg,edge,ip in pos.values())
for k,num,p,f,j,*rest in rows('figures')+rows('tables'):
 assert [num,p,f+':'+j]==locs[k] and p==pos[k][0],k
print('174 top or bottom objects, same page or next page after their source introductions.')

pattern=re.compile(r'(?<!\\)\\\[.*?\\\]|\\begin\{((?:equation|align|multline|gather|alignat|flalign)\*?)\}.*?\\end\{\1\}',re.S)
displays={}
for folder in ['sections','appendices']:
 for p in (paper/folder).glob('*.tex'):
  src=p.read_text()
  for m in pattern.finditer(src):
   j=str(1+src.count('\n',0,m.start()))
   key=(str(p.relative_to(paper)),j)
   assert key not in displays,key
   displays[key]=hashlib.sha256(re.sub(r'\s+','',m[0]).encode()).hexdigest()

receipts={(f,j):h for _,_,f,j,_,h,_ in rows('display_comparison_21_22') if f}
assert displays==receipts and len(receipts)==1056,(len(displays),len(receipts))
print('All 1056 current display hashes recomputed.')
sa=(paper/'sections/atlas_rows.tex').read_text()
assert re.findall(r'^\$\\F([0-5])\$',sa,re.M)==['0','1','2','3','4','5']
assert sa.count(r'\AtlasRigidRows')==1 and sa.count(r'\\')==10
front=(paper/'sections/02b_classification.tex').read_text()
assert front.count(r'\AtlasBody')==2
assert [x.split(r'\begin{tabularx}')[0].count(r'\\') for x in front.split(r'\def\AtlasRigidRows')[1:]]==[0,3]
assert len(list((paper/'figures').glob('atlas_*.pdf')))==9
for file in (paper/'figures').glob('atlas_*.pdf'):
 k='fig:'+file.stem
 with fitz.open(file) as d:
  p=d[0]
  chunks=[span for block in p.get_text('dict')['blocks'] for line in block.get('lines',[]) for span in line['spans']]
  for word,ink in [('Teal',0x006f70),('Rust',0xad3c1e),('Gold',0x986311),('Navy',0x22384f)]:
   assert any(word in t['text'] and t['color']==ink for t in chunks),(k,word)
  assert all(w not in p.get_text().lower() for w in ['solid','dashed'])
  for num,ink in [('1',0x006f70),('2',0xad3c1e)]:
   assert sum(t['text'].strip()==num and t['color']==ink for t in chunks)>=(2 if k in ['fig:atlas_F4','fig:atlas_F0_polar','fig:atlas_F5'] else 4),k
assert int(locs['sec:fam0'][1])<=int(locs['fig:repeated'][1])<=int(locs['sec:pressure'][1])
print('Shared ten rows, three rigid insertions, nine material colour keys and proof plate locations checked.')
for ident,path,count,sha in rows('replay_runs'):
 item=root/path
 assert hashlib.sha256(item.read_bytes()).hexdigest()==sha
 assert re.findall(r'^Exit (\d+) seconds',item.read_text(),re.M)==['0']*int(count)
assert sum(int(x[2]) for x in rows('replay_runs'))==31
assert len(rows('replay_runs')) == 24
print('24 replay groups contain 31 successful invocations.')

flags={a[0]:int(a[3]) for a in (line.split() for line in (root/'docs/checks/ink.txt').read_text().splitlines())}
table=rows('figure_clearance')
assert len(table)==len(flags)==124
assert {k for k in pos if not k.startswith('tab:')}==set(flags)
for k,n,pg,path,kind,review,num,reason in table:
 assert int(num)==flags[k] and (root/path).is_file() and pg==pos[k][0]
 assert review and reason
print('Figure and guide clearance register covers all 124 release locations.')

for name,index in [('appendix_hashes',1),('theorem_hashes',2)]:
 items=rows(name)
 assert len(items)==(15 if name.startswith('appendix') else 35)
 for site in items:
  f=root/'paper'/site[0]
  edited=index==1 and site[0] in {'appendices/J.tex','appendices/K.tex','appendices/L.tex'}
  assert (site[-2]!=site[-1])==edited
  if index==1:assert hashlib.sha256(f.read_bytes()).hexdigest()==site[-1]
  else:
   blocks=re.finditer(r'\\begin\{(theorem|lemma|proposition|corollary)\}.*?\\end\{\1\}',f.read_text(),re.S)
   assert any(hashlib.sha256(m[0].encode()).hexdigest()==site[-1] for m in blocks)
print('Recomputed 35 result hashes and all 15 appendix source hashes.')
