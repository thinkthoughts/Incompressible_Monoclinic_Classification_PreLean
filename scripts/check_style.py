"""Regression of the reviewed source sites, titles, and printed routes. Requires the released PDF."""
from pathlib import Path
from collections import Counter
import csv, fitz, hashlib, re
if not __debug__:raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parents[1]
d=root/'docs'
p=root/'paper'
def read(t):
 with open(d/'registers'/(t+'.tsv')) as f:return list(csv.reader(f,delimiter='\t'))[1:]
edits=read('editorial_audit')
assert len(edits)==len({e[0] for e in edits})==32
loc={r[0]:r for r in read('current_statements')}
zones={r[1]:r[0] for r in read('physical_zones')}
for i,f,prev,where,priority,request,n,k,num,pg,digest in edits:
 line=(p/f).read_text().splitlines()[int(n)-1]
 assert line and hashlib.sha256(line.encode()).hexdigest()==digest,(f,n)
 if k in loc:assert loc[k][3:5]==[num,pg]
 else:assert num=='guide' and zones[k]==pg
print(len(edits),'review items match revised source lines and reference points.')
old=read('edition21_to_22')
assert len(old)==len(loc)==686
assert [x[0] for x in old if not x[1]]==['sec:turning-frame']
assert all(x[3:5]==x[7:9] for x in old if x[1])
for k,_,_,_,_,*x in old:assert loc[k][1:6]==x
print('All 685 previous keys carried forward.')
from folios import Folios
doc=fitz.open(root/'release/Monoclinic.pdf')
folio=Folios(doc)
toc=(d/'build/Monoclinic.toc').read_text()
titles=[t for _,t,_ in folio.arabic_outline(doc)]
front=' '.join(doc[0].get_text().split())
assert all(t in front for t in ('John A. Evans','Ann and H.J. Smead Department of Aerospace Engineering Sciences','University of Colorado Boulder','john.a.evans@colorado.edu'))
assert doc.metadata['author']=='John A. Evans'
assert [x.get('uri') for x in doc[0].get_links()]==['mailto:john.a.evans@colorado.edu']
assert all(t not in front for t in ('Review manuscript', 'edition', 'Scope.')) and 'proposed local classification' in front and '44 fixed polynomial laws' in front
assert 'Lemma 21.1 on page 62' in (root/'verification/README.md').read_text()
assert any(x[0]=='tiltfinite' and x[3:5]==['21.1','62'] for x in read('current_statements'))
print('Author, affiliation, email link, proposed status, law count, and current inclination locator confirmed.')
for t in ['Rigid placements: The Euclidean geometry problem','Rigid placements: Geometric classification by case','Rigid placements: Algebraic rigidity','The complementary umbilic case: Spherical leaves']:
 assert t in toc and sum(t in x for x in titles)==1,t
assert all(not re.search(r':\s+[a-z]',t) for t in titles)
print('All four retitled entries occur in the TeX contents and PDF outline. All colon titles in the outline checked.')
part=[(lv,x,n)for lv,x,n in folio.arabic_outline(doc) if int(loc['part:IV'][4])<=n<int(loc['part:V'][4])]
assert len(doc.get_toc())==512 and sum(lv==4 and n>=int(loc["app:A"][4])for lv,x,n in folio.arabic_outline(doc))==176
assert [x for lv,x,n in part if lv==2]==['29 Case 1 — Zero twist','30 Case 2 — Nonzero twist']
assert [x.split()[0]for lv,x,n in part if lv==3]==['29.1','29.2','29.3','29.4','30.1','30.2','30.3']
assert [x.split()[0]for lv,x,n in part if lv==4]==['29.4.'+str(i) for i in range(1,10)]
lks={v.get('nameddest') for j in range(1,5) for v in doc[j].get_links()}
for lv,x,n in part:
 if lv==1:continue
 num=x.split()[0]
 h=['section','subsection','subsubsection'][lv-2]
 dest,=[r[5] for r in loc.values() if r[3]==num and r[4]==str(n) and r[5].startswith(h+'.')]
 assert dest in lks and ('{'+h+'}{\\numberline {'+num+'}') in toc and ('{'+str(n)+'}{'+dest+'}') in toc
print('Two Part V sections, seven subsections and nine nested headings agree in the linked contents, outline and address register.')
src='\n'.join(f.read_text() for f in p.rglob('*.tex') if f.name!='preamble.tex')
assert not re.search(r'\\ap\{',src)
assert not re.search(r'(?:Appendix|Appendices|Apps?\.)[~ ]+\\apps?(?:Full|Short)',src)
for a,b in re.findall(r'\\apps(?:Short|Full)\{([A-L])\}\{([A-L])\}',src):assert a<b
print('Legacy ap calls and double prefixes absent. Linked range endpoints ordered.')
intro=(p/'sections/01_opening.tex').read_text()
for s in ['Where twist vanishes throughout a neighborhood','shear vanishes identically, Case~2.1','both nonzero, Case~2.2','five variations','at least two independent combinations','independent spatial velocities']:assert s in intro
bridge=(p/'sections/05_frame.tex').read_text()
assert re.findall(r'&\\appShort\{([A-L])\}',bridge)==list('ABCDEG')
assert r'&\appsShort{F}{K}' in bridge
for k in ['polar','raw']:
 t=(p/'figures'/(k+'.tex')).read_text()
 assert '.90' in t and '1.49' in t
assert bridge.count('$0.90$ and $1.49$')==2
print('Opening split, rank explanation, Table 12 details, and polar sampling pair checked.')
zones=read('physical_zones')
keys={x[0]:x[5] for x in read('current_statements')}
for obj,expect in [('tab:rigid-routes','ABCDEGFK'),('road:pressure_grid','DD'),('road:obstruction','G'),('road:paths','FHKFG'),('fig:rank-chain','FHKFG'),('fig:gallery','IH'),('road:case_tree','BCDEFKBDEFKA'),('road:case1','ABCDA'),('road:geometry_bridge','FHKFGGG'),('road:dimension_path','HIJKFG'),('road:algebra','HIJKF'),('tab:drivers','AEFGHIIJJK')]:
 n,_,_,edge,t,b,*_=next(row for row in zones if row[1]==obj)
 links=Counter(x.get('nameddest')for x in doc[folio.index(n)].get_links() if float(t)-2<=(x['from'].y0+x['from'].y1)/2<=float(b)+2)
 requested=Counter(keys['app:'+c] for c in expect)
 assert not requested-links,(obj,requested-links)
 print('Within',obj,'on p.',n,sum(requested.values()),'appendix destinations including repetitions checked.')
pos=next(row for row in zones if row[1]=='road:paths')
gap=float(pos[4])-float(pos[9])
assert pos[0]=='85' and pos[3]=='bottom' and 0<gap<60
print('p. 85 measured body-to-guide separation %.2f pt.'%gap)
print('These checks cover explicit editorial targets. Serial punctuation elsewhere requires contextual reading.')


for n,code in enumerate('records projective stationary connections contracting nilpotent restore'.split(),31):
 a=loc['sec:'+code]
 assert a[3]==str(n) and a[5] in lks and a[5] in toc
 assert any(lv==2 and x.startswith(str(n)+' ') and pg==int(a[4]) for lv,x,pg in folio.arabic_outline(doc))
print('All six sections of Part VI and assembly in Section 37 agree with the linked contents and outline.')

algebra=(p/'sections/07_algebra.tex').read_text()
headings=re.findall(r'\\subsection\{(.*?)\}',algebra)
for h in ['Frame measurements','Positivity of the scale bundle','Branches and normalization','Stationarity modulo the group','Invariant lines of the remaining comparison','The whole-line test','The stationary-plane test']:
 assert h in headings and sum(t.partition(' ')[2]==h for t in titles)==1,h
assert not any('?' in v for v in headings)
assembly=(p/'sections/08_assembly.tex').read_text()
assert len(re.findall(r'\\begin\{proof\}',assembly))==2 and assembly.index('Proof of Theorem~\\ref{rigid}')<assembly.index('Proof of Theorem~\\ref{atlas}')
assert [loc['sec:'+name][3] for name in ('frame-completion','opening-restored','material-completion')]==['37.1','37.2','37.3']
assert all(loc['sec:'+name][5] in lks for name in ('frame-completion','opening-restored','material-completion'))
assert all(s in assembly for s in [r'\ref{zero}',r'\ref{fig:textures}',r'\ref{fig:rigid_atlas}',r'\ref{fig:bend}',r'\ref{tab:atlas}',r'\ref{sec:universal}',r'\appFull{L}'])
print('Seven Part VI headings, three linked assembly subsections, and both closing proofs checked.')

def normalized(page):
 return ' '.join(doc[folio.index(page)].get_text().replace('-\n','').split())
assert 'a single smooth function of eight scalar arguments, with no separate dependence on material position' in normalized(1)
assert 'Even at equal strain, the energy can vary with the angle between the lines.' in normalized(6)
assert 'We exclude additional explicit dependence on X' in normalized(25)
assert 'for every single law of Section 10.1' in normalized(28)
assert 'the fixed law $W(y)=y_9y_4$' in bridge
print('Common energy function and variable readings checked on pages 1, 6, 25, 28, and in the source of Section 24.4.')
assert set(loc)=={x[0] for x in old}
assert loc['guide:algebra'][4]=='189'
for k in 'EFG':
 t=(p/'appendices'/(k+'.tex')).read_text().rstrip()
 assert t.splitlines()[-1].startswith(r'\deliver{')
for idx,title in [('F.2','Reconstruction of the derivative state'),('G.1','The generated similarity algebra')]:
 assert idx+' '+title in titles and title in toc
print('Appendices E, F, G end with their conclusions. F.2 and G.1 titles agree. Algebraic module opens on p. 189.')

openings=[n for level,title,n in folio.arabic_outline(doc) if level==1 or title.startswith('Appendix ')]
assert openings==[2,6,10,15,35,51,72,86,102,128,131,133,137,141,144,164,173,177,190,212,272,322,334]
for n in openings:
 assert 65<min(w[1] for w in doc[folio.index(n)].get_text('words') if w[1]>54)<74
print('Fresh openings for contents, Sections 1 and 2, all eight parts, and all twelve appendices.')
