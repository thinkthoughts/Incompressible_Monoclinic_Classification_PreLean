"""Check editorial routes by destination name and location, independently of print text."""
from pathlib import Path
import csv,fitz
if not __debug__:raise SystemExit('Enable assertions')
r=Path(__file__).resolve().parents[1]
with (r/'docs/registers/current_statements.tsv').open() as f:
 rows=list(csv.reader(f,delimiter='\t'))[1:]
from folios import Folios
pdf=fitz.open(r/'release/Monoclinic.pdf')
folio=Folios(pdf)
names=pdf.resolve_names()
addr={k:(int(p),anch) for k,_,_,_,p,anch,*_ in rows}
for k,(p,anchor) in addr.items():
 assert folio.label(names[anchor]['page'])==p,k
assert folio.label(names['road:overview']['page'])==addr['fig:overview'][0]
print(len(addr),'current keys agree with resolved PDF destinations. Legacy overview anchor preserved.')
def links(pg,keys):
 targets={(folio.label(x.get('page',-1)),x.get('nameddest','')) for x in pdf[folio.index(pg)].get_links()}
 for k in keys.split():assert addr[k] in targets,(pg,k,addr[k])
 print('p.',pg,'verified',len(keys.split()),'distinct route target'+('s' if len(keys.split())!=1 else ''))
links(9,'part:I part:classification-overview part:II part:III part:IV part:V part:VI part:VII tab:families tab:fixed tab:rigid tab:atlas sec:maps sec:routes sec:normal-plane frame sec:rigid-reduction sec:restore guide:proof app:A app:K app:L')
links(50,'part:II part:III part:IV part:V part:VI part:VII sec:restore sec:fam0 sec:fam1 sec:fam2 sec:fam3 sec:fam4 sec:fam5')
links(72,'sec:rigidmaps tab:channels fig:dyads')
links(74,'common fivegrad normalforces sec:restore')
links(83,'fig:decisions app:A tab:rigid-routes')
links(84,'app:G app:A app:B app:C app:D app:E app:F app:K sec:restore pair part:IV part:V')
links(85,'app:F app:H app:K dimension app:G part:IV part:V fig:proof-architectures')
assert addr['identity'][1]!=addr['rigid-gram-reduction'][1]
print('Equation (24.1) and Lemma 24.1 have distinct destinations.')

links(addr['fig:rank-chain'][0],'app:F app:H app:K app:G')
links(addr['fig:gallery'][0],'app:H app:I')
links(folio.label(names['road:case_tree']['page']),'app:A app:B app:C app:D app:E app:F app:G app:H app:K')
links(folio.label(names['road:case1']['page']),'app:A app:B app:C app:D')
links(folio.label(names['road:A']['page']),'app:B app:D')
links(folio.label(names['road:geometry_bridge']['page']),'app:F app:H app:K app:G')
links(folio.label(names['road:F']['page']),'app:H app:K app:G')
links(folio.label(names['road:algebra']['page']),'app:F app:H app:I app:J app:K')
links(addr['tab:drivers'][0],'app:A app:E app:F app:G app:H app:I app:J app:K')
links(4,'sec:untwisted sec:grid sec:charts sec:flatgrid sec:gridwalk sec:pressuregrid sec:profiles sec:spacing sec:pressureparallel sec:pressureradial sec:case1return sec:twisted sec:sim sec:screw sec:twoMotions')
links(95,'leaf app:D gridtest zero')
links(97,'app:radial zero app:B app:C app:D app:A')
links(99,'eq:force screwTest app:E')
links(100,'eq:carry fig:generate app:G pair part:V')
links(101,'app:G s:compact s:E31 s:E38 s:pair eq:carry pair part:V')
links(102,'pair app:H')
links(104,'rigid eq:carry')
links(addr['fig:rank-chain'][0],'pair app:F app:H app:K app:G')

links(folio.label(names['road:dimension_path']['page']),'app:H app:I app:J app:K app:F app:G fig:rank-chain')
links(addr['sec:restore'][0]-1,'pair app:F app:G dimension sec:projective')
links(4,'sec:records sec:projective sec:stationary sec:connections sec:contracting sec:nilpotent')

links(5,'sec:restore sec:frame-completion sec:opening-restored sec:material-completion')
links(addr['fig:atlas_F0'][0]-1,'sec:response atlaspressure')
def arc(start,stop,keys):
 pages=range(addr[start][0],addr[stop][0]+1)
 dest={(folio.label(it.get('page',-1)),it.get('nameddest','')) for pg in pages for it in pdf[folio.index(pg)].get_links()}
 for k in keys.split():assert addr[k] in dest,(start,k)
 print(start,len(keys.split()),'destinations on the indicated assembly pages.')
arc('sec:restore','sec:restore','fig:overview part:II part:IV part:V fig:decisions rigid app:E fig:rank-chain dimension sec:projective app:F motion eq:carry pair app:G zero app:B app:D app:C app:A frame')
arc('sec:opening-restored','sec:opening-restored','fig:textures fig:rigid_atlas rigid-gram-reduction common frame rigid sec:layouts forceparts sec:response sec:rigid-reduction tab:rigid')
arc('sec:material-completion','sec:material-completion','atlas sec:maps nonrigid tab:atlas rigid-gram-reduction rigid sec:opening-restored part:I atlaspressure sec:universal fig:bend fig:atlas_F1 fig:rigid_atlas app:H app:K app:L part:VII')

# Appendix E through G
links(164,'sec:E-expansion sec:E-restored')
links(172,'s:F4 s:F10 s:rotation s:kernel app:H app:K part:V sec:projective app:F app:G')
links(173,'dimension')
with (r/'docs/registers/physical_zones.tsv').open() as f:
 band,=[x for x in csv.reader(f,delimiter='\t') if x[1]=='road:geometry_bridge']
hits=pdf[folio.index(172)].get_links()
inside=[x for x in hits if float(band[4])<x['from'].y0<float(band[5])]
assert [(folio.label(x['page']),x['nameddest']) for x in sorted(inside,key=lambda x:(x['from'].y0,x['from'].x0))]==[addr[k] for k in 'app:F s:F4 s:rotation app:H app:K app:F s:kernel app:G app:G app:G'.split()]
assert [addr[k][0] for k in 's:F4 s:F10 s:rotation s:kernel sec:projective'.split()]==[173,173,174,175,106]
print('Page 172 guide verified in reading order from F.1 through F.3, via H and K, back to F.4, then all three G branches.')

# The local guide and its earlier use as Figure 73 share one drawing.
# Read within the measured diagram rectangles to exclude nearby prose links.
with (r/'docs/registers/physical_zones.tsv').open() as f:
 zones={x[1]:x for x in list(csv.reader(f,delimiter='\t'))[1:]}
def diagram(k,seq):
 n,_,_,_,t,b,*_=zones[k]
 hits=[it for it in pdf[folio.index(n)].get_links() if float(t)<=it['from'].y0<=float(b)]
 hits.sort(key=lambda l:(round(l['from'].y0/4),l['from'].x0))
 assert [(folio.label(x['page']),x['nameddest']) for x in hits]==[addr[key]for key in seq.split()],(k,[(x['from'].x0,x['from'].y0,x['nameddest'])for x in hits])
 print('p.',n,k,'verified in order:',seq or 'no added links')
 return hits
diagram('fig:transfer','app:I')
diagram('road:algebra','app:H app:I app:J app:K app:F')
diagram('road:H','s:G2 s:J10 s:G6 s:G9 s:H3 s:G6 s:H8 app:I')
diagram('fig:cut-data','tab:calcH759 s:H4 tab:calcH794')
links(211,'app:I')
links(212,'app:H guide:contact')
for k,seq in [('road:I','app:H s:K3 s:K14 s:L2 s:L19 s:L21 s:M16 s:T11 s:T27 s:M18 s:N19 app:J app:K'),
              ('road:incidence','app:J app:K'),('road:I_counts','app:J app:K')]:
 a,b=diagram(k,seq)[-2:]
 assert a['from'].x1<306<b['from'].x0 and abs(a['from'].y0-b['from'].y0)<1
links(271,'app:K app:J')
assert addr['app:J'][0]==272 and addr['app:K'][0]==322
print('Endpoint labels link left to Appendix J, right to Appendix K. Both targets recur in the concluding paragraph.')

# Closing guides, theorem return and the three existing review questions.
diagram('road:J','app:I s:O2 s:P9 s:Q3 s:Q11 s:R3 s:P19 s:S3 s:S16 s:T3 s:T9 app:I app:K')
diagram('road:K','app:I app:J s:U2 s:U9 s:U11 s:U13 s:U18 s:U15 app:F s:U18 s:U15')
diagram('fig:deform','s:U13 fig:leading')
links(addr['app:J'][0],'app:I')
links(addr['app:K'][0]-1,'app:I app:K')
links(addr['app:K'][0],'app:I app:J')
links(addr['app:L'][0]-1,'dimension app:F app:G')
links(addr['tab:drivers'][0],'tiltfinite sec:turning-frame sec:fam0 app:D sec:pressureparallel sec:pressureradial dimension app:H app:K rigid atlas')
assert len({addr[x][1] for x in ('radius','sec:turning-frame','tiltfinite','tab:fibre')})==4
assert addr['tab:drivers'][0]==336 and addr['tab:calcL14'][0]==334
assert {v[0]:v[3]for v in rows if v[0] in ('tab:drivers','tab:calcL14')}=={'tab:drivers':'13','tab:calcL14':'L.1'}
print('Four different destinations numbered 21.1 remain distinct. Global Table 13 and local Table L.1 checked.')
with open(r/'docs/registers/appendix_L_review.tsv')as f:
 ledger=list(csv.reader(f,delimiter='\t'))[1:]
assert len(ledger)==3
last=pdf[folio.index(addr['tab:drivers'][0])]
highest=last.search_for('Independent review pending')[0].y0
observed=[it['nameddest'] for it in last.get_links() if it['from'].y0>=highest]
assert observed==[addr[k][1] for k in 'tiltfinite sec:turning-frame sec:fam0 app:D sec:pressureparallel sec:pressureradial dimension app:H app:K rigid atlas'.split()]
for origin,q,keys,dest,scope,status in ledger:
 assert origin=='§L.4, p. 336' and status=='Independent review pending'
 assert q in (r/'paper/appendices/L.tex').read_text()
 assert ', '.join(next(v[3] for v in rows if v[0]==k)+' (p. '+str(addr[k][0])+')' for k in keys.split())==dest
print('All three pending questions located. The H through K range links its endpoints. The ledger resolves each of the four appendices.')
