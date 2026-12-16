"""Production checks for the printed five-case diagram and Appendix D navigation."""
import fitz,csv
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions.')
root=Path(__file__).resolve().parents[1]
from folios import Folios
doc=fitz.open(root/'release/Monoclinic.pdf')
folio=Folios(doc)
p=doc[folio.index(131)]
def mid(b):return (b.x0+b.x1)/2
def close(a,b):return abs(a-b)<.1
items=p.get_drawings()
row=sorted([i['rect'] for i in items if i['type']=='fs' and 80<i['rect'].width<83 and i['rect'].y0>420],key=mid)
assert len(row)==5
floor=max(r.y1 for r in row)
nextrow=sorted([i['rect'] for i in items if i['type']=='fs' and 202<i['rect'].width<207 and floor<i['rect'].y0<floor+20],key=mid)
assert len(nextrow)==2
ceiling=min(r.y0 for r in nextrow)
lines=[i['rect'] for i in items if i['type']=='s' and close(i['width'],.65) and i['rect'].y0>min(r.y1 for r in row) and i['rect'].y1<ceiling]
bars=sorted([z for z in lines if z.height<.01 and z.width>30],key=mid)
assert len(bars)==2 and close(bars[0].y0,bars[1].y0)
for bar,dx,below in zip(bars,[row[:3],row[3:]],nextrow):
 assert close(bar.x0,mid(dx[0])) and close(bar.x1,mid(dx[-1]))
 assert min(bar.y0-floor,ceiling-bar.y0)>6
 for r in dx:
  leg,=[u for u in lines if close(mid(u),mid(r)) and u.width<.01 and close(u.y1,bar.y0)]
  assert leg.y0>r.y1 and leg.y0<leg.y1
 out,=[u for u in lines if close(mid(u),mid(below)) and u.width<.01 and close(u.y0,bar.y0)]
 assert bar.x0<mid(out)<bar.x1 and bar.y0<out.y1<below.y0
 tip,=[i['rect'] for i in items if i['type']=='fs' and i['rect'].width<4 and close(mid(i['rect']),mid(below)) and bar.y0<i['rect'].y0<below.y0]
 assert tip.y1<below.y0 and tip.y0<out.y1
print('Page 131. Five vertical drops, two disjoint horizontal segments, and two single arrowheads checked on the PDF vector paths.')
print('Distance from lowest box edge to connector centerline %.2f pt. Distance to next row %.2f pt.'%(bars[0].y0-floor,ceiling-bars[0].y0))
def plain(p):return ' '.join(doc[folio.index(p)].get_text().split())
assert 'Purely normal forces.'in plain(131) and 'Tangential forces.'in plain(131)
assert 'In the geometric arguments' in plain(131) and 'In the algebraic part of Case 2.2' in plain(131)
names=doc.resolve_names()
for k,n in zip('ABCD',[133,137,141,144]):
 assert names['road:'+k]['page']==folio.index(n+1)
 for s in ['Hypotheses.', 'Claim.', 'Why it is needed.', 'Local notation.', 'Dependencies.']:assert s in plain(n),(n,s)
 print('Appendix',k,'opens on',n,'and its roadmap starts on',n+1)
for i,t,n in [(1,'parallel',155),(2,'radial',160)]:
 key='road:D_'+t
 case='Case 1.3.'+str(i)
 link,=[l for l in doc[folio.index(145)].get_links()if l.get('nameddest')==key]
 assert link['page']==names[key]['page']==folio.index(n)
 label=doc[folio.index(145)].get_text(clip=link['from']+(-1,-2,1,2)).strip().splitlines()[0]
 assert case in label and t.capitalize() in label,label
 assert case+' — Moving the '+t+' grid' in plain(n),n
 print(label,'links to the guide on page',n)
assert plain(163).index('Returning to the specimen.')<plain(163).index('Consider a point on the boundary')<plain(163).index('Conclusion for the classification.')
print('Page 163. The return and boundary paragraphs precede the conclusion.')

