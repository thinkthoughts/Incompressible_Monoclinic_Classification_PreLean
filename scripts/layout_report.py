"""Build the stand-alone layout review from the final article and its physical register."""
import fitz, csv
from pathlib import Path
root=Path(__file__).resolve().parents[1]
d=root/'docs'
from folios import Folios
src=fitz.open(root/'release/Monoclinic.pdf')
folio=Folios(src)
out=fitz.open()
with open(d/'registers/physical_zones.tsv') as f: rows=list(csv.reader(f,delimiter='\t'))[1:]
row={a[1]:a for a in rows}
assert len(rows)==174 and len(src)>300
def rgb(c):return tuple(int(c[i:i+2],16)/255 for i in (0,2,4))
navy,teal,rust,muted,light,sky=map(rgb,('182F40','006B6C','A43D24','4F6573','EFF5F5','BED1D7'))
def tx(x,y,s,sz=10,ft='helv',c=navy):
 assert 0<=x and x+fitz.get_text_length(s,fontname=ft,fontsize=sz)<583,(x,s)
 pg.insert_text((x,y),s,fontsize=sz,fontname=ft,color=c)
def line(y):pg.draw_line((44,y),(568,y),color=sky,width=.65)
def para(x,y,w,s,sz=11.2,ft='helv',c=navy):
 l=''
 for a in s.split():
  if fitz.get_text_length(l+' '+a,fontname=ft,fontsize=sz)>w:
   tx(x,y,l,sz,ft,c);y+=sz*1.36;l=''
  l=(l+' '+a).strip()
 if l:tx(x,y,l,sz,ft,c)
 return y+sz*1.36
def start(k,title):
 global pg
 pg=out.new_page(width=612,height=792)
 tx(44,39,'MONOCLINIC     /     LAYOUT REVIEW',9,'hebo',teal)
 tx(440,39,k,9,'hebo',rust)
 line(50);tx(44,88,title,26,'tibo')
 line(746);tx(44,765,'16 DEC 2026      /      Manuscript       ·       Printed page numbers throughout',8.4,'helv',muted)
 tx(539,765,'%02d'%len(out),10,'hebo',teal)
def plate(k,x,y,w):
 n,_,lab,ed,top,bot,*_=row[k]
 clip=fitz.Rect(67,float(top)-2,545,float(bot)+2)
 r=fitz.Rect(x,y,x+w,y+w*clip.height/clip.width)
 pg.show_pdf_page(r,src,folio.index(n),clip=clip)
 return r.y1
toc=[]
def sheet(tag,title):
 start(tag,title)
 toc.append([1,title,len(out)])
def crop(n,t,b,y):
 pg.show_pdf_page(fitz.Rect(67,y,545,y+b-t),src,folio.index(n),clip=fitz.Rect(67,t,545,b))
def tag(n,y,name):
 tx(44,y,'p. '+str(n)+'     /     '+name.upper(),9.5,'hebo',teal)
def jump(n,y,text):
 tx(44,y,text,10,'hebo',teal)
 links.append((len(out)-1,fitz.Rect(42,y-12,245,y+4),n-1))
links=[]
def go(x,y,k,s):
 tx(x,y,s,10,'hebo',teal)
 links.append((len(out)-1,fitz.Rect(x-2,y-11,x+fitz.get_text_length(s,fontname='hebo',fontsize=10)+2,y+3),k-1))
def back():
 go(44,731,1,'Return to the contracting contact')
def conclusion(n,y):
 hits=src[folio.index(n)].search_for('Conclusion for the classification')
 assert len(hits)==1
 top=hits[0].y0-3
 bot=max(w[3] for w in src[folio.index(n)].get_text('words') if top<w[1]<735)+4
 assert y+bot-top<720
 crop(n,top,bot,y)
sheet('APPENDIX J','The contracting contact')
tag(273,119,'Two cones and two residual dimensions')
assert plate('road:J',67,129,478)<460
tag(321,490,'What remains under the standing hypothesis?')
conclusion(321,504)
line(581)
para(44,609,516,'Read the alternatives on page 271 before following the last arrow. One component is under discussion throughout. The exclusion on page 321 leaves the other lift on that component if the slice has dimension at least two.',11.5)
go(44,727,2,'Two readings')
go(140,727,3,'Departures')
go(230,727,4,'Real measurements')
go(366,727,5,'Verification')
go(463,727,6,'Referee questions')
sheet('APPENDIX J','Which dimension does the cut bound?')
tag(290,118,'The slice and the pressure divisor')
assert plate('road:J_dims',67,129,478)<302
tag(290,326,'Figure 93    /    Normal order along the curve and a section of the positive cone')
assert plate('fig:orders',67,337,478)<506
tag(318,531,'Figure 94    /    The ratio requires a nonzero denominator')
assert plate('fig:rate-section',67,542,478)<716
back()
sheet('APPENDIX K','Two departures, one order comparison')
tag(323,118,'The classification of departures and the order of the proof')
assert plate('road:K',67,129,478)<410
tag(328,441,'Figure 95    /    Rescaling before the limit')
assert plate('fig:deform',67,452,478)<625
para(44,655,517,'The dashed parabola uses the two rescaled readings of §K.6. The arrow in the other panel belongs to the moving comparison. Follow the argument on the moving cylinder in §K.7 before reading the stationary exclusion in §K.8.',11)
back()
sheet('APPENDIX K','Back to real measurements')
tag(332,121,'Figure 96    /    Two different projections')
assert plate('fig:last-plane',67,132,478)<308
tag(333,350,'From the component bound to transport')
crop(333,360,534,362)
line(574)
para(44,605,510,'The last two paragraphs move from algebraic dependence to rank on the body. The conclusion then returns Theorem 32.1 to the transport argument in Appendix F. Appendix G uses the resulting geometric information.',11.5)
back()
sheet('APPENDIX L','What does a calculation verify?')
tag(335,118,'The application of a certificate')
assert plate('road:L',67,129,478)<370
tag(336,402,'Table 13    /    The directory index uses the global table counter')
assert plate('tab:drivers',67,413,478)<696
back()
sheet('APPENDIX L','Three questions for independent review')
tag(336,120,'Closing paragraphs and proof obligations')
crop(336,350,710,132)
line(522)
tx(44,553,'Finding the three routes in the printed manuscript',15,'tibo')
for y,a,b in [(586,'Repeated eigenspace','§21.1 on p. 59, Lemma 21.1 on p. 62, and §22 on p. 66.'),(623,'Drift and spacing','§§29.4.7 and 29.4.8 on pp. 96 and 97, then Appendix D on p. 144.'),(660,'The chosen component','Theorem 32.1 on p. 106, then Appendices H, I, J, and K on pp. 190, 212, 272, and 322.')]:
 tx(44,y,a,10.3,'hebo',teal)
 para(190,y,367,b,10.5)
back()
for n,area,k in links:out[n].insert_link({'kind':fitz.LINK_GOTO,'from':area,'page':k,'to':fitz.Point(0,0)})
out.set_toc(toc)
out.set_metadata({'title':'Monoclinic | Appendices J-L'})
dest=d/'Monoclinic_Layout.pdf'
out.save(dest,garbage=4,deflate=True)
with fitz.open(dest) as b:
 assert b.get_toc()==toc and len(b)==6
 assert [(p.number,l['page'])for p in b for l in p.get_links()]==[(n,k) for n,area,k in links]
 for p in b:assert p.get_pixmap().width==612
 print('Six rendered pages, six bookmarks and ten links between the overview and the printed excerpts.')
