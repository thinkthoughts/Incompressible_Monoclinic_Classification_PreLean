from pathlib import Path
import sys,fitz
from PIL import Image, ImageDraw
def sheets(fn,base,n=24,w=151):
 doc=fitz.open(fn)
 for j in range(0,len(doc),n):
  h=int(w*doc[0].rect.height/doc[0].rect.width)
  cols=6 if n>12 else min(n,4)
  im=Image.new('RGB',(cols*(w+4),((n+cols-1)//cols)*(h+16)),(223,231,230))
  d=ImageDraw.Draw(im)
  for i,p in enumerate(list(range(j,min(j+n,len(doc))))):
   pg=doc[p]
   px=pg.get_pixmap(matrix=fitz.Matrix(w/pg.rect.width,w/pg.rect.width),alpha=False)
   x=i%cols*(w+4);y=i//cols*(h+16)
   im.paste(Image.frombytes('RGB',(px.width,px.height),px.samples),(x,y))
   d.text((x+3,y+h+1),pg.get_label() or str(p+1),fill='#1c3644')
  im.save(str(base)+str(j//n)+'.jpg',quality=89)
if __name__=='__main__':sheets(*sys.argv[1:3],*[int(i) for i in sys.argv[3:]])
