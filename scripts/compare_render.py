"""Compare artwork and the built PDF in an independent tree."""
from pathlib import Path
import fitz,sys
if not __debug__:raise RuntimeError('enable assertions')
root=Path(__file__).resolve().parents[1]
other=Path(sys.argv[1]).resolve()
assert root!=other
a={p.relative_to(root) for p in (root/'paper/figures').glob('*.pdf')}
b={p.relative_to(other) for p in (other/'paper/figures').glob('*.pdf')}
assert a==b,a^b
def compare(f):
 with fitz.open(root/f) as d,fitz.open(other/f) as e:
  assert len(d)==len(e),(f,len(d),len(e))
  for i in range(len(d)):
   x,y=d[i],e[i]
   assert x.get_text()==y.get_text(),(f,i+1,'text')
   assert x.rect==y.rect and x.get_pixmap().samples==y.get_pixmap().samples,(f,i+1,'render')
  return len(d)
for f in sorted(a):compare(f)
print(len(a),'vector files match in extracted text and 72 dpi RGB renders.')
n=compare('release/Monoclinic.pdf')
print(n,'manuscript pages match in extracted text and 72 dpi RGB renders in the independent build.')

