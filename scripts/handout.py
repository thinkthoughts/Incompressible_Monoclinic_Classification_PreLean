"""Build the 44-law reading copy from the release, preserving the four printed pages."""
import csv, fitz, subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
root=Path(__file__).resolve().parents[1]
with (root/'docs/registers/current_statements.tsv').open() as f:
    it=csv.reader(f,delimiter='\t');next(it)
    pg={r[0]:int(r[4]) for r in it}
start=pg['sec:shorttest']
end=pg['part:classification-overview']-1
from folios import Folios
src=fitz.open(root/'release/Monoclinic.pdf')
folio=Folios(src)
with TemporaryDirectory() as temp:
    log=subprocess.run(['pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode','-output-directory='+temp,'reading_key.tex'],cwd=root/'research',stdout=subprocess.PIPE,check=True)
    assert b'Overfull' not in log.stdout
    book=fitz.open(Path(temp)/'reading_key.pdf')
    assert len(book)==1
    book.insert_pdf(src,from_page=folio.index(start),to_page=folio.index(end),links=False)
    toc=[[1,'Reading key',1]]
    for level,title,n in folio.arabic_outline(src):
        if start<=n<=end:toc.append([1,title,n-start+2])
    book.set_toc(toc)
    book.set_metadata({'title':'Forty-four laws for two oblique lines', 'author':'John A. Evans'})
    book.set_page_labels([dict(startpage=0,prefix='Key'),dict(startpage=1,style='D',firstpagenum=start)])
    dest=root/'research/Monoclinic_44_Laws.pdf'
    book.save(dest,garbage=4,deflate=True)
with fitz.open(dest) as b:
    assert all(b[i+1].get_pixmap().samples==src[folio.index(i+start)].get_pixmap().samples for i in range(end-start+1))
    print('Reading key and',len(b)-1,'pages matching the 72 dpi renders of the release, folios',start,'through',end)

