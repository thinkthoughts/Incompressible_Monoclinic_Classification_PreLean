"""Map physical PDF indices to printed folios using the PDF page-label dictionary."""
class Folios:
    def __init__(self,doc):
        self.labels=[p.get_label() or str(i+1) for i,p in enumerate(doc)]
        self.numbers={s:i for i,s in enumerate(self.labels)}
        assert len(self.numbers)==len(self.labels)
    def index(self,folio):
        return self.numbers[str(folio)]
    def label(self,physical_index):
        s=self.labels[physical_index]
        return int(s) if s.isdigit() else s
    def arabic_outline(self,doc):
        return [(level,title,self.label(i-1)) for level,title,i in doc.get_toc()
                if isinstance(self.label(i-1),int)]
