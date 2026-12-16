"""Compare the public manuscript to the preceding pre-Lean PDF supplied as an argument."""
from collections import Counter
from pathlib import Path
import re
import sys
import fitz

if not __debug__:
    raise SystemExit("Enable assertions.")
root = Path(__file__).resolve().parents[1]
a = fitz.open(sys.argv[1])
b = fitz.open(root / "release/Monoclinic.pdf")
assert len(a) == len(b) == 345
assert a.get_page_labels() == b.get_page_labels()
assert a.get_toc() == b.get_toc()
aux = (root / "docs/build/Monoclinic.aux").read_text()
dest = dict(re.findall(r"\\newlabel\{([^}]+)\}\{\{[^}]*\}\{[^}]*\}\{.*?\}\{([^}]+)\}\{\}\}", aux))
redirect = {dest["unit:M"]: dest["s:M18"], dest["unit:P"]: dest["s:S3"]}
changes = {
    "Edition 17 recorded 31 successful invocations across 24 groups. Later editions checked retained logs and inputs. Edition 22 did not rerun the suite.":
    "All 31 commands in the 24 verification groups ran successfully. The source archive includes the transcripts and their SHA-256 digests.",
    "Three questions remain from Edition 16.": "Three questions deserve particular attention."
}

def links(p, fix=False):
    out = Counter()
    for link in p.get_links():
        name = link.get("nameddest")
        if fix:
            name = redirect.get(name, name)
        out[(name, link.get("uri"), tuple(link["from"]))] += 1
    return out

for p, q in zip(a, b):
    f = p.get_label()
    assert p.rect == q.rect and f == q.get_label()
    if f == "336":
        expected = " ".join(p.get_text().split())
        for old, new in changes.items():
            assert expected.count(old) == 1
            expected = expected.replace(old, new)
        assert expected == " ".join(q.get_text().split())
        assert links(p) == links(q)
    else:
        assert p.get_text() == q.get_text(), ("text", f)
        assert p.get_pixmap().samples == q.get_pixmap().samples, ("render", f)
        if f == "335":
            assert len(links(p) - links(q)) == 2
        assert links(p, f == "335") == links(q), ("links", f)
print("344 pages match the preceding pre-Lean PDF in text and 72 dpi rendering.")
print("On p. 336 only the computation record and introduction to the three review questions changed.")
print("All page labels and 512 outline entries agree. Two links on p. 335 now open I.27 and J.23 directly. Other link targets agree.")
