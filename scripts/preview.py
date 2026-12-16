"""Render Figure 25 for the repository front page from the manuscript artwork."""
from pathlib import Path
import fitz

root = Path(__file__).resolve().parents[1]
dest = root / "docs/images/family-5.png"
dest.parent.mkdir(parents=True, exist_ok=True)
with fitz.open(root / "paper/figures/atlas_F5.pdf") as fig:
    assert len(fig) == 1
    page = fig[0]
    scale = 1600 / page.rect.width
    page.get_pixmap(matrix=fitz.Matrix(scale, scale), alpha=False).save(dest)
print(dest.relative_to(root))
