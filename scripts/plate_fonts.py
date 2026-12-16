"""Select the precise optical masters used for this edition.
Matplotlib's family name alone gives ties across TeX Live optical sizes."""
from pathlib import Path
from matplotlib import font_manager as fm
import subprocess
def pin(regular=10,bold=6):
    chosen={f'lmroman{regular}-regular.otf',f'lmroman{bold}-bold.otf'}
    manager=fm.fontManager
    for filename in sorted(chosen):
        if not any(Path(t.fname).name==filename for t in manager.ttflist):
            p=subprocess.run(['kpsewhich',filename],capture_output=True,text=True,check=True)
            manager.addfont(p.stdout.strip())
    manager.ttflist[:]=[t for t in manager.ttflist if t.name!='Latin Modern Roman' or Path(t.fname).name in chosen]
    manager._findfont_cached.cache_clear()
    for weight in ('normal','bold'):
        name=Path(fm.findfont(fm.FontProperties(family=['Latin Modern Roman'],weight=weight),fallback_to_default=False)).name
        assert name in chosen,name
