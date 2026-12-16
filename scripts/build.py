"""Compile one LaTeX article. References and contents use the same counters throughout."""
import sys,subprocess,shutil
from pathlib import Path
root=Path(__file__).resolve().parents[1]
build=root/'build'
build.mkdir(exist_ok=True)
for i in range(1 if '--once' in sys.argv else 4):
    with (build/'console.txt').open('wb') as log:
        r=subprocess.run(['pdflatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','-file-line-error','-output-directory='+str(build),'Monoclinic.tex'],cwd=root/'paper',stdout=log,stderr=subprocess.STDOUT)
    if r.returncode:
        print((build/'console.txt').read_text(errors='replace')[-990:])
        raise SystemExit(r.returncode)
    print('Pass',i+1,flush=True)
    s=(build/'Monoclinic.log').read_text(errors='replace')
    if i>=2 and 'Rerun to get' not in s:break
dest=root/'release'/'Monoclinic.pdf'
dest.parent.mkdir(exist_ok=True)
if '--once' not in sys.argv:shutil.copyfile(build/'Monoclinic.pdf',dest)

