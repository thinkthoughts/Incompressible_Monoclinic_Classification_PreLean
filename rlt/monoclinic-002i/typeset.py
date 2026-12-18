"""Create the two-page note with ReportLab page furniture and LaTeX mathematics."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from reportlab.pdfgen import canvas

root = Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as tmp:
    os.chdir(tmp)
    pdf = canvas.Canvas("page.pdf", pagesize=(612,792), invariant=True)
    pdf.setStrokeColorRGB(.05,.38,.40)
    pdf.setFillColorRGB(.05,.38,.40)
    pdf.setLineWidth(1)
    pdf.line(60,742,552,742)
    pdf.setFont("Helvetica-Bold",9)
    pdf.drawString(60,752,"DIFFERENTIAL GEOMETRY     /     RESEARCH NOTE")
    pdf.drawRightString(552,752,"002I     •     FOR DISCUSSION")
    pdf.setLineWidth(.45)
    pdf.line(60,49,552,49)
    pdf.setFont("Helvetica",9)
    pdf.drawString(60,33,"Incompressible monoclinic solids     /     Appendix A")
    pdf.save()
    shutil.copyfile(root/"Spherical-exclusion.tex","note.tex")
    os.environ.update(SOURCE_DATE_EPOCH="1704067200",FORCE_SOURCE_DATE="1")
    for _ in range(2):
        subprocess.run(["pdflatex","-interaction=nonstopmode","-halt-on-error","note.tex"],
                       check=True,stdout=subprocess.DEVNULL)
    log = Path("note.log").read_text()
    if "Overfull" in log or "(2 pages," not in log:
        raise RuntimeError([line for line in log.splitlines() if "Overfull" in line or "pages," in line])
    shutil.copyfile("note.pdf",root/"Spherical-exclusion.pdf")
