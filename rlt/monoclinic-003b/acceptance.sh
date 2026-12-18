#!/usr/bin/env bash
# RLT-MONOCLINIC-003B release acceptance (editorial release; no Lean rebuild).
# Usage: bash rlt/monoclinic-003b/acceptance.sh [--links] [--full] [--out DIR]
#   --links  also fetch every https link in README.md and the note (needs network)
#   --full   also rerun rlt/monoclinic-002i/check.py and the 003A Phase A checks (minutes)
#   --out    directory for release-results.json and logs (default: a new temp dir)
# Requires: git (full history back to 33a481e), python3 with sympy==1.14.0,
#           pdflatex (TeX Live), pdfinfo and pdftotext (poppler-utils).
set -euo pipefail
cd "$(dirname "$0")/../.."
links=0; full=0; out=""
while [ $# -gt 0 ]; do
  case "$1" in
    --links) links=1 ;;
    --full) full=1 ;;
    --out) out=$2; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac; shift
done
out=${out:-$(mktemp -d)}; mkdir -p "$out"
export LINKS=$links FULL=$full OUT=$(cd "$out" && pwd)
python3 -I - <<'PY'
import hashlib, json, os, pathlib, re, subprocess, sys, urllib.request
R = pathlib.Path.cwd()
REL = R/"rlt/monoclinic-003b"
PIN = "33a481ee7f978968c83fe0db9c82b553905501b8"
OUTREACH = "aae5429eddcac46e3bde3b7274f90624128da0ed"
AUDIT = "1d5377b552f36055fa37549024dd66cbb2dcacfb"
OUT = pathlib.Path(os.environ["OUT"])
results = []

def sh(*a, **k):
    return subprocess.run(a, cwd=k.pop("cwd", R), capture_output=True, text=True, **k)

def rec(cid, claim, ok, evidence, blocking=True):
    status = "VERIFIED_PASS" if ok else "VERIFIED_FAIL"
    results.append(dict(id=cid, claim=claim, status=status, blocking=blocking, evidence=evidence))
    print(f"{status:14} {cid} {claim}" + ("" if ok else f"  [{evidence}]"), flush=True)

def notrun(cid, claim, why):
    results.append(dict(id=cid, claim=claim, status="NOT_RUN", blocking=False, evidence=why))
    print(f"{'NOT_RUN':14} {cid} {claim} ({why})", flush=True)

head = sh("git", "rev-parse", "HEAD").stdout.strip()
# R01-R05: history and preservation
rec("R01", "003A audit commit 1d5377b is an ancestor of HEAD",
    sh("git", "merge-base", "--is-ancestor", AUDIT, "HEAD").returncode == 0, f"HEAD={head}")
changed = sh("git", "diff", "--name-only", AUDIT, "HEAD").stdout.split()
changed += [l[3:] for l in sh("git", "status", "--porcelain", "--untracked-files=all").stdout.splitlines()]
bad = sorted({f for f in changed if not f.startswith("rlt/monoclinic-003b/")})
rec("R02", "only rlt/monoclinic-003b/ changed since the 003A audit (commits and working tree)", not bad, bad or f"{len(changed)} files")
rec("R03", "003A audit directory unchanged (working tree vs 1d5377b)",
    sh("git", "diff", "--quiet", AUDIT, "--", "rlt/monoclinic-003a").returncode == 0, AUDIT)
rec("R04", "upstream manuscript, 001*/002*/evans material unchanged since the outreach commit",
    sh("git", "diff", "--quiet", OUTREACH, "--", ".", ":(exclude)rlt/monoclinic-003a",
       ":(exclude)rlt/monoclinic-003b").returncode == 0, OUTREACH)
rec("R05", "Lean, symbolic and note sources of 002A-002I byte-identical to frozen baseline 33a481e",
    sh("git", "diff", "--quiet", PIN, "--", *[f"rlt/monoclinic-002{s}" for s in "abcdefghi"]).returncode == 0, PIN)
# R06: manifests
man = [("SHA256SUMS", R)] + [(f"rlt/monoclinic-002{s}/EVIDENCE_SHA256SUMS", R/f"rlt/monoclinic-002{s}") for s in "abcdefghi"] \
      + [("rlt/monoclinic-003a/SHA256SUMS", R/"rlt/monoclinic-003a"), ("rlt/monoclinic-003b/SHA256SUMS", REL)]
fails = [m for m, d in man if sh("sha256sum", "--quiet", "-c", pathlib.Path(m).name, cwd=d).returncode]
rec("R06", f"{len(man)} evidence manifests valid (top-level, 002A-I, 003A, 003B)", not fails, fails or "all OK")
# R07-R08: PDF build
b = sh("bash", str(REL/"build.sh"), str(OUT/"rebuilt.pdf"))
rec("R07", "note compiles: exactly 2 pages, no overfull boxes", b.returncode == 0, (b.stdout+b.stderr).strip()[-300:])
digest = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
committed = REL/"Spherical-Exclusion-Theorem-A2.pdf"
if b.returncode == 0:
    same = digest(OUT/"rebuilt.pdf") == digest(committed)
    rec("R08", "rebuilt PDF byte-identical to committed PDF (TeX Live version dependent)", same,
        sh("pdflatex", "--version").stdout.splitlines()[0], blocking=False)
# R09-R10: committed PDF
info = sh("pdfinfo", str(committed)).stdout
rec("R09", "committed PDF has 2 letter-size pages",
    re.search(r"Pages:\s+2\b", info) is not None and "612 x 792" in info, " ".join(info.split())[:160])
txt = " ".join(sh("pdftotext", "-layout", str(committed), "-").stdout.split())
need = ["Theorem A.2", "Lemma A.1", "not peer reviewed", "prepared with AI assistance", "K G = 2K",
        "K = 1/(2R 2 )", "umbilic", "appendix_A", "signed_elimination", "Symbolic (SymPy)",
        "complete on paper", "no claim of priority", "ad1b2a0", "johndtuesday/Incompressible_Monoclinic_Classification_PreLean", "1 / 2", "2 / 2"]
norm = txt.replace("\u2009", " ")
miss = [n for n in need if n.replace(" ", "") not in norm.replace(" ", "")]
rec("R10", "PDF text carries the required statements (theorem, lemma, normalization, scope, disclosure, reference)",
    not miss, miss or f"{len(need)} phrases found")
# R11-R12: mathematics retained, notation
old = (R/"rlt/monoclinic-002i/Spherical-exclusion.tex").read_text()
new = (REL/"Spherical-Exclusion-Theorem-A2.tex").read_text()
blocks = re.findall(r"\\\[(.*?)\\\]", old, re.S) + re.findall(r"\\begin\{equation\}(.*?)\\end\{equation\}", old, re.S)
inline = [r"$2A(XA)-YC+B(YA)+A(YB)+A(XA)+B(YA)=0$", r"$A=B=0$, $C=\sqrt{2}$, $K=2$",
          r"$XQ-YP+AP+BQ$", r"$2(Bu+Av)$ and $2(-Au+Bv)$", r"$H=4C^2+K(S+K)$", r"$C=(XA+YB)/2$ and $S=A^2+B^2$"]
lost = [x.strip()[:50] for x in blocks + inline if x not in new]
rec("R11", f"all {len(blocks)} displayed formulas and key inline formulas of the 002I note retained verbatim",
    not lost and len(blocks) >= 9, lost or "retained")
notation = ["Write $2K$ for the Gaussian curvature" not in new, "$K_G=2K$" in new,
            "K=1/(2R^2)" in new, "RESEARCH NOTE" not in new, "priority remain open" not in new]
rec("R12", "curvature normalization stated once and the superseded wording removed", all(notation), notation)
# R13: provenance of published totals
lean = neg = 0; allpass = True
for s in "abcdefghi":
    recs = json.loads(sh("git", "show", f"{PIN}:rlt/monoclinic-002{s}/results.json").stdout)["records"]
    lean += sum(r["kind"] == "Lean" for r in recs); neg += sum(r["kind"] == "negative" for r in recs)
    allpass &= all(r["status"] == "PASS" for r in recs)
ck = json.loads(sh("git", "show", f"{PIN}:rlt/monoclinic-002i/checks.json").stdout)["records"]
nmut = sum(r["kind"] == "mutation" for r in ck)
readme = (REL/"README.md").read_text()
ok = (lean, neg, len(ck), nmut) == (190, 27, 21, 4) and allpass and all(r["status"] == "PASS" for r in ck) \
     and all(s in readme for s in ["190 Lean declarations", "27 rejected proof mutations", "21 exact symbolic checks"])
log = sh("git", "show", f"{AUDIT}:rlt/monoclinic-003a/replay_all.log").stdout
ok &= "PASS acceptance stages abcdefghi at " + PIN in log
rec("R13", "published totals 190 / 27 / 21 (4 mutations) match pinned evidence and the 003A replay log", ok,
    dict(lean=lean, negative=neg, symbolic=len(ck), symbolic_mutations=nmut))
# R14: pinned line anchors point at the named declarations
anchors = re.findall(r"\[`?([A-Za-z_]+)`?\]\(https://github\.com/[^)]*/blob/([0-9a-f]{40})/([^)#]+)#L(\d+)\)", readme)
anchors += [(n, PIN, p, l) for p, l, n in re.findall(
    r"\\href\{\\repo/blob/\\pin/([^}#]+)\\#L(\d+)\}\{\\texttt\{([A-Za-z\\_]+)\}\}", new)]
badA = []
for name, rev, path, line in anchors:
    name = name.replace("\\_", "_")
    src = sh("git", "show", f"{rev}:{path}").stdout.splitlines()
    if int(line) > len(src) or not re.search(rf"\b(theorem|def|structure|lemma)\s+{re.escape(name)}\b", src[int(line)-1]):
        badA.append(f"{name}@{path}#L{line}")
rec("R14", f"{len(anchors)} pinned line anchors point at the named declarations", not badA and len(anchors) >= 12,
    badA or "all match")
# R15: file links to pinned commits exist in the repository
paths = re.findall(r"https://github\.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/(?:blob|tree)/([0-9a-f]{40})/([^)#\s]+)", readme)
ups = re.findall(r"https://github\.com/johndtuesday/Incompressible_Monoclinic_Classification_PreLean/tree/([0-9a-f]{40})", readme)
paths += [(u, "paper/appendices/A.tex") for u in ups]
paths += [(PIN, p) for p in re.findall(r"\\repo/blob/\\pin/([^}#\\]+)", new)]
miss = [f"{r[:7]}:{p}" for r, p in paths if sh("git", "cat-file", "-e", f"{r}:{p}").returncode]
rels = [p for p in re.findall(r"\]\(([A-Za-z0-9_.-]+\.(?:pdf|tex|md|sh))\)", readme) if not (REL/p).exists()]
rec("R15", f"{len(paths)} pinned file links and all relative links resolve in the repository", not miss and not rels,
    miss + rels or "all present")
rec("R22", "manuscript (paper/, release/) at the pinned commit identical to Evans's upstream commit ad1b2a0",
    sh("git", "diff", "--quiet", "ad1b2a08ae97b99386fe137b9d7bff0e97853fe7", PIN, "--", "paper", "release").returncode == 0,
    "cited in README and note reference [1]")
rec("R16", "complete 003A audit accessible at its commit",
    all(sh("git", "cat-file", "-e", f"{AUDIT}:rlt/monoclinic-003a/{f}").returncode == 0 for f in
        ["INDEPENDENT-DERIVATION.md", "MATHEMATICAL-RECONCILIATION.md", "LEAN-STATEMENT-AUDIT.md",
         "REPRODUCIBILITY.md", "REFEREE-REPORT.md", "OUTREACH-RECOMMENDATION.md", "findings.json", "SHA256SUMS"]), AUDIT)
# R17: symbolic reconfirmation (fast)
p = sh(sys.executable, "-I", "rlt/monoclinic-003a/scripts/phase_b_reconcile.py")
rec("R17", "note identities reconfirmed symbolically (003A phase_b_reconcile.py)",
    p.returncode == 0 and "25 Phase B reconciliation checks passed" in p.stdout, p.stdout.strip().splitlines()[-1:] )
if os.environ["FULL"] == "1":
    p = sh(sys.executable, "-I", "check.py", cwd=R/"rlt/monoclinic-002i")
    clean = sh("git", "diff", "--quiet", "--", "rlt/monoclinic-002i").returncode == 0
    rec("R18", "002I check.py reruns: 21 checks, checks.json unchanged", p.returncode == 0 and clean, p.stdout.strip()[-120:])
    p = sh(sys.executable, "-I", "rlt/monoclinic-003a/scripts/phase_a_checks.py")
    rec("R19", "003A independent Phase A checks rerun", p.returncode == 0 and "26 Phase A checks passed" in p.stdout,
        p.stdout.strip().splitlines()[-1:])
else:
    notrun("R18", "002I check.py rerun", "use --full")
    notrun("R19", "003A Phase A rerun", "use --full")
# R20: online links
urls = sorted(set(re.findall(r"https://[^\s)>\]`}]+", readme) +
                  [u.replace(r"\repo", "https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean")
                    .replace(r"\pin", PIN).replace(r"\#", "#")
                   for u in re.findall(r"\\href\{([^}]+)\}", new) + re.findall(r"\\url\{([^}]+)\}", new)]))
if os.environ["LINKS"] == "1":
    badU = []; gitok = []
    for u in urls:
        try:
            req = urllib.request.Request(u.split("#")[0], method="GET", headers={"User-Agent": "rlt-003b-acceptance"})
            code = urllib.request.urlopen(req, timeout=30).status
        except Exception as e:
            code = getattr(e, "code", str(e))
        if code != 200:
            # Fallback for GitHub repository/tree links when HTTP is refused (for example by an egress proxy):
            # confirm the repository and the pinned commit over the git protocol instead.
            m = re.match(r"https://github\.com/([^/]+/[^/#]+)(?:/tree/([0-9a-f]{40}))?$", u.split("#")[0])
            if m:
                import tempfile
                with tempfile.TemporaryDirectory() as t:
                    sh("git", "init", "-q", t)
                    ok = sh("git", "-C", t, "fetch", "-q", "--depth=1", f"https://github.com/{m[1]}",
                            m[2] or "HEAD").returncode == 0
                if ok:
                    gitok.append(f"HTTP {code}; confirmed by git fetch: {u}"); continue
            badU.append(f"{code} {u}")
    rec("R20", f"{len(urls)} distinct https links resolve (HTTP 200, or git-protocol fallback for GitHub repo links)",
        not badU, badU or (gitok or "all HTTP 200"))
else:
    notrun("R20", f"{len(urls)} https links fetched online", "use --links")
notrun("R21", "Lean rebuild of 002A-002I", "editorial release; reuses 003A replay evidence (R13); run rlt/evans/replay.sh --all")
blocking_fail = [r["id"] for r in results if r["blocking"] and r["status"] == "VERIFIED_FAIL"]
doc = dict(release="RLT-MONOCLINIC-003B", head=head, frozen_baseline=PIN, outreach_commit=OUTREACH, audit_commit=AUDIT,
           pdf_sha256=digest(committed), tools=dict(python=sys.version.split()[0],
           sympy=__import__("sympy").__version__, pdflatex=sh("pdflatex", "--version").stdout.splitlines()[0]),
           vocabulary=["VERIFIED_PASS", "VERIFIED_FAIL", "NOT_RUN"],
           overall="VERIFIED_PASS" if not blocking_fail else "VERIFIED_FAIL", blocking_failures=blocking_fail,
           checks=results)
(OUT/"release-results.json").write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
print(f"\nOVERALL {doc['overall']}  ({sum(r['status']=='VERIFIED_PASS' for r in results)} pass, "
      f"{len(blocking_fail)} blocking failures)\nresults: {OUT/'release-results.json'}")
sys.exit(1 if blocking_fail else 0)
PY
