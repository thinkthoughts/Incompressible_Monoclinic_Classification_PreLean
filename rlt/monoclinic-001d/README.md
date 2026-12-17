# RLT-MONOCLINIC-001D | Statement freeze

**PASS for correspondence** across the five targets below. The [contract](CONTRACT.md)
records hypotheses, necessity and sufficiency, exceptional cases, dependencies
and unresolved obligations. The [snapshot](freeze.json) retains the literal
TeX and the 50 proposed interfaces from the upstream declaration plan.

| Target | Source in paper/sections | Frozen requirement |
|---|---|---|
|11.2 p. 31|02a_fortyfour.tex 12–14|Universal equilibrium iff 44 fixed experiments with separate pressures|
|Section 12 p. 35|02b_classification.tex 7–37|Imported smooth local incompressible isotropic classification|
|14.1 p. 50|02b_classification.tex 260–262|Joint placement and reference layout iff universal equilibrium|
|Table 10 p. 50|02b_classification.tex 263–277 and atlas_rows.tex|13 rows including the F4 exclusion, three rigid rows and overlap rules|
|28.1 p. 82|05_frame.tex 291–303|Three frame equations, geometric consequences and local P/Q/R converse|

Pinned predecessor 0162fdfc81b9f61b2cc553702eeddc17061664b7.
Sources come from ad1b2a08ae97b99386fe137b9d7bff0e97853fe7.
The [Ericksen companion](https://github.com/thinkthoughts/Ericksen_Classification/blob/d322cf2008a82a2f6953c41ac0542be064e71009/paper/Universal_Deformations.pdf)
matches the full cited SHA-256. Manual comparison found no mismatch in
the six local placements. The external theorem remains an imported input.

[Targets.lean](Targets.lean) contains uncompiled proposition templates.
Lean was unavailable. Text checks guard selected quantifiers and conclusions,
without checking types or proving correspondence. The abstract predicates
still need concrete geometric definitions. The 001C geometric proof gaps
remain UNSUPPORTED. Proof verification and 001E are NOT_RUN.

## VPS replay

Use Linux with Git, Bash, GNU coreutils and Python 3.12. The external check
also requires network access and pdftotext from poppler-utils.

```bash
set -eu
git clone -b rlt-monoclinic-001d https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git source
cd source
bash rlt/monoclinic-001d/accept.sh --external
git status --short
```

Omit --external for offline replay after cloning. Expect PASS 001D statement
freeze and a clean tree. Acceptance checks predecessor manifests without
rerunning their mathematical programs. It rebuilds the snapshot in memory,
compares Table 6 against research/laws44.tsv, expands Table 10, checks
dependencies and rejects five deliberately altered records or signatures.
The online check pins the external PDF and locates its headings. Formula
and scope comparisons are author review. Timings in results.json are
observational. To reproduce the recorded files in a disposable checkout,
run python3 -B freeze.py --write then python3 -B record.py from this directory.
Regeneration changes timing fields and requires a new evidence manifest.
