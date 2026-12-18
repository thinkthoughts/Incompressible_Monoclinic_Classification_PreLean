# RLT-MONOCLINIC-002I | Review of spherical exclusion

[Two-page discussion note](Spherical-exclusion.pdf) · [LaTeX](Spherical-exclusion.tex) · [Lean](Review.lean) · [Coordinate calculation](check.py)

**Finding.** The real moving-frame proof in 002H agrees with the spherical
exclusion theorem in John A. Evans, *Universal Deformations of Incompressible
Monoclinic Solids*, [Appendix A](../../paper/appendices/A.tex#L36).
No sign, factor or regularity discrepancy was found in this comparison.
The source examined is the repository version at
20cc9542ead9fb6f8c401c1bdfaad0cff237bf57. No claim of priority is made.

## What was checked

| Issue | Result |
|---|---|
| Domain | A nonempty open patch avoiding the center. No global frame on a sphere or global pressure is needed. |
| Ordinary radius | Review.lean derives nonvanishing and differentiability of the Euclidean radius, and unit length of the outward normal. The center can be translated. |
| Marking | CompleteOn resolves the identity. The 002H matrix argument recovers orthonormality and tangency. Smoothness is C∞ on the open set. |
| Pressures | appendix_A specializes the 002H local Fréchet-pressure result for the dyads of u, v and their unnormalized sum. The constant-angle basis reduction is separate. |
| Trace-free tests | The note uses only closedness of the two intrinsic divergence forms. Subtraction and polarization give them from the three pressures. The reverse implication is unnecessary. |
| Method | Evans uses stereographic factorization. The note uses commutators. It neither invokes nor verifies the unimodular polyanalytic lemma used elsewhere in the paper. |
| Consequence | 002H plane_or_cylinder retains the straight-normal and principal-chart hypotheses. The radial exclusion itself needs neither. |

## Independent calculation and limits

002H acceptance was replayed before the review. The same assistant had
access to the earlier derivation. Independence here concerns the second
calculation, with no blind referee, separate kernel or second machine.
check.py reads no project math code. It forms the Christoffel symbols
for g = f⁻² I with f = (1 + 2K(x²+y²))/2 on f>0. The Gaussian curvature
is 2K. The frame uses arbitrary angle jets through order two. The symbolic
calculation differentiates the contravariant stress components, lowers
the free index and checks the exterior derivatives, bracket and Gauss
sign modulo cos²+sin²=1. The orientation is chosen locally to agree with
the frame. Reflection of the second mark just reverses the mixed form.

The script then solves for the four first rates and the two missing
derivatives by compatibility, treating K as constant. It checks both
contractions of the differentiated constraint. Saturating by K with
ZK=1, the constraint and first derivatives alone still admit isolated
values. Adding the two pure second derivatives gives a unit ideal.
This last elimination is an independent check on the open-patch argument.
The note uses a shorter proof. Its identity 2H−F=3(2C²+K²) handles either
sign of nonzero K. signed_elimination and signed_turns check this last
algebra in Lean. The full intrinsic theorem for general constant-curvature
surfaces is a mathematical extension in the note, **not** a Lean theorem.
No external review, novelty search or verification of the full
classification has taken place.

## VPS replay

Use Git, Elan, Python 3.10+ with venv, and Linux x86_64. Allow for a
Mathlib source build. The Lean version string is platform specific.

```bash
set -euo pipefail
git clone -b rlt-monoclinic-002i https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-002i
python3 -m venv evans-002i-env
source evans-002i-env/bin/activate
python3 -m pip install sympy==1.14.0
cd evans-002i/rlt/monoclinic-002i
elan toolchain install "$(cat lean-toolchain)"
bash accept.sh
git status --short
```

Expect seven Lean declarations, three rejected Lean mutations, 21 symbolic
checks including four negative controls and a clean tree. accept.sh checks
the manifests from 002A onward, builds Review, re-elaborates the new file
with warnings fatal and compares axioms.txt, results.json and checks.json
byte for byte. The Lean allowlist is propext, Classical.choice, Quot.sound.
To replay the predecessor's separate mutations use a checkout at the
parent commit. Its scope guard excludes later files.

Optional typesetting in a disposable copy uses ReportLab 4.4.9 and
pdfLaTeX with Latin Modern, microtype and eso-pic. Run python3 typeset.py.
The checked-in PDF is hashed. Regeneration may differ across TeX releases.
