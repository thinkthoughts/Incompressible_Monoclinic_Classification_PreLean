# Referee report: "A moving-frame proof of spherical exclusion"

**Submission:** `rlt/monoclinic-002i/Spherical-exclusion.pdf`, 2 pp. The source is `Spherical-exclusion.tex` at commit `33a481e`. Every page, equation and line reference below is to that version.

**Reviewed against:** J. A. Evans, *Universal Deformations of Incompressible Monoclinic Solids*, working manuscript of 16 December 2026. The relevant result is Theorem A.2 (p. 134), with Lemma A.1 (p. 133), Lemma 24.1 (p. 74) and Theorem 28.1 (p. 82).

## Summary

The note proves an intrinsic statement. On a surface of constant nonzero Gaussian curvature, no local orthonormal frame `u, v` makes both trace-free divergence one-forms closed. Applied to concentric spheres, this gives Evans's Theorem A.2. The method is the Cartan structure equations followed by prolongation: the commutator `[X,Y] = −AX − BY` is applied to the connection coefficients until an algebraic invariant appears.

## 1. Mathematical correctness: correct

I derived the result independently before reading the note (INDEPENDENT-DERIVATION.md, in complex form). I then checked every displayed identity in the note symbolically (`scripts/phase_b_reconcile.py`, 25 checks). Equations (1)–(5), `XF/4`, `YF/4`, `SH`, `2H − F` and the isolated-point example are all correct. The final step needs no division, and its positivity certificate `2H − F = 3(2C² + K²)` is sound for `K ≠ 0`. I found no error.

## 2. Completeness

The proof is complete for frames of class `C⁴`. It has no gaps of substance, but two steps are compressed:

- §3 concludes "Thus S = 0". This needs `H > 0`, which comes from `F = 0` together with `2H − F > 0`. The note leaves that step implicit.
- The bridge from Evans's oblique material marks to the orthonormal pair `u, v` (Evans §24, Lemma 24.1, and the constant-opening reduction) is not mentioned.

## 3. Notation and terminology

- p. 1, before (2): **"Write 2K for the Gaussian curvature."** Throughout the note, `K` is *half* the Gaussian curvature, so `K = 1/(2R²)` on a sphere of radius `R`. Two sentences earlier the same page says "the claim applies with Gaussian curvature 1/R²". A reader who sets `K = 1/R²` in (3) gets wrong equations. This is the most likely immediate objection from a careful reader.
- p. 1, (2): the curvature sign convention (`K_G = ⟨R(X,Y)Y, X⟩`) is not stated.
- p. 1: "the marked directions are tangent to concentric spheres". In Evans the marked directions are oblique (`0 < q² < 1`). The tangent orthonormal pair is the Gram frame `u = N1`, `v = (N2 − qu)/√(1−q²)`.
- p. 1: "Restrict to a patch of radius R" should name the sphere, not the patch.
- p. 2, Scope: "Review 002I checks the signed elimination above". The Lean check covers only the last two lines of §3, as a statement about real numbers. Equations (3)–(5), `XF` and `YF` for `K < 0` are verified by SymPy, not Lean.

## 4. Faithfulness to Evans's problem

The application paragraph is correct.

- The ambient divergence of a tangential trace-free tensor on concentric spheres has no normal component.
- Its tangential part is the intrinsic divergence.

The Lean theorem `appendix_A` is a faithful formalization of Theorem A.2. Its hypotheses are, if anything, weaker than Evans's (LEAN-STATEMENT-AUDIT.md §2).

## 5. Accessibility to a continuum-mechanics specialist

The note is good on this count. It uses only real frame calculus, and the check against Evans's own near-example (`2 cos θ dφ`) is a welcome anchor. Two changes would help:

- Rename `K`.
- Add one sentence of motivation saying where the extra equation comes from: prolongation, since (1) and (2) give three equations for four first derivatives.

## 6. Usefulness as a simplification: modest

- The note is chart-free and gives an explicit certificate.
- It does **not** let Evans delete Lemma A.1. That lemma is still needed for the plane Families P and Q (Appendix A §"planemark"; §29.1 "Drawing the marks").
- The manuscript therefore gains an alternative proof of a lemma that is already correct, with no reduction in length.
- The note's own Scope paragraph and `rlt/evans/README.md` describe this fairly. The draft email should match them.

## 7. The curvature extension: correct, but irrelevant to the classification

The intrinsic statement for `K_G < 0` is correct. Two independent symbolic routes confirm it: `check.py`'s Gröbner elimination, and Phase A of this audit, which also gives an analytic cross-check through Evans's polyanalytic method on the hyperbolic disc.

In Evans's problem, though, the leaves to which Theorem A.2 is applied are umbilic, and umbilic surfaces in `R³` have `K_G ≥ 0`. Under straight normals, the leaves are already restricted to planes, spheres and cylinders. **The negative case adds nothing to the classification.** The note should say so in one sentence, so the extension is not read as progress on Evans's theorem.

## 8. Originality

The technique is standard: the Cartan structure equations, frame commutators and prolongation until an algebraic constraint appears. I made no literature search for the intrinsic statement and assert no novelty.

The Scope paragraph currently ends: "Its full formalization and any question of priority remain open." That sentence invites a priority discussion. The repository README says "No claim of priority is made". The two should agree, and the README's wording is the right one.

## 9. Presentation choices that could undermine credibility

- **Header.** "DIFFERENTIAL GEOMETRY / RESEARCH NOTE … FOR DISCUSSION" suggests a publication series.
- **Footer.** "Incompressible monoclinic solids / Appendix A" could be read as a page of Evans's manuscript.
- **Missing front matter.** There is no author, no date and no statement of AI assistance in the PDF itself. The email mentions AI tools, but the attachment will travel without the email.

## Recommended textual corrections (exact)

| # | Location | Replace | With |
|---|---|---|---|
| R1 | p. 1, header band | `DIFFERENTIAL GEOMETRY / RESEARCH NOTE … 002I • FOR DISCUSSION` | `Informal note for discussion · not peer reviewed · prepared with AI assistance` |
| R2 | p. 1, below subtitle (new line) | — | `[Author name as the project owner wishes it to appear] (thinkthoughts) · [date] · Companion to J. A. Evans, Universal Deformations of Incompressible Monoclinic Solids (working manuscript, 16 Dec 2026), Theorem A.2.` |
| R3 | both pages, footer | `Incompressible monoclinic solids / Appendix A` | `Companion note to Evans, Theorem A.2` |
| R4 | p. 1, "Application to a sphere", sentence 1 | `the marked directions are tangent to concentric spheres.` | `Theorem A.2 concerns the orthonormal Gram frame u, v of the two marked directions (Evans, §24), tangent to concentric spheres.` |
| R5 | p. 1, same paragraph, sentence 2 | `Restrict to a patch of radius $R$.` | `Restrict to an open patch of one sphere, of radius $R$.` |
| R6 | p. 1, end of that paragraph | `Thus the claim applies with Gaussian curvature $1/R^2$, without …` | `Thus the claim applies with Gaussian curvature $1/R^2$ (so $K=1/(2R^2)$ below), without …` |
| R7 | p. 1, line before (2) | `Write $2K$ for the Gaussian curvature.` | `To simplify coefficients, let $K$ denote one half of the Gaussian curvature $K_G=\langle R(X,Y)Y,X\rangle$, so $K_G=2K$.` |
| R8 | p. 1, Claim, first sentence | `no smooth local orthonormal frame` | `no $C^4$ (in particular no smooth) local orthonormal frame` |
| R9 | p. 2, §3, sentence after the box | `Thus $S=0$ throughout the patch.` | `Since $F=0$, this gives $2H=3(2C^2+K^2)>0$, so $H>0$ and $SH=0$ forces $S=0$ throughout the patch.` |
| R10 | p. 2, Scope, sentence 3 | `Review 002I checks the signed elimination above and specializes …` | `Review 002I checks in Lean only the final real-algebraic step of §3 for either sign of $K$; identities (3)–(5) and the expressions for $XF$, $YF$ are checked symbolically (SymPy), and Lean checks them only for $K>0$ through 002H. It also specializes …` |
| R11 | p. 2, Scope, last sentence | `Its full formalization and any question of priority remain open.` | `Its formalization remains open. The method is standard; no claim of priority is made.` |
| R12 | p. 2, new final sentence of §3 or Scope | — | `For Evans's classification only $K>0$ arises: Theorem A.2 is applied to umbilic leaves, and umbilic surfaces in $\mathbb R^3$ have $K_G\ge0$.` |

R1–R3, R7, R10 and R12 should be made before the note is sent. The others are worthwhile but optional.

## Verdict

The mathematics is correct and complete. The Lean statement of the spherical case is faithful and non-vacuous. The note needs **minor revision for presentation**: the notation for `K`, scope statements, authorship and AI disclosure, and the relevance of the extension. It needs no revision of its argument.
