# RLT-MONOCLINIC-003A — Phase B: Mathematical reconciliation

Independence boundary: commit `ce09029` (Phase A). This phase opened `rlt/evans/README.md`, `rlt/monoclinic-002h/Exclusion.lean`, `rlt/monoclinic-002i/{Review.lean, Spherical-exclusion.tex, Spherical-exclusion.pdf, check.py, audit.py}`, and the definitions it depends on in 002A–002E. Equation numbers (1)–(5) refer to the two-page note.

Script: `scripts/phase_b_reconcile.py` (25 checks; output in `phase_b_reconcile.out`). The script derives the note's real equations from the Phase A complex form. Its construction is independent of `check.py`, which works with coordinate jets.

## 1. Summary

The note's argument is the real form of the Phase A argument. Under the dictionary

| Note | Phase A |
|---|---|
| `A = ⟨∇_X u, v⟩`, `B = ⟨∇_Y u, v⟩` | `ρ = ω(m) = A + iB` |
| `X ± iY` | `m`, `m̄` |
| `2K` | Gaussian curvature `K_G` |
| `C = (XA+YB)/2` | `s/2`, where `s = Re m̄(ρ)` |
| (1) | `m(ρ) = iρ²` (B1) |
| (2) | Gauss relation `Im m̄ρ = −K_G − |ρ|²` (B2) |
| (4) | `m(s) = ρ(4is + 2K_G)` (B4) |
| (5) `F = 0` | `2s² = K_G² − 4K_G|ρ|²`, which equals `4F` (B3) |

every displayed identity in the note is reproduced: (3), (4), both sides of the commutator on `C`, `XF/4`, `YF/4`, `(A·YF − B·XF)/4 = SH`, `2H − F = 3(2C² + K²)`, and the isolated-point remark (B5–B10).

The endgames differ. Phase A uses real and imaginary parts after dividing by `ρ`, together with a density argument. The note avoids division altogether with the identity `SH = 0` and `2H − F > 0`. The note's endgame is cleaner than mine.

**Verdict on the mathematics: CONFIRMED.** For any surface of constant Gaussian curvature `K_G ≠ 0`, of either sign, no `C⁴` local orthonormal frame makes both trace-free divergence one-forms closed. Applied to concentric spheres with `K_G = 1/R²`, this proves Evans's Theorem `sphereTest`, and it uses only the two trace-free tests.

## 2. Item-by-item examination

| Topic | Finding |
|---|---|
| Orthonormality and tangency | Evans's theorem assumes an orthonormal frame with `n = e_r`. The Lean statement assumes only the resolution of the identity `u⊗u + v⊗v + n⊗n = I` and derives orthonormality and tangency (`orthogonal_marks`: `MᵀM = I ⇒ MMᵀ = I`). This is sound, and the assumption is weaker than Evans's. Because the hypothesis uses `n⊗n`, it is also insensitive to the sign of `n`, which matches Evans's remark that either sign is allowed. |
| Resolution of identity | Used correctly. `Div(I − n⊗n) = −(2/r)e_r` is a gradient, so the trace test carries no information (Phase A, A1e). |
| Unnormalized sum | `D(u+v) − D(u) − D(v) = S(u,v)`. Evans's frame equations use `D0 = S(u,v)` (Section 5). Lean's `triple_basis` proves the equivalence. Correct. The marks here are the *Gram* frame `(u, v)` of Section 5. The material marks are oblique, so the note should say so (finding F-07). |
| Local vs global potentials | Both the note and Lean (`LocalPressure`) use local potentials, which is the correct reading of "local gradients". Every step uses closedness only. |
| Ambient vs intrinsic divergence | The note's justification is correct: the normal derivative term vanishes because `T n = 0` and `∇_n n = 0`, and the normal component vanishes by umbilicity together with trace-freeness. This matches A1a–A1d. |
| Trace-free reductions | Correct. `Re div(m⊗m) = 2(Bu + Av)` and `Im div(m⊗m) = 2(−Au + Bv)` (B11). |
| Connection coefficients | `div u = B` and `div v = −A` are correct, as are `[X,Y] = −AX − BY` and the frame exterior derivative `dα(X,Y) = XQ − YP + AP + BQ` (re-derived; `check.py` covers this too). |
| Commutator convention | `[X,Y] = ∇_X Y − ∇_Y X`. The operator `XY − YX + AX + BY` annihilates scalars. It is applied consistently to `A`, `B` and `C` (B6, B7). |
| Gaussian curvature sign | (2) is correct when `K_G = ⟨R(X,Y)Y, X⟩` and `R(X,Y) = [∇_X,∇_Y] − ∇_[X,Y]`. The note writes the *Gaussian curvature as 2K*, so its `K` is **half** the Gaussian curvature. On the sphere `K = 1/(2R²)`. This is correct, but it is a trap for readers (F-03). The note never states the convention `K_G = ⟨R(X,Y)Y,X⟩` (F-04). |
| Regularity | The argument differentiates `C`, which contains first derivatives of `A, B` and hence second derivatives of the frame. `XC` therefore involves third derivatives, and the bracket on `C` needs the frame to be `C⁴`. "Smooth" covers this, and Lean assumes `C^∞`. Evans's analytic route needs less regularity. No error. |
| Division | The note's endgame never divides. In Lean, `zero_turn` uses `positivity` (`K > 0`). `signed_turns` uses `2C² + K² > 0`. Both are sound. |
| Degenerate cases | The argument covers `A ≡ 0`, `S ≡ 0` and isolated zeros: `SH = 0` holds pointwise, `H > 0` pointwise, so `S ≡ 0` on the patch and then `YA = K ≠ 0` gives a contradiction. The isolated-point remark (B10) correctly explains why openness is needed. |
| Arbitrary open spherical patch | Yes. The argument is local on any open piece of one sphere. |
| Coordinate charts | None are needed in the note or in Lean. The Lean statement uses Cartesian coordinates of R³. |
| Negative-curvature extension | The intrinsic statement is **mathematically correct** (B9 and Phase A §3; `check.py`'s Gröbner basis `elimination` independently gives `1 ∈ ideal` when `K ≠ 0`). It is **not used and not needed** in Evans's problem. Umbilic surfaces in R³ have `K_G ≥ 0`, and the straight-normal analysis already restricts the leaves to planes, spheres and cylinders (Phase A §4). Presenting it as an "extension" of the spherical exclusion is accurate as surface geometry. Presenting it as progress on the classification would be inaccurate (F-02). |

## 3. Does the note establish what Evans needs?

Yes, for Theorem `sphereTest` as stated. Evans uses that theorem in two places: §`offsets` (umbilic leaf) and Case 1.1 (after `c' = 0`). Both supply concentric spheres with `n = ±e_r`, which is exactly the input the note and Lean `appendix_A` handle.

There is one boundary of faithfulness. For a **variable** opening `q`, Evans's Lemma `rigid-gram-reduction` is what produces the three frame equations. Neither the note nor `appendix_A` addresses that lemma, and neither needs to, because Evans's theorem is already stated for the orthonormal frame. The note should nonetheless say that its `u, v` are the Gram frame (F-07).

## 4. Usefulness as a simplification

- **Length.** Evans's proof is about one page plus Lemma `poly`. The note's proof is about one page plus a commutator computation. The saving is modest, because Lemma `poly` stays in the manuscript for Families P and Q (Appendix A, §planemark) and so cannot be deleted.
- **What the note gains.** It is chart-free, it uses only real first-order frame calculus, and its endgame has an explicit positivity certificate (`2H − F = 3(2C² + K²)`). It is also mechanically checkable, and Lean has checked it in the spherical case.
- **What it loses.** Evans's route gives a structural explanation: the closedness equation becomes `∂_z̄²(e^σ W) = 0`, and a unimodular polyanalytic function cannot carry the conformal factor's zero locus. The moving-frame route is a jet elimination with less geometric insight.

A specialist could reasonably judge it "a correct alternative proof of a lemma, of modest expository value". That is a fair, non-promotional description.

## 5. Discrepancies found

None in the mathematics. All issues are presentation and representation issues. They are recorded in `findings.json` (F-02 to F-11, F-21) and in REFEREE-REPORT.md.
