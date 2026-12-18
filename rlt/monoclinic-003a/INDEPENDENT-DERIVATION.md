# RLT-MONOCLINIC-003A — Phase A: Independent derivation

Auditor: Claude (Anthropic), acting as independent referee.
Base: outreach commit `aae5429` on `rlt-monoclinic-outreach`.
Audit branch: `rlt-monoclinic-003a-claude-audit`.

## 0. Exposure disclosure (read first)

The independence of this phase is partial. The scope is stated exactly.

Material read before this file was committed:

- The audit brief. It names the Lean declarations `orthogonal_marks`, `balance_rates`, `no_round`, `spherical_pressure_exclusion` and `appendix_A`. It lists review topics: the resolution of the identity, the unnormalized sum, commutator conventions, Gaussian curvature signs and a "signed-curvature elimination". The draft email in the brief states three claims. The RLT argument uses moving frames, it "suggests an extension to either sign of nonzero constant Gaussian curvature", and "signed algebra" has been checked in Lean.
- Evans's manuscript sources: `paper/appendices/A.tex` (all of it), `paper/sections/05_frame.tex` lines 1–120 and 280–330, `paper/sections/06_geometry.tex` lines 1–80, and the top-level `README.md`.
- Directory names under `rlt/` (`evans`, `monoclinic-001a` … `monoclinic-002i`), visible in a listing.

Material not opened before this commit: every file under `rlt/` other than this audit's own directory, `docs/`, `verification/`, `release/`, the companion PDF, and every Lean or symbolic implementation. The auditor's stored notes on the project were also left unread.

Consequence: the brief primed me to look for an argument covering either sign of K. The derivation in §3 below is my own, and its algebra is verified by `scripts/phase_a_checks.py`. Its conclusion is not independent of that hint.

## 1. The problem in Appendix A

**Setting** (Section 5, "Reduction of rigid equilibrium"). At the identity placement each law in the class has a stress that is a constant combination of `I`, `D(N1)`, `D(N2)` and `D(N1+N2)`. Universal equilibrium is therefore equivalent to three curl tests, `curl Div D(a) = 0` for `a ∈ {N1, N2, N1+N2}` (eq. `raw`). For a constant opening `q`, the substitution `u = N1`, `v = (N2 − q u)/s_q`, `n = u × v` turns these into
`L(U) = L(V) = L(D0) = 0`, where `U = u⊗u`, `V = v⊗v`, `D0 = u⊗v + v⊗u` and `L(T) = curl Div T`.
For a variable opening, Lemma `rigid-gram-reduction` shows that the same three frame equations still hold, with additional conditions.

**Theorem `sphereTest` (Appendix A, "Spherical normal exclusion").** Let `Ω ⊂ R³ \ {0}` be open. There is no smooth orthonormal frame `(u, v, n)` on `Ω` with `n = e_r` and `u, v` tangent to the spheres `|x| = const` for which all three divergences `Div U`, `Div V` and `Div D0` are local gradients.

Quantifiers: the frame is nonexistent for every open `Ω` and every smooth frame. "Local gradient" means closed as a one-form, since `Ω` need not be simply connected. "Smooth" is not quantified further; §5 discusses the regularity actually required.

Evans proves a stronger statement. The two trace-free tests (`U − V` and `D0`) already fail on a single spherical leaf. His proof combines `T = (u+iv)⊗(u+iv)`, a stereographic chart, the equation `∂_z̄²(W/t) = 0` with `t = 1 + z z̄`, and Lemma `poly` (unimodular polyanalytic functions are `λ p̄/p`).

**Where the theorem is used.** First, the straight-normal classification (§`offsets`) excludes umbilic nonplanar leaves. Second, Case 1.1 (§`sec:umbilics`), after `c' = 0` shows that the spheres are concentric. In both places the input is a family of concentric spheres with `n = e_r`.

## 2. Reduction to one leaf (my derivation)

Write `m = u + i v`. Then `m·m = 0`, `m·m̄ = 2`, and `T := m⊗m = (U − V) + i D0` is complex, tangential and trace-free. Also `U + V = I − n⊗n`.

*Trace test.* `Div(I − n⊗n) = −(Div n) n − ∇_n n = −(2/r) e_r = ∇(−2 log r)`. This test holds automatically, and `U` and `V` pass exactly when `Re T` does (check A1e).

*Connection.* Write `∇_X u = ω(X) v + a(X) n` and `∇_X v = −ω(X) u + b(X) n`. Since `∇_X e_r = (X − (X·e_r)e_r)/r`, it follows that `(a + i b)(X) = −⟨m, X⟩/r` and that `⟨∇_n u, n⟩ = 0` (A1d). Hence
`∇_X m = −i ω(X) m − (⟨m,X⟩/r) n`.

*Force.* `Div m = −i ω(m)` and `∇_m m = −i ω(m) m − (m·m/r) n = −i ω(m) m`. Therefore

  **`Div(m⊗m) = −2 i ρ m`, with `ρ := ω(m) = ω(u) + i ω(v)`.**  (A1a–A1c)

The force has no normal component and no `n`-derivative term. The ambient force one-form is `c φ`, where `c = −2iρ` and `φ = u♭ + i v♭`.

*Closedness.* The structure equations give `dφ = −i ω∧φ + (dr/r)∧φ`. Hence
`d(cφ) = ψ∧φ`, with `ψ := dc − i c ω + c dr/r`.
Since `φ(m) = 0`, `φ(m̄) = 2` and `φ(n) = 0`, the form `ψ∧φ` vanishes iff `ψ(n) = 0` and `ψ(m) = 0`. The second condition involves only the leaf. It reads

  **`m(ρ) = i ρ²`** on each leaf.  (L)

I verified (L) against Evans's form independently. With `W = e^{2ib}`, the conformal closedness expression satisfies `∂_z̄(W_z̄ + 2σ_z̄W) = −(i e^{2σ}/2)(m(ρ) − iρ²)` (A4c). The divergence formula `(div_g T)♭ = (DW + 2WDσ)(dx + i dy)` is also confirmed (A2a, A2b). Evans's statement that "exactness of the ambient divergence implies closedness of the intrinsic divergence one-form on every leaf" is correct. For this family it is a tautology, because the force is purely tangential and the radial lines are straight.

The radial condition `ψ(n) = 0`, that is `n(c) − i c ω(n) + c/r = 0`, is never needed.

## 3. Moving-frame exclusion on a leaf of constant curvature K ≠ 0

This section works on one leaf with induced metric of Gaussian curvature `K` (here `K = 1/r²`; only constancy is used). The derivation needs two frame identities, both checked symbolically for arbitrary rotation angle `b` on the sphere and on the hyperbolic disc (A4a, A4b):

- `[m, m̄] = i ρ m̄ + i ρ̄ m`;
- Gauss: `Im(m̄ρ) = −K − |ρ|²`.

Write `A := m̄(ρ) = s − i κ`, where `s` is real and `κ := K + |ρ|²`. Assume (L).

1. Apply the commutator to `ρ`: `m(A) = 3iρA − |ρ|²ρ`. Also `m(A) = m(s) − i m(|ρ|²) = m(s) + |ρ|²ρ − iρĀ`. Comparing the two expressions gives
   `m(s) = ρ(4is + 2K)` (A5a).
2. Apply the commutator to the real function `s`, using `m̄(s) = conj m(s)` and `m(K) = 0`. This yields the algebraic constraint
   `2s² = K² − 4K|ρ|²` (A5b).
3. Differentiate the constraint along `m` and divide by `ρ` on the dense open set `{ρ ≠ 0}`:
   `2iK² + 6Ks + 4iK|ρ|² + 8is² = 0`.
   The real part gives `Ks = 0`. The imaginary part gives `K(K + 2|ρ|²) + 4s² = 0`.
4. If `K ≠ 0` then `s = 0`, so `K = −2|ρ|²` from step 3 and `K = 4|ρ|²` from step 2. Together these force `|ρ| = 0`, a contradiction (A5c).
5. If `ρ ≡ 0` on an open subset, then `A = 0`, and Gauss gives `K = 0`, again a contradiction. The set `{ρ ≠ 0}` is therefore dense, and step 3 applies on it.

**Conclusion.** On any open piece of a surface with constant curvature `K ≠ 0`, of either sign, no unit complex tangent field `m` makes `div_g(m⊗m)` closed. In particular, Theorem `sphereTest` holds. Only the two trace-free tests are used, and only on one leaf.

**Cross-check by Evans's analytic route.** For each standard constant-curvature conformal factor (sphere `2R/(1+|z|²)`, plane, hyperbolic disc `2R/(1−|z|²)`), `σ_z̄z̄ = σ_z̄²` holds. Closedness is therefore equivalent to `∂_z̄²(e^σ W) = 0` (A3a, A3b). On the hyperbolic disc, `W = (1 − z z̄)(a + b z̄)/(2R)` is polyanalytic of degree ≤ 2. Lemma `poly` and evaluation at `w = 1/z` give the same contradiction that Evans obtains at `w = −1/z` for the sphere. On the plane no vanishing factor appears, so solutions exist (P, Q). Both routes agree.

**Controls (A6).** The plane frame Q satisfies (L) exactly, and so does a constant-angle P frame. Transplanting the Q angle function to the sphere violates (L). The equation therefore detects the curvature, and it does not reject everything.

**Near-example reproduced (A1f–A1i).** For `u = e_θ`, `v = e_φ`, the potentials `−log r ± log sin θ` and the mixed one-form `2 cos θ dφ` match Evans. The mixed one-form is not closed.

## 4. Relevance of the negative-curvature case to Evans's problem

The intrinsic statement holds for either sign. In Evans's three-dimensional problem, however, the sphere test is applied to umbilic leaves only. An umbilic surface in R³ has `K = κ² ≥ 0`, so negative constant curvature never occurs there.

There are two further reasons.

- On a non-umbilic leaf the normal part of the ambient force is `T : II`. This term is generally nonzero, so the clean leafwise reduction of §2 changes form.
- The tangential pullback equals the intrinsic divergence minus `T(∇_n n)`. It reduces to the intrinsic divergence only when the normals are straight.

Under straight normals, §`offsets` already forces each leaf to be a plane, a sphere or a cylinder. A pseudospherical leaf therefore cannot occur in Case 1. **The negative-K statement is a true fact of surface geometry. It is not a step in the monoclinic classification, and it adds no case that Evans needs.**

## 5. Assumptions, regularity and degenerate cases

- **Regularity.** The moving-frame route uses up to three derivatives of `ρ`, so it needs a `C⁴` frame. The analytic route needs only distributional closedness of a `C¹` frame, because `∂_z̄²(e^σW) = 0` is elliptic and Weyl's lemma applies. "Smooth" in Evans's statement covers both routes.
- **Division.** The only division is by `ρ`. Steps 3–5 handle it on a dense open set, together with the open zero set. A continuity argument extends the identities, as in Evans's assembly rule.
- **Chart dependence.** None in the moving-frame route. Evans's route uses one stereographic chart per patch, which is sufficient because the statement is local.
- **Local versus global potentials.** Only closedness is used. A shell `a < r < b` is not simply connected through the leaves, but the argument is pointwise-local.
- **Spherical patch size.** An arbitrary open spherical patch suffices. A full 3-D open set is more than the argument needs.
- **Constant-angle versus orthonormal marks.** For constant `q` the reduction to `(u, v)` uses constant coefficients (Section 5). For variable `q`, Lemma `rigid-gram-reduction` still yields the three frame equations. The theorem applies in both cases.
- **K constant.** Step 2 uses `m(K) = 0`. For nonconstant `K` the constraint acquires `m(K)` terms, and I make no claim in that case.

## 6. Unsuccessful approaches and open questions

- My first attempt worked directly on `log|a + b z̄| = −log(1 + |z|²)` by taking a Laplacian. It gives no contradiction, because `a + b z̄` is not holomorphic.
- I also tried complexifying `|W|² = 1` and evaluating directly at `w = −1/z`. That point lies outside the disc on which the conjugate coefficients are defined. This gap is exactly why Lemma `poly` (rationality via Vandermonde) is needed. Evans's proof handles it correctly.
- My first fully symbolic 3-D ambient check timed out. I replaced it with randomized exact-identity testing: random concrete angle functions, evaluated to 40 digits, with residuals below 1e-170.
- **Open question.** Can the first-order system (L) plus the Gauss relation be closed into a finite-type system in general, giving a jet-count proof? Steps 1–3 suggest yes: (L) is finite type with a 2-jet constraint. I did not pursue this further.

## 7. Reproduction

```
pip install --break-system-packages sympy==1.14.0
python3 -I rlt/monoclinic-003a/scripts/phase_a_checks.py
```

Expected result: 26 PASS lines, exit 0. The captured output is in `phase_a_checks.out`. Runtime is about 2–5 min on two CPU cores with Python 3.13.18. The repository pins Python 3.12. No check depends on the Python version.
