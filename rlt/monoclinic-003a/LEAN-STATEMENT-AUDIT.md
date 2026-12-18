# RLT-MONOCLINIC-003A — Phase C: Lean statement and proof audit

Sources audited at pin `33a481e`, which is identical to the outreach commit `aae5429` for every file under `rlt/monoclinic-002?`:

- `rlt/monoclinic-002h/Exclusion.lean`
- `rlt/monoclinic-002i/Review.lean`
- the definitions they use in 002A (`Cartesian.lean`), 002B (`Pressure/Coordinates.lean`), 002C (`Frame.lean`) and 002E (`Rigidity.lean`).

Toolchain: Lean 4.19.0, Mathlib `c44e0c8`.

## 1. Definitions on which every statement rests

| Name | Ordinary mathematics | Remarks |
|---|---|---|
| `Point`, `Field`, `Scalar`, `Tensor` | `R³`, maps `R³ → R³`, `R³ → R`, `R³ → R^{3×3}` | Global functions. Hypotheses restrict attention to `U`. |
| `partialD j f x` | `deriv (t ↦ f(x with x_j := t))` | Mathlib `deriv` returns 0 at non-differentiable points. This is harmless wherever smoothness is assumed, and every central theorem assumes it (`SmoothF` = `ContDiffOn ℝ ∞`). |
| `divT T x` | `(Div T)_i = Σ_j ∂_j T_ij` | Row divergence, consistent with Evans's convention for symmetric T. |
| `dyad a`, `mixed a b` | `a⊗a`, `a⊗b + b⊗a` | |
| `work F x` | the covector `F(x)♭` | |
| `PressureOn V F p` | `p` is Fréchet-differentiable on `V` with `dp = F♭` | A genuine potential, not merely closedness. |
| `LocalPressure U T` | every `x ∈ U` has an open `V ∋ x` with `V ⊆ U` and a potential for `Div T` on `V` | Faithful to "local gradients". |
| `CompleteOn U u v n` | `u⊗u + v⊗v + n⊗n = I` on `U` | Orthonormality is derived from this, not assumed (see §2). |
| `distanceFrom c`, `outward c` | `|x−c|`, `(x−c)/|x−c|` | `outward c c = 0` by Lean's `0⁻¹ = 0`. This is irrelevant because `c ∉ U`. |
| `Test`, `BasisTests` | (regularity of `T` and `Div T`) and `curl Div T = 0`; the three tests for `U, V, S(u,v)` | Used internally, not in `appendix_A`'s statement. |

## 2. Central theorems

### `appendix_A` (Review.lean:67)

```
theorem appendix_A {U : Set Point} {u v : Field} {c : Point}
    (ho : IsOpen U) (hU : U.Nonempty) (hc : c ∉ U)
    (hu : SmoothF U u) (hv : SmoothF U v) (fr : CompleteOn U u v (outward c)) :
    ¬ (LocalPressure U (dyad u) ∧ LocalPressure U (dyad v) ∧ LocalPressure U (dyad (u+v)))
```

*Ordinary mathematics.* Let `U ⊂ R³` be open, nonempty and not containing `c`. Let `u, v` be `C^∞` on `U` with `u⊗u + v⊗v + e_r⊗e_r = I`, where `e_r = (x−c)/|x−c|`. Then it is impossible for `Div(u⊗u)`, `Div(v⊗v)` and `Div((u+v)⊗(u+v))` all to have local potentials on `U`.

*Hypotheses.* All five are assumed. Openness, nonemptiness and `c ∉ U` are needed for the statement to make sense. Smoothness is `C^∞`, which matches Evans's "smooth". The frame hypothesis is the resolution of the identity.

*Comparison with Evans, Theorem A.2 (p. 134).* Evans assumes a smooth orthonormal frame with `n = e_r`, with `u, v` tangent to the spheres, and asks that "all three required stress divergences are local gradients", meaning `U`, `V` and `D0`. By `triple_basis`, the dyads of `u`, `v` and `u+v` give the same three tests. The Lean hypotheses are **weaker** than Evans's on two counts. Orthonormality and tangency are *derived* (`orthogonal_marks`, Exclusion.lean:425). Either sign of the normal is covered, because only `n⊗n` appears. The conclusion is identical. **No weakening of the conclusion and no strengthening of the hypotheses was found. Verdict: VERIFIED_PASS (faithful).**

*Proof dependency.* `appendix_A` → `spherical_pressure_exclusion` → `radial_exclusion` → `no_round` → `system_impossible`. Along the way, `pressure_dyad_test` turns local potentials into curl tests, `triple_basis` passes to `BasisTests`, and the principal frame has `k = −1/ρ`. No circularity: none of these lemmas assumes a form of the conclusion.

*Axioms.* `[propext, Classical.choice, Quot.sound]`. I reproduced this in my own `#print axioms` run.

### `spherical_pressure_exclusion` (Exclusion.lean:580)

The same conclusion, stated with a general signed radius `ρ` satisfying `ρ n = x − c`, `ρ ≠ 0`, `|n| = 1`, together with differentiability of `n` and `ρ`. `appendix_A` discharges these hypotheses for `n = outward c`. VERIFIED_PASS.

### `no_round` (Exclusion.lean:396)

*Statement.* Given `Round U u v n k`:

- straight normals (`Straight`: open `U`, resolution of the identity, all three `BasisTests`, `n` differentiable and unit, `∇_n n = 0`, `div n` differentiable);
- `u, v` of class `C^∞`;
- `k` differentiable and nonzero;
- an umbilic principal frame with both principal curvatures equal to `k`;
- orthogonality relations;

and any point `x ∈ U`, the conclusion is `False`.

*Ordinary mathematics.* No straight-normal foliation with umbilic leaves of nonzero curvature carries a frame that passes the three tests. All hypotheses are assumed, and `radial_exclusion` derives them for concentric spheres. The proof builds `System U u v A B C (k²/2)` with `A = turn u v u` and `B = turn u v v`, which matches the note's `A, B`. **The Lean `K` is `k²/2`, half the Gaussian curvature, the same convention as the note.**

### `balance_rates` (Exclusion.lean:345)

`rate u A − rate v B = −2AB` and `rate u B + rate v A = A² − B²` at every `x ∈ U` under `Round`. These are exactly the note's equation (1). They are derived from closedness of `Div(u⊗u)` and `Div(S(u,v))` through `forces` and `projected_closed`. The proof uses only two of the three tests (`tests.1.2` and `tests.2.2.2`), which agrees with the Phase A observation that the trace test is automatic. VERIFIED_PASS.

### `intrinsic` (Exclusion.lean:291)

`rate u B − rate v A = −A² − B² − k²`. This is the note's equation (2) with Gaussian curvature `k²` (that is, `2K = k²`). It is derived from the commutation of second derivatives in `R³`.

### `orthogonal_marks` (Exclusion.lean:425)

From `CompleteOn` at `x`, it follows that `u, v` are unit vectors, `u·v = 0`, `n·u = 0` and `n·v = 0`. The proof is `MᵀM = I ⇒ MMᵀ = I` for the 3×3 matrix with rows `u, v, n`. Note that `n` being a unit vector also follows; it is not assumed. VERIFIED_PASS.

### `System`, `third_rates`, `invariant_eq`, `zero_turn`, `system_impossible` (Exclusion.lean:53–145)

`System` packages the note's equations (3) together with `[X,Y] = −AX − BY`. **It contains the field `pos : ∀ x ∈ U, 0 < K x` (line 61).**

- `third_rates` and `invariant_eq` derive the note's (4) and (5). Neither uses `pos`.
- `zero_turn` uses `positivity`, and therefore needs `K > 0`.

Consequently the **differential** part of the signed-curvature argument is formalized only for `K > 0`. See below.

### Signed-curvature results (Review.lean:8–33)

- `signed_elimination`: for reals `S, C, K` with `K ≠ 0`, `2C² + 2KS − K² = 0` and `S(4C² + K(S+K)) = 0` together imply `S = 0`.
- `signed_turns`: the same with `S = A² + B²` and the two contracted identities, concluding `A = B = 0`.
- `isolated_values`: the pointwise equations admit a solution with `K = 2 ≠ 0`. This shows that the openness argument is necessary. It is a good non-vacuity witness.

*What these verify.* They verify the **final real-algebraic step** of the note's §3, and nothing more. They are about real numbers. They are not linked to any vector field, to `System`, or to a surface. The differential identities (3)–(5), `XF` and `YF` for `K < 0` are checked by SymPy in `check.py` (jet algebra, including a Gröbner `elimination` check) and by Phase B of this audit. **No Lean theorem states the signed-curvature claim of the note's page 1.**

Calling this "signed algebra verified in Lean" is literally true. In the outreach email, however, a reader can take it to mean more (F-05).

*Effort to close the gap.* Small, if wanted. Replace `pos` by `nz : K x ≠ 0` in a copy of `System` and finish with `signed_turns`. `third_rates` and `invariant_eq` do not use `pos`. Even then the result would concern abstract fields in `R³`. Linking it to an actual surface of negative curvature would need further work. As Phase A §4 explains, this has no bearing on Evans's classification.

## 3. Trust-boundary scan

- No `sorry`, `admit`, `axiom`, `unsafe`, `native_decide`, `implemented_by`, `extern`, `opaque` or custom `macro`/`elab`/`syntax` appears in any `rlt/monoclinic-002?` Lean source. The only `set_option` is `maxHeartbeats 600000` in `002b/Pressure/Poincare.lean:32`, which is benign.
- Each stage's `audit.py` re-elaborates its library from source with `-DwarningAsError=true` and compares the `#print axioms` output byte-for-byte with the stored `axioms.txt`.
- The **trusted base** is the Lean 4.19.0 kernel and the Mathlib `c44e0c8` oleans. In my replay those oleans were **downloaded** from the Mathlib cache (`lake exe cache get`), not compiled from source. This is the standard Mathlib trust assumption. It is stated here because the brief asks for trust-boundary concerns.

## 4. Vacuity analysis and new controls

The brief asks whether the surrounding assumptions could make `appendix_A` vacuously true. I wrote `lean/AuditTests.lean` and ran it with `scripts/lean_controls.sh` against the replayed 002I build. Each control is a new Lean proof.

| Id | Statement proved in Lean | What it shows |
|---|---|---|
| T1 `const_pressure` | `LocalPressure univ (dyad (fun _ => a))` for every constant `a` | `LocalPressure` is satisfiable, not an empty predicate. |
| T2 `plane_counterexample` | On `univ`, `ex, ey` are smooth with `CompleteOn univ ex ey ez`, and all three local pressures hold | Every hypothesis shape except the spherical normal is consistent with the negation of the conclusion. |
| T2′ `constant_normal_analogue_false` | The analogue of `appendix_A` with `outward c` replaced by a constant normal is **false** | The theorem's content depends on the spherical geometry. |
| T3 `appendix_A_nonvacuous` | On the open half-space `{x₀ > 0}` (nonempty, `0 ∉`), the explicit fields `u = (−x₁, x₀, 0)/√(x₀²+x₁²)` and `v = n × u` are `C^∞` and satisfy `CompleteOn … (outward 0)` | The hypotheses of `appendix_A` are jointly satisfiable, so the theorem is **not vacuous**. |
| T3′ `appendix_A_instance` | `appendix_A` applied to that frame | The theorem fires on a concrete frame. |

All five depend only on `[propext, Classical.choice, Quot.sound]`.

**Hypothesis mutations of `appendix_A`.** Each mutated copy of `Review.lean` must fail to elaborate.

| Mutation | Result | Is the mutated statement mathematically false? |
|---|---|---|
| `constantNormal`: `outward c` → constant `axis 2` | rejected ("application type mismatch") | Yes, proved false by T2′. |
| `dropSumTest`: `(u+v)` test → second copy of `v` test | rejected ("type mismatch") | Yes. The standard frame `e_θ, e_φ` passes both projector tests (Phase A, A1f and A1g). |
| `dropSecondMark`: `v` test → second copy of `(u+v)` test | rejected ("type mismatch") | Not established. Recorded as a proof-dependency check only. |
| `signedPositive`: sign flip in `signed_elimination` | rejected ("ring failed") | Yes, there are real counterexamples. |

**Interpretation.** A "type mismatch" rejection shows only that the existing proof uses the hypothesis. It is the mathematical falsity of the mutated statement (T2′, A1f and A1g) that shows the hypothesis is *necessary*. Both kinds of evidence are now recorded. The 27 stored mutations are all perturbations of constants or terms in *statements*, rejected by `ring`/`linarith` failure. They are meaningful: each mutated identity is false. None of them tests whether `appendix_A`'s hypotheses are needed, and the controls above fill that gap.

## 5. What Lean verifies, and what remains informal

| Claim | Status |
|---|---|
| Evans Theorem A.2 (spherical normal exclusion, `C^∞`) | **Lean-verified** (`appendix_A`), faithful, non-vacuous |
| Equations (1), (2), (4), (5) and the contradiction for `K > 0` in the ambient frame setting | Lean-verified (`balance_rates`, `intrinsic`, `third_rates`, `invariant_eq`, `zero_turn`) |
| Final algebraic step for `K ≠ 0` | Lean-verified (`signed_elimination`, `signed_turns`) |
| Differential identities for `K < 0`, intrinsic surface claim | **Informal mathematics** plus SymPy (`check.py`) and this audit's Phase A and B scripts. Not Lean. |
| Reduction from oblique marks to the Gram frame (Evans §24, Lemma 24.1) | Constant opening: Lean `frame_change` (002C). Variable opening: not formalized. |
| Evans's classification (Theorem 28.1, Cases 1.1–2.2, Part V) | **Not formalized.** 002E–002H cover conditional straight-normal pieces only (`plane_or_cylinder` assumes straight normals and a principal chart). |
