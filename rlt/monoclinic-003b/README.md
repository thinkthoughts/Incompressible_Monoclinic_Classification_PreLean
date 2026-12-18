# Theorem A.2 of Evans: a Lean 4 statement and a moving-frame proof

This page accompanies J. A. Evans, *Universal Deformations of Incompressible Monoclinic Solids* (working manuscript, [upstream commit `ad1b2a0`](https://github.com/johndtuesday/Incompressible_Monoclinic_Classification_PreLean/tree/ad1b2a08ae97b99386fe137b9d7bff0e97853fe7) of 16 December 2026; the manuscript files are identical at the pinned commit `33a481e` used below, where the [compiled manuscript](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/release/Monoclinic.pdf) is also available). It concerns one result of that manuscript: **Theorem A.2, the spherical normal exclusion** (Appendix A, p. 134; [LaTeX source at the pinned commit](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/paper/appendices/A.tex)).

It offers two things:

1. **A Lean 4 formalization of Theorem A.2.** The theorem is checked against Mathlib using only the standard axioms.
2. **An alternative local proof of Theorem A.2 by moving frames.** It is set out in a two-page note: **[Spherical-Exclusion-Theorem-A2.pdf](Spherical-Exclusion-Theorem-A2.pdf)** ([LaTeX source](Spherical-Exclusion-Theorem-A2.tex)).

The work was prepared with AI assistance. An independent audit, carried out by an AI model (Claude, Anthropic), re-derived the argument and replayed the evidence. That audit is not human peer review. Nothing here is endorsed by Professor Evans.

## The result

Theorem A.2 says that no smooth orthonormal frame `(u, v, n)` on an open set `Ω ⊂ R³ \ {0}`, with `n = e_r` and `u, v` tangent to the spheres, can make all three stress divergences `div(u⊗u)`, `div(v⊗v)` and `div(u⊗v + v⊗u)` local gradients.

Evans proves it with a stereographic chart and Lemma A.1, which concerns unimodular polyanalytic functions. The note proves the following intrinsic statement instead.

> On a surface of constant Gaussian curvature `K_G ≠ 0`, no `C⁴` local orthonormal frame makes both trace-free divergence one-forms `(div(u⊗u − v⊗v))♭` and `(div(u⊗v + v⊗u))♭` closed.

On concentric spheres the ambient divergences of these tangential trace-free tensors reduce to intrinsic ones. Theorem A.2 then follows with `K_G = 1/R²`, using two tests on a single leaf.

The proof applies the Cartan structure equations: it commutes frame derivatives until an algebraic constraint appears, then concludes from a positivity identity. The method is standard, and no claim of priority is made.

Lemma A.1 is still needed in the manuscript for the plane families P and Q. The note therefore gives an alternative proof of Theorem A.2. It does not shorten Appendix A.

**Curvature normalization.** The note writes `K = K_G / 2`, so `K = 1/(2R²)` on a sphere of radius `R`.

**Sign of curvature.** The argument does not use the sign of `K`. Only `K_G > 0` matters for the classification, because Theorem A.2 is applied to umbilic leaves, and umbilic surfaces in `R³` have `K_G ≥ 0`.

## What is verified, and how

| Status | Result | Where |
|---|---|---|
| **Lean 4, formally verified** | Theorem A.2 for `C^∞` fields. The hypotheses are: a nonempty open `U` not containing `c`, and `u⊗u + v⊗v + e_r⊗e_r = I` with `e_r = (x−c)/|x−c|`. Orthonormality and tangency are derived, not assumed. The conclusion is that the three dyads of `u`, `v` and `u+v` cannot all have local pressure potentials. | [`appendix_A`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002i/Review.lean#L67) |
| Lean 4, formally verified | Supporting steps: [`spherical_pressure_exclusion`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002h/Exclusion.lean#L580), [`no_round`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002h/Exclusion.lean#L396), [`balance_rates`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002h/Exclusion.lean#L345) (eq. 1), [`intrinsic`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002h/Exclusion.lean#L291) (eq. 2), [`orthogonal_marks`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002h/Exclusion.lean#L425). Equations (1)–(5) and the contradiction are formalized in the ambient setting for `K > 0` ([`System`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002h/Exclusion.lean#L53) requires `0 < K`). | `Exclusion.lean` |
| Lean 4, formally verified | For either sign of `K`, **only the final real-algebraic step** of the note's §3 is formalized. | [`signed_elimination`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002i/Review.lean#L8), [`signed_turns`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002i/Review.lean#L17), [`isolated_values`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002i/Review.lean#L26) |
| **Symbolically checked** (SymPy 1.14.0) | The note's identities (3)–(5), `XF/4` and `YF/4`, `SH` and `2H − F` for symbolic `K` of either sign. There is also a Gröbner-basis check that `1` lies in the ideal when `K ≠ 0`. | [`check.py`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002i/check.py) (21 checks, including 4 mutations) and the audit's [`phase_b_reconcile.py`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/1d5377b552f36055fa37549024dd66cbb2dcacfb/rlt/monoclinic-003a/scripts/phase_b_reconcile.py) (25 checks) |
| **Informal mathematics** | The intrinsic statement for `K_G < 0`. The argument is complete on paper, but its Lean formalization has not been done. | the note, §§1–3 |
| Not formalized | Evans's classification (Theorem 28.1), Lemma 24.1 for variable opening, and Lemma A.1 | — |

The audit also proved, in Lean, three control results:

- The hypotheses of `appendix_A` are jointly satisfiable, by an explicit smooth tangent frame on a half-space. So the theorem is not vacuous.
- The analogous statement with a constant normal is false.
- Altering the theorem's hypotheses breaks the proof.

These are in [`AuditTests.lean`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/1d5377b552f36055fa37549024dd66cbb2dcacfb/rlt/monoclinic-003a/lean/AuditTests.lean).

## Independent audit

The audit ([`rlt/monoclinic-003a`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/tree/1d5377b552f36055fa37549024dd66cbb2dcacfb/rlt/monoclinic-003a), commit `1d5377b`) did six things:

- derived the result in complex form before reading the existing solution, with partial exposure disclosed;
- reconciled every identity in the note;
- audited the Lean statements;
- replayed all evidence in a second environment;
- reviewed the note as a referee;
- assessed this outreach.

It found no mathematical error. Its presentation findings are resolved in this release, as recorded in [CORRECTIONS.md](CORRECTIONS.md).

## Evidence totals and provenance

| Total | Recorded in | Re-run |
|---|---|---|
| 190 Lean declarations, all with standard axioms | `rlt/monoclinic-002?/results.json` at [`33a481e`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/tree/33a481ee7f978968c83fe0db9c82b553905501b8) | 003A replay of all nine stages ([log](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/1d5377b552f36055fa37549024dd66cbb2dcacfb/rlt/monoclinic-003a/replay_all.log)) |
| 27 rejected proof mutations (3 per stage) | same `results.json` files | same replay |
| 21 exact symbolic checks, including 4 mutations | [`checks.json`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002i/checks.json) | same replay |

The 003A replay ran in a cloud container, using a Mathlib binary cache. A replay on a separate, independently controlled machine is pending; instructions are in [VPS-REPLAY.md](VPS-REPLAY.md).

## Reproducing

Release checks are editorial. They need no Lean build:

```bash
bash rlt/monoclinic-003b/acceptance.sh            # manifests, sources unchanged, PDF build, totals
bash rlt/monoclinic-003b/acceptance.sh --links    # also checks every link online
```

These require Git, Python 3.10+ with `sympy==1.14.0`, TeX Live (`pdflatex`), and `pdfinfo`/`pdftotext` from poppler-utils.

The full Lean replay is described in [VPS-REPLAY.md](VPS-REPLAY.md) and in the [earlier review page](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/aae5429eddcac46e3bde3b7274f90624128da0ed/rlt/evans/README.md).

## Files

| File | Content |
|---|---|
| `Spherical-Exclusion-Theorem-A2.pdf` / `.tex` | Revised two-page note |
| `build.sh` | Rebuilds the PDF; fails on overfull boxes or a page count other than 2 |
| `CORRECTIONS.md` | Maps each 003A finding to its correction |
| `RELEASE-REPORT.md`, `release-results.json` | Release verification |
| `acceptance.sh` | Executable release acceptance |
| `VPS-REPLAY.md` | Exact commands for a separate-machine replay |
| `SHA256SUMS` | Manifest of this directory |

The previous note, [`rlt/monoclinic-002i/Spherical-exclusion.pdf`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/33a481ee7f978968c83fe0db9c82b553905501b8/rlt/monoclinic-002i/Spherical-exclusion.pdf), is preserved unchanged. Its mathematics is unchanged in this release.
