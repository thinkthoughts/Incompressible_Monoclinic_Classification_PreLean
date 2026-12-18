# Correction register: 003A findings → 003B release

Sources:
- Findings: [`rlt/monoclinic-003a/findings.json`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/1d5377b552f36055fa37549024dd66cbb2dcacfb/rlt/monoclinic-003a/findings.json)
- Textual recommendations: [`REFEREE-REPORT.md`](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/1d5377b552f36055fa37549024dd66cbb2dcacfb/rlt/monoclinic-003a/REFEREE-REPORT.md), items R1–R12
- Revised artifact: `Spherical-Exclusion-Theorem-A2.tex` / `.pdf` in this directory, abbreviated **Note**. Page numbers refer to the compiled PDF.

Every "RESOLVED" entry below was checked against the compiled PDF text, both by reading the rendered pages and by the named acceptance check. The mathematics of the 002I note is retained verbatim: all 10 displayed formulas and the key inline formulas are unchanged (acceptance R11). The only change to proof text is R9, which makes an implicit step explicit.

Status vocabulary:
- **RESOLVED**: fixed in the release.
- **RESOLVED_WITH_LIMITATION**: fixed, and the remaining limitation is stated in the release.
- **NO_ACTION_REQUIRED**: an informational finding that confirms a claim.
- **ACKNOWLEDGED_LIMITATION**: not fixable editorially; disclosed.

## Outreach-blocking findings (MAJOR)

| Finding | Original issue | Correction applied | Revised location | Status | Check | Residual limitation |
|---|---|---|---|---|---|---|
| **F-02** | The negative-curvature extension was offered without saying it plays no role in Evans's classification. | Added a paragraph: the argument is sign-free; only `K_G > 0` arises in [1], since Theorem A.2 is applied to umbilic leaves and umbilic surfaces in R³ have `K_G ≥ 0`. The same statement appears in the README and the email. | Note p. 1, "Relevance of the sign" (R12); README "The result" | RESOLVED | R10 (`umbilic`) | None |
| **F-03** | "Write 2K for the Gaussian curvature" sat next to "Gaussian curvature 1/R²". `K` was silently half of `K_G`. | Normalization now stated once, before any equation: `K_G = 2K`, and on a sphere `K_G = 1/R²`, `K = 1/(2R²)`. Eq. (2) is introduced as "With the conventions above". Equations unchanged. | Note p. 1, "Intrinsic statement and curvature normalization" (R6, R7) | RESOLVED | R10, R12 | None |
| **F-05** | "Signed algebra verified in Lean" overstated the Lean coverage for `K < 0`. | The verification status is split three ways. **Lean**: `appendix_A`; (1)–(5) and the contradiction for `K > 0`; for either sign, only the final real-algebraic step (`signed_elimination`). **Symbolic**: (3)–(5), `XF`, `YF` for either sign. **Informal**: the intrinsic statement for `K_G < 0`. | Note p. 2, "Verification status" (R10); README table "What is verified, and how" | RESOLVED_WITH_LIMITATION | R10 (`signed_elimination`, `Symbolic (SymPy)`) | The differential identities for `K < 0` are not in Lean (`System` requires `0 < K`). Stated in the Note and README. |
| **F-06** | "The complete intrinsic extension remains unfinished" implied a gap in the mathematics. | Reworded. The intrinsic argument is complete on paper; its Lean formalization is not done. | Note p. 2, "Informal."; README table | RESOLVED_WITH_LIMITATION | R10 (`complete on paper`) | Lean formalization of the intrinsic `K_G < 0` statement absent (disclosed). |
| **F-08** | The PDF had a journal-like header ("RESEARCH NOTE"), a footer that could be read as a page of Evans's manuscript, and no author, date or AI disclosure. | Header now reads "Informal note for discussion · not peer reviewed · prepared with AI assistance". Footer now reads "Companion note to J. A. Evans, *Universal Deformations…*, Theorem A.2". Added a byline and date, an AI-assistance paragraph, and a full reference to [1] with its repository. | Note pp. 1–2, header, footer and byline (R1–R3); p. 2, "AI assistance." and "Reference." | RESOLVED_WITH_LIMITATION | R10, R12 (`RESEARCH NOTE` absent) | The byline uses the public handle `thinkthoughts`. The owner may substitute a full name in the `.tex` (line 29) and rebuild with `build.sh`. No credentials or affiliations were added. |

## Other findings

| Finding | Original issue | Correction applied | Revised location | Status | Residual limitation |
|---|---|---|---|---|---|
| F-01 | — (mathematics correct) | None needed | — | NO_ACTION_REQUIRED | — |
| F-04 | Curvature sign convention not stated | Stated `K_G = ⟨R(X,Y)Y, X⟩` with `R(X,Y) = [∇_X, ∇_Y] − ∇_[X,Y]` | Note p. 1, normalization paragraph | RESOLVED | — |
| F-07 | "marked directions" used for the orthonormal pair | States that the oblique marks `N1, N2` determine the Gram frame `u = N1`, `v = (N2 − qu)/√(1−q²)` of [1, §24], and that Theorem A.2 concerns that frame | Note p. 1, "From the ambient Theorem A.2…" (R4); also R5 ("open patch of one sphere") | RESOLVED | — |
| F-09 | "any question of priority remain open" | "The method is standard; no claim of priority is made." | Note p. 1, Context (R11) | RESOLVED | No literature search was made; no novelty is claimed. |
| F-10 | "Thus S = 0" left `H > 0` implicit | "Since F = 0, this gives 2H = 3(2C²+K²) > 0, so H > 0 and SH = 0 forces S = 0" | Note p. 2, §3 (R9) | RESOLVED | — |
| F-11 | Simplification value overstated by implication | Lemma A.1 remains necessary for families P and Q; the note gives an alternative proof, not a shorter Appendix A | Note p. 1, Context; README | RESOLVED | — |
| F-12 | — (`appendix_A` faithful) | Linked at pinned line | README table; Note p. 2 | NO_ACTION_REQUIRED | — |
| F-13 | — (non-vacuity shown) | Linked | README "What is verified" | NO_ACTION_REQUIRED | — |
| F-14 | Replay needs full history; Mathlib compile time | `VPS-REPLAY.md` gives a full clone, the two Mathlib options and expected outputs. `rlt/evans/README.md` is preserved unchanged by design. | `VPS-REPLAY.md` | RESOLVED_WITH_LIMITATION | The older review page still lacks the `--depth` warning (it is preserved, not edited). |
| F-15 | — (replay of 190 / 27 / 21 reproduced) | Provenance table added | README "Evidence totals and provenance" | NO_ACTION_REQUIRED | The VPS replay is still pending. |
| F-16 | Negative controls are narrow; manifests are co-located | Disclosed through the 003A audit link | README | ACKNOWLEDGED_LIMITATION | — |
| F-17 | `System.pos` restricts the Lean differential system to `K > 0` | Disclosed | Note p. 2; README | ACKNOWLEDGED_LIMITATION | A signed variant was not authorized in this release. |
| F-18 | The email lacked the theorem number and a link | Theorem A.2 named; the landing page is linked | Email (returned privately); README | RESOLVED | — |
| F-19 | Phase A independence was partial | Disclosed in 003A | 003A `INDEPENDENT-DERIVATION.md` §0 | ACKNOWLEDGED_LIMITATION | — |
| F-20 | Replay used a Mathlib binary cache and Python 3.13 | Disclosed; VPS instructions offer a from-source build | README; `VPS-REPLAY.md` | ACKNOWLEDGED_LIMITATION | — |
| F-21 | "smooth" without the regularity actually used | "no C⁴ (in particular no smooth) local orthonormal frame" | Note p. 1, Proposition (R8) | RESOLVED | — |

All 12 referee recommendations (R1–R12) were applied.

[1] J. A. Evans, *Universal Deformations of Incompressible Monoclinic Solids*, working manuscript, 16 December 2026.
