# RLT-MONOCLINIC-003A — Independent pre-outreach referee audit

Auditor: Claude (Anthropic), working as an AI referee. This is not human peer review.
Base: `rlt-monoclinic-outreach` @ `aae5429`; frozen baseline `33a481e`.
Independence boundary: `ce09029` (Phase A committed before any `rlt/` solution file was read; partial exposure through the brief is disclosed in INDEPENDENT-DERIVATION.md §0).

**Outreach recommendation: READY_AFTER_MINOR_CORRECTIONS**

## Executive summary

- **Mathematics:** correct. The two-page note's moving-frame argument proves Evans's Theorem A.2. I reached the same result independently, in complex form, and checked every identity in the note symbolically.
- **Lean:** `appendix_A` is a faithful, non-vacuous formalization of Theorem A.2. Its hypotheses are weaker than Evans's, and it depends only on the standard axioms. The "signed algebra" in Lean covers only the last real-algebraic step. The signed differential identities are checked by SymPy, not Lean.
- **Reproducibility:** the full `replay.sh --all` passes in a second environment: 190 declarations, 27 rejected mutations, and 21 symbolic checks including 4 mutations. This environment was not the VPS.
- **Negative curvature:** the extension is true but irrelevant to Evans's classification, because umbilic leaves in R³ have K ≥ 0.
- **Before sending:** fix the email wording (the extension's relevance, the Lean scope, and "unfinished") and the note's front matter and `2K` notation. No new mathematics is needed.

| File | Content |
|---|---|
| INDEPENDENT-DERIVATION.md | Phase A: own derivation, exposure disclosure |
| MATHEMATICAL-RECONCILIATION.md | Phase B |
| LEAN-STATEMENT-AUDIT.md | Phase C |
| REPRODUCIBILITY.md | Phase D, commands and environment |
| REFEREE-REPORT.md | Phase E, with exact corrections R1–R12 |
| OUTREACH-RECOMMENDATION.md | Phase F (revised email returned privately, not stored) |
| findings.json | 21 findings, with severity and verdict |
| scripts/ | `phase_a_checks.py`, `phase_b_reconcile.py`, `lean_controls.sh` |
| lean/AuditTests.lean | New Lean controls T1–T3′ |
| *.out, replay_all.log | Captured outputs |
| SHA256SUMS | Manifest of this directory |
