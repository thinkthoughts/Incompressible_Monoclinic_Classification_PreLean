# Handoff specification: RLT-MONOCLINIC-001B

**Status: NOT_RUN.** 001A prepared this specification and performed none of the work in it. The next implementation agent is ChatGPT/Codex.

## Assignment

Independently derive the selected dyadic divergence and curl identities behind the Euclidean frame problem, register every assumption they use, and test them on exact examples and counterexamples. Source of scope: row 001B of [RLT-MONOCLINIC-001.md](../../RLT-MONOCLINIC-001.md).

## Entry conditions

1. Work from pinned commit `ad1b2a08ae97b99386fe137b9d7bff0e97853fe7`. Branch `rlt-monoclinic-001b` from the 001A branch.
2. Run `cd rlt/monoclinic-001a && sha256sum -c EVIDENCE_SHA256SUMS`.
3. Freeze the 001B derivations and commit them **before** opening the upstream checks that cover the same ground (`research/check_force.py`, `verification/E/check_geometry.py`, `verification/atlas/check_forces.py`). Record that commit hash as the reconciliation boundary. 001A read the opening of `research/check_force.py` and the source lines listed below.

## Source statements to freeze

All locations are in `paper/sections/05_frame.tex` at the pinned commit. Page numbers are printed ones.

| Item | Location | Content |
| --- | --- | --- |
| Pressure form | label `identity`, (24.1), line 37, p. 72 | Div D(a) is a pressure gradient for a = N1, N2, N1 + N2, where D(a) = a ⊗ a |
| Curl form | label `raw`, (24.2), line 49 | curl Div D(a) = 0 for the same three vectors |
| Orthonormal form | text after `raw`, lines 58–71 | With q constant, u = N1, v = (N2 − q u)/√(1 − q²): the tests become curl Div = 0 on D(u), D(v) and S(u, v) = u ⊗ v + v ⊗ u |
| Constant-turn form | same passage | Equivalent to D(u cos α + v sin α) passing for every constant α |
| Variable opening | label `rigid-gram-reduction`, Lemma 24.1, line 76, p. 74 | Record the additional conditions. Freeze the statement only |

## Obligations

| ID | Obligation | Acceptance evidence |
| --- | --- | --- |
| B1 | Fix conventions: Cartesian coordinates, (Div T)_i = ∂_j T_ij, curl sign, orientation | Written convention table. For symmetric T, state that the row or column choice agrees |
| B2 | Derive Div(a ⊗ a) = (a·∇)a + (div a) a for general C¹ a, without assuming \|a\| = 1 | Symbolic identity with zero residual for unspecified component functions |
| B3 | Derive the polarisation D(N1 + N2) = D(N1) + D(N2) + S(N1, N2) and its consequence for the third test | Symbolic identity |
| B4 | Derive (24.2) from (24.1), and the converse on a ball | State regularity for each direction (C² fields for the curl of the divergence). Name the Poincaré lemma as the assumption for the converse |
| B5 | Derive the orthonormal reduction, with the coefficients D(N2) = q²D(u) + (1 − q²)D(v) + q√(1 − q²) S(u, v) | Symbolic identity, plus the exact place where constant q is used |
| B6 | Register where 0 < q² < 1 is needed. The manuscript uses q ≠ 0 for the constitutive equivalence and states that the geometric question also makes sense at q = 0 | Assumption table separating the two uses |
| B7 | Exact positive example with nonzero force: a pair for which all three tests vanish and at least one divergence is nonzero | Closed-form fields and pressures, exact arithmetic |
| B8 | Counterexample: unit fields at constant angle for which D(N1) and D(N2) pass and D(N1 + N2) fails | Closed-form fields, nonzero exact curl. State whether the example is oblique (0 < q² < 1) or perpendicular (q = 0). If none is found, report UNSUPPORTED with the search described |
| B9 | Counterexample to dropping constant q: the reduction in B5 fails when q varies | Closed-form fields, nonzero residual |
| B10 | Domain control: a curl-free force on a non-simply-connected domain with no global potential | Exact circulation integral |

## Registered assumptions to carry forward

- N1 and N2 are **unit** vector fields. N1 + N2 has squared length 2 + 2q and is not a unit vector.
- The angle is constant and prescribed. The lines are nonparallel.
- Results are local, on a ball. Curl-free gives a potential there. Global existence needs a separate topological hypothesis.
- Vanishing deformation is compatible with nonzero stress.
- The manuscript takes smooth fields. Any weaker regularity used in 001B is an extension and must be labelled as one.

## Statuses and evidence

Use PASS, FAIL, UNSUPPORTED, TIMEOUT, BLOCKED and NOT_RUN. Reuse the 001A record fields (`id`, `kind`, `status`, `command`, `exit_code`, `wall_s`, output hash). Add `kind: "derivation"` for written mathematics and keep `kind: "computational"` for programs. A symbolic residual of zero supports an identity in the stated chart under the stated assumptions.

Suggested layout: `rlt/monoclinic-001b/` with `README.md`, `conventions.md`, `derivations.md`, `assumptions.tsv`, `check_identities.py`, `results.json`, `EVIDENCE_SHA256SUMS`. SymPy 1.14.0 from the pinned `requirements.txt` suffices.

## Outside 001B

Lean code, Theorem 28.1 itself, the three Appendix L review questions (001C), frozen theorem statements for 11.2, 14.1 and 28.1 (001D), and physical interpretation (001F).
