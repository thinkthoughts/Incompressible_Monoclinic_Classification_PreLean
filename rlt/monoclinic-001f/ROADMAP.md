# Evans monoclinic investigation

This roadmap supplements RLT-MONOCLINIC-001.md. The manuscript baseline is
ad1b2a08ae97b99386fe137b9d7bff0e97853fe7. Each PASS is scoped to its evidence.

| Stage | Evidence or dependency | Decision |
|---|---|---|
|001A|[Baseline](../monoclinic-001a/REPORT.md) eb9692f|Preserve the per-check verdicts and upstream hashes|
|001B|[Independent identities](../monoclinic-001b/README.md) aaa5d4e|PASS for B1–B10. Oblique B8 remains open|
|001C|[Appendix L](../monoclinic-001c/TRACE.md) 0162fdf|PASS for tracing. Independent proof of incidence, branch descent and valuation estimates remains UNSUPPORTED|
|001D|[Frozen contract](../monoclinic-001d/CONTRACT.md) 373ed29|PASS for correspondence. Lean templates remain uncompiled|
|001E|Public monoclinic Lean development|NOT_RUN. Upstream main still at the pre-Lean pin at last check|
|001F|Scientific correspondence and reciprocal verification|Proceed from 001D independently of Lean availability|

## 001F acceptance plan

1. Differentiate all six maps with physical coordinate scale factors. Check volume, sign choices and overlaps.
2. Match every Table 10 entry to a transported reference layout or explicit exclusion. Test the distinction between a carried radius and a face normal.
3. Check equilibrium for exact synthetic examples and derive the arbitrary-law stress restrictions. Include failing examples and local period controls.
4. Register claims in RLT-RV and compare separate computations. Keep single-author work distinct from a second reviewer.
5. Freeze hashes and commands, replay from a clean clone and supply the VPS handoff.

## After 001F

Request a separately frozen review from the manuscript without reading the
001F calculations first. Reconcile disagreements against the same baseline.
Run the package on a second machine and retain its provenance. Keep actual
observations separate. A physical comparison needs measured reference and
current coordinates, labelled directions, loads, units, uncertainty and a
specified constitutive response.

When a public Lean version appears, pin the release for 001E, compare terms
with 001D in both directions, test weakened claims and audit assumptions,
axioms and kernel compatibility. Revisit the 001C gaps explicitly before
drawing any classification conclusion. Prepare a report for Evans separating
reproduced computations, open mathematical questions and empirical limits.
