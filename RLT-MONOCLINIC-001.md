# RLT-MONOCLINIC-001 — Pre-Lean scientific correspondence

**Independent research proposal · 2026-12-17 · Dan Hawkley, Boulder area, Colorado**

## Purpose

John A. Evans's *Universal Deformations of Incompressible Monoclinic Solids* offers an opportunity to register mathematical correspondence requirements before the forthcoming formalization. This investigation complements [RLT-ERICKSEN-001](https://github.com/thinkthoughts/Ericksen_Classification/blob/main/RLT-ERICKSEN-001.md).

Reading Level Test (RLT) provides ChatGPT, Claude and other agents with persistent, independent computational infrastructure for registering claims, replaying checks, auditing assumptions and reconciling evidence. It distinguishes conventions, written expressions, proved relationships and physical records. Successful formalization does not by itself establish correspondence across these levels.

## Frozen baseline

- Upstream: https://github.com/johndtuesday/Incompressible_Monoclinic_Classification_PreLean
- Commit: [ad1b2a08ae97b99386fe137b9d7bff0e97853fe7](https://github.com/johndtuesday/Incompressible_Monoclinic_Classification_PreLean/commit/ad1b2a08ae97b99386fe137b9d7bff0e97853fe7)
- Working manuscript: December 16, 2026.
- Upstream and fork main matched at registration, before this document was added.
- Upstream describes independent mathematical review and Lean formalization of the monoclinic results as pending.
- No independent replay, proof or physical validation is claimed here.

## Research assignments

| ID | Scope | Acceptance evidence |
| --- | --- | --- |
| 001A | Baseline replay | Clean checkout of pinned commit; Python 3.12, assertions enabled, GNU Make; inspect dependencies and commands; run manifest before regeneration, then review and all 24 calculation groups; record per-job outputs, exits, versions and resources. |
| 001B | Written mathematical relationships | Independently derive selected dyadic divergence and curl identities, register regularity, domain, unit-length and angle assumptions; test exact examples and counterexamples. |
| 001C | Appendix L | Trace the three registered questions below, reporting precise source locations, assumptions, evidence and unresolved inferences. |
| 001D | Pre-formalization correspondence | Freeze source statements, notation and hypotheses for Theorems 11.2, 14.1 and 28.1, Table 10, and the Section 12 imported Ericksen result; distinguish necessity, sufficiency, local scope and exceptional cases. |
| 001E | Formalization comparison | When a public Lean version exists, pin it and map declarations to the frozen requirements; report changes, axioms, missing cases and negative controls; evaluate nanoda and OxiLean compatibility before claiming independent kernel coverage. |
| 001F | Scientific correspondence and reciprocal verification | Compare atlas parameters with written geometric relationships and mechanics assumptions; separate analytical results, synthetic examples and actual observations; package evidence with RLT-RV. |

All assignments are NOT_RUN. Do not infer that reproducing upstream computations proves the classification.

## Initial registered relationships

For local unit representatives N1 and N2 at a prescribed constant nonparallel angle, the identity-deformation problem asks for three curl-free dyadic divergences, for a = N1, N2 and N1 + N2. Register the Euclidean coordinate and derivative conventions, local domain, field regularity, fixed-angle hypothesis and pressure-gradient interpretation explicitly. In particular, the sum is not assumed to be a unit vector. Distinguish local curl-free conditions from global existence of a potential. Zero deformation is not a claim of zero stress.

The 44 fixed constitutive laws are a proposed sufficiency result; the manuscript makes no claim of minimality.

## Independent review targets

The [Appendix L register](https://github.com/johndtuesday/Incompressible_Monoclinic_Classification_PreLean/blob/ad1b2a08ae97b99386fe137b9d7bff0e97853fe7/docs/registers/appendix_L_review.tsv) identifies:

- Rotation freedom in a repeated eigenspace: trace Lemma 21.1 and exceptional scalar levels before continuation.
- Grid drift between individually admissible surfaces: follow Appendix D pressure reduction and final tests with spacing and drift retained.
- Correct component of the complex closure: track the same component, selected branch and last normal velocity through Appendices I–K; do not substitute projected crossings for component evidence.

These are review questions, not established defects.

## Execution and evidence policy

Keep original files unchanged. Execute upstream checks in a clean isolated checkout of the baseline, not the documentation-modified fork head. Use a separate research branch/worktree for implementation. Record commands, toolchains, input and output hashes, and each obligation's result. Use PASS, FAIL, UNSUPPORTED, TIMEOUT, BLOCKED or NOT_RUN with explicit criteria; a blocked or unsupported check is not a proof rejection. Distinguish upstream-reported results from independent reproduction. Independent reviewers should freeze their own evidence before reconciliation; using different model brands alone does not establish independence.

The first bounded Codex or Claude assignment is 001A only. Do not start a full formalization or claim physical validation without separate requirements and evidence.

## Related software and contact

- [RLT kernel](https://github.com/thinkthoughts/rlt)
- [RLT-RV](https://github.com/thinkthoughts/rlt-rv)
- [RLT focused research](https://rlt-fro.now)
- [Ericksen companion investigation](https://github.com/thinkthoughts/Ericksen_Classification/blob/main/RLT-ERICKSEN-001.md)

Original scholarship and attribution remain with John A. Evans and the contributors identified in the upstream manuscript and repository. This independent proposal does not imply author endorsement or CU affiliation. Respect upstream licenses and citation instructions.

Dan Hawkley — independent RLT research, Boulder area, Colorado. Contact via [GitHub](https://github.com/thinkthoughts) or the research website. Local discussion is welcome.

**Register what we intend to establish before evaluating what a formal proof establishes.**
