# RLT-MONOCLINIC-001E-A — Stage 056 baseline audit

**Transition record and preregistration · 29 December 2026 · Dan Hawkley**

## Research boundary

The RLT investigation of Evans's pre-Lean manuscript preceded the release of his Stage 056 Lean formalization. This record marks the transition to studying the new artifact as a whole, before comparing individual proofs or proposing new mathematics.

| Record | Immutable reference | Scope |
| --- | --- | --- |
| PreLean source | [ad1b2a08](https://github.com/johndtuesday/Incompressible_Monoclinic_Classification_PreLean/tree/ad1b2a08ae97b99386fe137b9d7bff0e97853fe7) | Original December 16 manuscript and computation release |
| RLT PreLean baseline | [001A report](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/blob/rlt-monoclinic-001a/rlt/monoclinic-001a/REPORT.md) | 498 files, 24 calculation groups, 43 acceptance checks, eight negative controls |
| RLT frozen mathematical work | [33a481e](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/tree/33a481ee7f978968c83fe0db9c82b553905501b8/rlt) | 002A–002I; 190 audited Lean declarations, 27 rejected proof mutations, 21 symbolic checks including four controls |
| RLT release | [5590596](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/tree/559059627898563df275395f361c882ab58d20a9/rlt/monoclinic-003b) | Revised Theorem A.2 companion note and audit; see [project page](https://rlt-fro.now/RLT-MONOCLINIC/) for replay status |
| New Stage 056 source | [f3ee6f1](https://github.com/johndtuesday/Incompressible_Monoclinic_Classification/tree/f3ee6f1cbee971b332490dfb650b1ba795d7d4a1) | Separate December 28 manuscript and Lean release |

The PreLean record is preserved, not superseded. The 001A and 002A–I evidence does not certify the new repository. The unfinished intrinsic extension (002J) remains outside this release. The author has invited Dan to meet; the date and venue are not yet specified. RLT's goal is to support open science and discuss the new work on the basis of a precise, reproducible assessment. No author endorsement, joint authorship or CU affiliation is implied.

## Primary objective

Produce an author-facing, whole-repository assessment of **what Stage 056 contains, what it establishes according to its formal statements, how its proof architecture fits together, and what independent verification is still required**. This is an intake and audit, not a competing classification or a new formalization.

Upstream reports 12,500 Lean files, 12,499 imported modules, 69,183 public declarations, 48,810 theorems, 315 transcript groups, 182,654 safe project roots, and 247,072 reachable constants. These are *upstream-reported expectations*, not independent results. See the pinned [formal audit description](https://github.com/johndtuesday/Incompressible_Monoclinic_Classification/blob/f3ee6f1cbee971b332490dfb650b1ba795d7d4a1/lean/README.md) and [runbook](https://github.com/johndtuesday/Incompressible_Monoclinic_Classification/blob/f3ee6f1cbee971b332490dfb650b1ba795d7d4a1/RUN.md).

## Registered stages

| ID | Obligation | Acceptance evidence |
| --- | --- | --- |
| E-A01 | Intake | Fresh isolated checkout at exact upstream SHA; confirm tree, license, repository layout, toolchain and pins. Inspect resource needs; record available RAM, disk and toolchains. |
| E-A02 | Artifact integrity | Run untouched manifest first, check all three archive digests and source inventory; separately record any missing or unexpected members. Archive extraction must be confined to a scratch directory. |
| E-A03 | Architecture | Inventory four sibling Lean projects, dependency pins, import graph, audit drivers, terminal entry points and nonterminal coverage. Provide a readable architecture and explicit distinction between projects, files and imported modules. |
| E-A04 | Declaration accounting | Independently parse the public index and available transcript/closure inventories; reconcile counts and distinct names, theorem subset, module coverage, root/closure definitions and duplicates. Report any mismatch rather than adjust expectations. |
| E-A05 | Evidence replay | Run the public archived-evidence and source/index checks under pinned dependencies as described in RUN.md. Record per-command output, exit, resources, timings and hashes. Make explicit which commands consume saved transcripts rather than invoke Lean. If practical, replay review/check and the 24 computational groups separately, with coverage recorded. |
| E-A06 | Mathematical map | Read the manuscript's principal claims, the 50 comparisons and the exact selected types. Map Theorems 11.2, 13.1, 14.1, 28.1, 32.1 and the body-level results to entry points, distinguish necessity and converse, and record assumptions. Provide an overview, not a claim of full semantic equivalence. |
| E-A07 | Trust boundary | Inventory reported logical axiom sets and explicit hypotheses separately. Trace where SmoothIsotropic is required and where it is not; record the separate Ericksen project and absence of a joint-build claim. Keep runtime-only inventory separate from safe logical closure. Audit the meaning and limitations of the public evidence checker. |
| E-A08 | Independent replay readiness | Assess fresh Lean and RLT-RV/nanoda/OxiLean compatibility, exports, cold build cost and cache dependencies. Record exact achievable scope; do not claim compatibility without an actual check. The reported project objects alone are over 12 GB. Do not start a complete cold build or large export without a separate resource-approved assignment. |
| E-A09 | Acceptance and handoff | Supply a concise author-facing overview, machine-readable per-obligation verdicts, reproducible scripts, logs and evidence hashes. Provide a suggested staged follow-up based on findings, with unresolved issues explicitly separated from confirmed defects. |

Initial status: **NOT_RUN for all E-A obligations**. Repository metadata and documentation have been inspected for planning only; these exploratory reads are not execution or acceptance evidence.

## Execution policy

- Use a dedicated research branch in the new fork, if accessible. Work from the pinned upstream commit, never from a floating branch. If the new fork cannot be accessed, report the blocker; do not write to Evans's upstream or substitute the PreLean tree.
- Preserve all earlier research and upstream sources. Run programs as a non-root user in isolated scratch workspaces. Avoid system-wide toolchain changes. Inspect scripts before invoking them.
- For each obligation record expected result, command, exact input and toolchain versions, exit status, elapsed time, evidence paths and digests. Use PASS, FAIL, UNSUPPORTED, TIMEOUT, BLOCKED or NOT_RUN with explicit meanings. A PASS must match the stated criterion, not merely exit zero. An archive integrity check is not fresh kernel verification; a stored axiom report is not a proof of source correspondence.
- Separate developer execution from a subsequent independent acceptance replay. Disclose model/context exposure and any dependencies reused. Keep comparisons and assessment reproducible. Do not present AI review as human peer review.
- Produce the whole-repository report before undertaking Theorem A.2 comparison, resolving Appendix L, discharging SmoothIsotropic, new formalization, or physical experiments. Those are later specifications; preserve the existing note unchanged.

## Deliverables

Suggested new-fork directory: `rlt/monoclinic-001e-a/`.

1. `REPORT.md`: author-facing whole-repository overview, qualified results, architecture, coverage and open questions.
2. `INVENTORY.json` and a claim-to-entry-point map with source anchors.
3. Reproduction and acceptance scripts, separate archived/fresh verification records, per-obligation results and immutable evidence manifest.
4. A bounded VPS replay run sheet and next-stage handoff.

Stop at the sealed baseline candidate for independent acceptance. This record does not announce results from Stage 056 or establish correctness of its classification.

**Reference:** [RLT-MONOCLINIC-001 project proposal](RLT-MONOCLINIC-001.md). The next meeting with Evans is an opportunity to discuss the scope and evidence, not a deadline to certify all 48,810 reported theorems.
