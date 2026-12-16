# A proof map for review and eventual formalization

The result in the article is proposed. The names in code font are TeX keys. A reader can locate them by number, page, source line, and PDF anchor in [current_statements.tsv](registers/current_statements.tsv). Suggested theorem names below describe interfaces for a future implementation. There is no Lean code for the monoclinic theorem in this release.

## Where to start

Theorem 11.2 has an independent proof. Its plane-force lemma also shortens Proposition 16.3. Use the [label crosswalk](registers/edition21_to_22.tsv) when checking an earlier citation.

| Paper entry | Required input | Result or downstream use |
|---|---|---|
| §§3–11, pp. 15–30 | A smooth placement, a genuine oblique pair, one ball for all laws | Stress table, local pressure, and the Taylor test |
| Theorem 11.2, pp. 31–34 | Seven linear tests, nineteen squares, and eighteen cubes | Every energy balance on the ball. See [the exact list](../research/laws44.tsv). |
| §12, p. 35 | Smooth local specialization of the imported isotropic classification | Six families with signed constraints and actual overlaps |
| Theorem 13.1, p. 37 | Part III, §§16–23, pp. 51–71 | Nonrigid necessity and the pressure constructions |
| Theorem 14.1, p. 50 | Nonrigid result and the separate Euclidean theorem | Complete material statement. See the assembly in §37 |
| Equations (24.1) and (24.2), pp. 72–73 | Rigid motion removed, constant oblique angle | Three pressure experiments on one space |
| Lemma 24.1, p. 74 | Lemmas 11.4 and 11.6, stress basis, product rule | Frame tests for variable opening, including normality on the regular set and the converse |
| §§25–27, pp. 74–81 | Unit directions, circuit, and normal change | Trace, tangential projections, normal heights, then the connection notation |
| Theorem 28.1, p. 82 | Parts V–VI and Appendices A–K | The orthonormal frame conclusion. Recover the opening separately |
| Proposition 30.1 and Theorems 31.1, 32.1, pp. 100, 104, 106 | Geometry excludes two motions. Transport needs a genuine patchwise rank bound. The algebraic assertion addresses all relevant components | Use reconstruction before dimension and transport after it |
| §37.1, p. 128 | Appendix E, Theorem 32.1, the four-output argument, Theorem 31.1, and Proposition 30.1 | Exclude twist. Use Proposition 29.1 to obtain straight normals everywhere on the patch. Invoke Appendix A and verify the converse in §28. |
| §37.2, p. 129 | Theorem 28.1, Lemma 24.1, and covariance | Restore the two material lines. The single product law illustrates the extra condition where the opening changes. |
| §37.3, p. 130 | Isotropic restriction, Theorem 13.1, the rigid result, and the local pressures | Prove Theorem 14.1 in both directions and return to Figure 1. |
| Appendix L, p. 334 | Identified finite calculations and their charts | Arithmetic scope and exclusions |

The nonrigid proof uses short independent facts from Appendix A and Appendix B. In particular the planar argument uses Lemma A.1 (p. 133) and the meridian calculation uses Theorem B.1 (p. 139). No invocation of the complete Euclidean result is required to select the nonrigid layouts. The [review questions](REVIEW.md) give finer checkpoints.
 
## Reading Part V

| Place | Geometric question | Result used next |
|---|---|---|
| §29.1, pp. 86–87 | What would straight normals give? | A signed distance and the offset argument of Appendix A, conditional on straightness |
| §29.2, pp. 87–88 | Can the leaves be spheres or turning planes? | Appendix B gives a constant normal. The sphere test in Theorem A.2 stands on its own |
| §29.3, pp. 88–89 | What if both tangential projections vanish on a shearing patch? | Appendix C gives straight normal paths. Both product rules are needed to change the phase here |
| §29.4, pp. 89–97 | Could both projections be nonzero? | Appendix D gives two stationary pressure profiles and excludes each with the spacing and drift retained |
| §29.4.9, p. 97 | What reaches the transitions? | Normal acceleration vanishes by continuity. Proposition 29.1 supplies the missing hypothesis for Appendix A |
| §30.2, pp. 98–99 | Does the screw direction admit a marking? | Appendix E excludes both an angle varying along a screw and an angle constant along it |
| §30.3, pp. 99–101 | What can the generated translations permit? | Appendix G excludes the pair on one open patch. Part VI must supply it |

## Reading Case 2.2

Figure 50 on page 83 gives the geometric alternatives. Read Table 12 on page 84 with the diagram on page 85. The exposition reaches the obstruction first so that the reader can ask what the algebra has to produce. The deduction starts on a hypothetical patch with both twist and shear.

1. Appendix F recovers the derivatives of the measured state on the patch.
2. Appendices H–K bound the dimension of the augmented closure formed from this very frame.
3. Back on the real family, three walks, a change of scale, and a common constant turn give five variations of rank at most three. At least two independent relations follow.
4. Appendix F transports these relations and proves that their spatial velocities are independent.
5. Appendix G rules out that pair on the original patch.

Figure 66 on page 109 compares the three ambient spaces and their dimension counts.

### A route through Part VI

| Pages | What is carried forward | Main source |
|---|---|---|
| 102–105 | Three walks and two constant actions on 23 measurements. A relation has to survive transport. | §31, Appendix F |
| 106–111 | The closure of a real family with its two actions. Fixing the shear and quotienting by the residual action each remove one dimension. | §32, Appendix H |
| 111–114 | The normalized graph, its regular velocities, and a stationary lift over zero twist. | §33, Appendix H |
| 115–119 | One component and its lifted branches, counted with the same weights at both ends. | §34, Appendix I |
| 119–123 | Positive lift. Separate the normal cone along a curve from the pressure divisor at the contracting point. | §35, Appendix J |
| 123–127 | Full lift at zero. Keep the minimum over all divisors while switching from moving lines to a stationary plane. | §36, Appendix K |
| 127–130 | Restore the two group directions, return to physical space, and then restore the original oblique angle. | Appendices F and G, §37 |

Use the [33-step ledger](registers/contact_ledger.tsv) for the exact technical destinations. Figure 62 explains the implication on the body. The guide on page 111 traces the same hypothetical complex component through the two local alternatives.

## Before opening a formal project

Start with [declaration_plan.tsv](registers/declaration_plan.tsv). Its 50 rows give suggested interfaces in an order in which no listed input depends on a later row. The inputs describe a proposed factoring. A row may need many formal lemmas. The key points to a useful paper location, which need not contain every argument for that row. [contact_ledger.tsv](registers/contact_ledger.tsv) gives the finer checks within the twisting argument. The ledger starts with a target to prove by contradiction. Its return to that target denotes discharge of the contradiction.

The most useful first split is between reconstruction and transport in Appendix F. A second is between the planar and meridian calculations and the complete surface classification. The two splits let the finite calculations and the nonrigid theorem be examined without assuming the final theorem.

## The two obligations

First fix an actual placement, including its parameters. A permitted material is a pair of smooth unit line representatives with locally chosen signs and genuine obliquity. The pressure is existential for each law and local on the body. In the second question set the placement to identity. Orthonormalization then converts the **constant** angle problem to the Euclidean equations. The variable-angle problem passes through the reading-gradient tests. The unweighted equations by themselves lose information.

Keep one list of declaration names, [declaration_plan.tsv](registers/declaration_plan.tsv). Here is how to find the main arguments in it.

| Question | Start with | What the next argument needs |
|---|---|---|
| Why do 44 tests suffice? | centredForms, halfCircle, fiveReadings, turningColumn, planeForces, laws44 | Hold the centre fixed in space. Recover all readings on a regular box before differentiating any coefficient as a function of one reading. |
| Which stresses can one law produce? | cubic, pencil, stressSpan, readingGradients, commonPlane | Coefficients, force normality on the regular locus, closedness everywhere and the converse. See the [alternative cubic proof](COMMON_PLANE.md). |
| Can we finish a nonrigid placement first? | regularLayer, planeFactor, meridian, fixedAxis, tiltFibre | Use the elementary planar and meridian results independently. fixedPlacements combines affineOther, logCylinder and variableStrain with isotropic. |
| Where does the Euclidean problem start? | rawTests, rigidReduction | At fixed angle the constant change of basis preserves the space of three tests. Use the two Part I lemmas for changing angles. Save the reading information for restore. |
| What does zero twist buy? | sphere, offsets, umbilic, pureNormal, grid | straight supplies the hypothesis of offsets. Obtain straightness before classifying a full zero-twist neighbourhood. |
| Where does the twisting argument split? | screw, reconstruct23, augment | Deal separately with zero shear. With shear, use the derivative formulas in Appendix F before the rank bound is available. |
| Which boundary result returns to the real body? | poleTest through dimension | The bound on every relevant full component is used by realRank. Only then invoke transport. |
| What is incompatible with the pressure equations? | pairExclusion, twistImpossible | Two real similarities realized on the same open set contradict Appendix G. Combine with the shear-free exclusion to eliminate twist. |
| How do the two problems rejoin? | frames, rigidReduction, restore | The Euclidean result and direct pressures still need the reading restrictions and the nonrigid theorem. |

## Why the reading order differs from the deduction

- Appendix A classifies the markings given straight normals. Appendix B invokes only the sphere obstruction from Appendix A once the centres are fixed. Appendix C treats vanishing projections. Appendix D retains both drift and lapse in the two pressure descriptions. The acceleration vector extends continuously across transition sets. Return to Appendix A with straightness now established.
- Appendix E treats twist without shear. For twist with shear, Appendix F separates reconstruction from transport. Appendix G explains which pair of motions is impossible. Appendices H–K use reconstruction to obtain the dimension bound. A projection argument on the actual image then gives the rank required for transport.
- Appendix H first removes the normal pole on the marked-shear graph. A common stationary lift is required for all three projected motions. Ordinary Heisenberg contact is a separate exclusion.
- Appendix I keeps a single hypothetical oversized component. The two negative spins of the null family fail. Spin zero forces the outgoing mark with extra data and then both isolated contacts. A general outgoing mark can instead lead to the equilibrium family. An isolated contact already bounds the sliced dimension by one. Direct arrival at the equilibrium family is possible. The multiplicity argument leaves a full lift at zero or an everywhere positive lift at minus two.
- Appendix J follows the forced equilibrium curve (§§J.1–J.10). The normal cone along the curve bounds the slice by four (§§J.11–J.14). On the positive cone at a single lift the pressure divisor has dimension at most two. This bounds the slice by three (§§J.15–J.22). Follow the common endpoint in sliced dimension three (§§J.23–J.28) and the common rate in sliced dimension two (§§J.29–J.31).
- Under the standing hypothesis of sliced dimension at least two, the alternative in Appendix I now requires a full stationary lift on the same component. Appendix K studies that lift. The stationary-plane argument in §K.8 uses the moving-cylinder comparison from §K.7. Page 333 restores length and constant rotation, returns Theorem 32.1 to Appendix F, and identifies the geometric use in Appendix G.
- Appendix L separates arithmetic from its geometric use. See [the three pending questions](registers/appendix_L_review.tsv) on page 336 and [the checks for a referee](REVIEW.md).
- The finite graph, the normalized component, its local branches, and the recorded point are different objects. Do not give a downstream theorem a statement only about a point when it needs a selected lift.

## Review priorities

The prior focused assessment covers the new constant-stretch arguments and the assembly conditional on the inherited results. It did not audit the entire analytic and algebraic proof. A referee should particularly check the passage from functions on a pressure plane to uniform coefficient tests in Appendix D, the restoration of the third motion at the marked divisor in Appendix H, the lift and local-ring hypotheses of the multiplicity argument in Appendix I, the localization and two cones in Appendix J, and the exhaustive departure analysis in Appendix K. Arithmetic replays do not supply any of these implications. For a formal development it is useful to keep the two local marking results in a dependency-free file, and the differential reconstruction separate from its transport corollary.
