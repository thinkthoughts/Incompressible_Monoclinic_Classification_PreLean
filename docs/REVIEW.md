# Independent review of the proposed classification

Theorem 14.1 on page 50 is the claim to test. The assembly on pages 128–130 has two distinct inputs. Theorem 13.1 on page 37 concerns nonrigid placements with their actual constants. Theorem 28.1 on page 82 concerns an orthonormal frame at the identity. A rigid placement can be removed by a Euclidean change of coordinates. A general affine stretch cannot. The variable-angle step in §37.2 is essential.

Use the [proof map](PROOF_MAP.md), [proposed declaration order](registers/declaration_plan.tsv), and [contact ledger](registers/contact_ledger.tsv). Each name in the plan is a proposed interface. Several inputs are substantial research arguments. A check that the list is acyclic says only that the proposed order is consistent.

## Handoff from the opening

Section 10.1 on page 25 excludes any independent position argument. For an example, compare the law in §24.4 with the three layouts on page 129. The local definition on page 28 and Proposition 11.1 on page 29 fix the quantifier order. Run the tests for one function on the entire ball and then take the value of the curl at a particle. Pressure is free to depend on the law. The six-law substitution in §11.3 uses the isotropic theorem. The proof in §§11.5–11.8 uses only the stress formulas and local calculus.

## The short test

1. Expand a centred cube using the square and the linear laws. The centre is fixed across the specimen. Evaluate only after two spatial derivatives of stress.
2. Check the four binary directions and the six samples about the first trace. The mixed coefficient is needed even when just one of the first two derivatives vanishes.
3. In the nonprincipal case, verify both intersections in Figure 14. The first uses a neighbourhood of nonzero fifth gradient, the second uses the value of the fifth reading. Both use Gram coordinates.
4. In the principal case, use a regular reading as a coordinate. The coefficient of the normal traction depends on this coordinate alone. Check the final square when both plane differences have zero rate.
5. Restore arbitrary energies by the product rule and then extend the curl across the critical set. Do not extend the coordinate itself.

Read [the proof with its notation key](../research/Monoclinic_44_Laws.pdf) or inspect the [independent rate check](../research/README.md).

## A useful checkpoint before the rigid problem

Proposition 16.3 on pages 53–54 uses Lemma 11.6 and the Gram change of basis. Check how the derivatives of its coefficients disappear at regular and critical points. The [alternative construction](COMMON_PLANE.md) remains available as a separate check.

Next prove the planar and meridian calculations under their own hypotheses. The proof of the nonrigid theorem should be able to use them without importing the whole Euclidean classification. At fixed q the three raw tests are (24.1) and (24.2). A vanishing divergence would be stronger. At variable q, record separately the normality of the reading gradients and the forces where a reading varies. A formal constant change of basis alone cannot restore this information.

## A short route through the rigid reduction

On pages 72–73, differentiate before evaluating at identity. The last coefficient in the third law is fixed throughout the specimen. Check its factor against the full diagonal in Figures 39 and 41. On page 74, check the variable-opening proof from Part I separately. At critical points the derivative of a coefficient vanishes, even if the corresponding force has a tangential part. Follow the two projections through Figure 48 and the polar and cylinder calculation on page 81. On page 129, use the polar value of the projected length to test whether an opening can vary in Q.

The [local calculation](../scripts/check_bridge.py) tests the signs and scale factors. The pressure converse, the dense-open argument, and the passage from real differential rank to spatial symmetries require separate mathematical review.

## Geometric hypotheses in Part V

In §29 read the assumption at the start of §29.1 against the conclusion at the end of §29.4.9. A short normal arc in Figure 52 tests the distinction between flat leaves and straight normals. Figures 53–55 distinguish a property of a coordinate system from a property of a surface. In §30 test the three different planes in Figure 59 before applying the two pressure equations.

## Part VI, pp. 102–127

Start with Proposition 30.1 on page 100. Its hypotheses specify the pair that Theorem 31.1 must deliver. Keep the two-space guide on page 85 open beside Figure 62 on page 105.

| Pages | Reading question | Detailed proof |
|---|---|---|
| 102–105 | What do the 23 readings determine? How do the two extra variations act? On which real open set are the kernel relations parallel, and why do their spatial parts stay independent? | Appendix F |
| 106–111 | Which closure is formed from the actual augmented records? Why does dimension at most three control the five columns, including at singular image points? | Appendix F and Appendix H |
| 111–127 | For each boundary argument, which component, normalization, and lift have been selected? Which conclusions concern a curve, a slice, or the whole component? | Appendices H–K |
| 127–130 | Where do the real motions contradict Proposition 30.1? Where is the original opening restored? | Appendix G and §37 |

## Part VII, pp. 128–130

- On page 128 check the order of the implications. A rank bound applies to the actual augmented data. A maximal-rank ball supplies the open set for transport. In the zero-twist argument it is the continuous normal acceleration that passes to the boundary. The final classification takes place on a whole neighborhood.
- On page 129 compare the Gram pair of Figure 49 with the original arrows of Figure 27. Why can a fixed law have a different force in the plane, cylinder, and polar examples? Compare the [Cartesian verification](../scripts/check_assembly.py) with Lemma 24.1, which supplies the general condition.
- On page 130 read Table 10 in both directions. Check recovery of the smooth Cartesian identity at omitted coordinate loci, and the order of the quantifiers in the local pressure construction. Return to the arrows in Figure 1.

## The guide to zero twist · Part VIII

Read the guide on pages 131–132 with §37.1. Start Appendix A on page 133. Separate its local results used in Part III from the use of the full parallel-surface classification on page 128. In particular, check which conclusions require straight normals throughout an open neighborhood.

The Appendix D map on page 145 links to the guides on pages 155 and 160. The Case 1.3.1 heading on page 154 leads into the parallel argument. At the end of the radial argument on page 163, distinguish the radius on the pressure chart from a physical distance. The final conclusion follows the boundary paragraph.

## Reading Appendices E–G

Page 164 gives the two conventions for twist used in Appendix E. Compare the return to the marked pair on page 168 with the hypothesis on the open neighborhood on page 171. For Case 2.2 start on page 172. Sections F.1–F.3 construct the state and its actions. Figure 87 on page 175 separates the 23 readings from the one recovered by division. Return to §F.4 after the dimension bound. The three branches of Appendix G on page 178 use the translation ideal of the generated algebra. Page 188 explains which motions must live on the same real patch.

## Reading Appendices H–I

The collective guide on page 189 gives both dimensions. The local guide on page 191 links the normal motion and the projective argument. Read Figure 90 on page 210 with Tables H.3–H.4. Keep the chosen component, a point on its normalization and that point's recorded array distinct when going from page 211 to page 212.

| Block in Appendix I | Section range | Opening page |
|---|---|---|
| The common null direction | I.1–I.5 | 212 |
| The three spins on the null family | I.6–I.12 | 222 |
| Comparison curves from the outgoing mark | I.13–I.20 | 234 |
| Local dimension at the isolated marks | I.21–I.26 | 245 |
| The equilibrium parameter and its lifts | I.27–I.33 | 256 |

The block headings can precede their first numbered sections. Follow the ranges from page 213. On pages 222 and 256 the left box links to Appendix J, the right to Appendix K. Figure 92 on page 269 uses the common weight of an active curve for each of its local branches.

## Independent mathematical review and formalization pending

The [layout report](Monoclinic_Layout.pdf) reproduces the closing roadmaps and the discussion of proof obligations. The proposed monoclinic classification has not been formalized in Lean.

| Printed pages | What to follow |
|---|---|
| 271–273 | The alternatives on a single component. Keep the earlier exclusions of the two isolated marks. |
| 289–290 | Trace the two different gradings. The pressure divisor has dimension at most two, giving sliced dimension at most three. |
| 307–321 | Check each residual dimension. The last paragraph uses the standing dimension hypothesis to return to Appendix I. |
| 322–323, 328 | The rescaling in §K.6 and the two kinds of departure. Check the limiting parabola against the two displayed limits. |
| 330–333 | Trace the use of §K.7 in §K.8. Verify the passage to the real rank bound before using Appendices F and G. |
| 334–336 | For each use of a computation, identify the chart, calculation, and geometric implication. Table 13 maps proof locations to verification directories. |

### Questions at the end of §L.4

These three questions on [page 336](../release/Monoclinic.pdf#page=339) remain open for independent review. The [review ledger](registers/appendix_L_review.tsv) gives exact destinations, proposed checks, and status for each.

1. Does a rotation remain free inside a repeated eigenspace?
2. Can the grid drift between surfaces that work individually?
3. Is the dimension estimate about the correct component of the complex closure?

## Questions for a mathematical referee

These items remain to be verified independently. Each question identifies a place where a seemingly small change of hypothesis could affect the conclusion.

| Entry | Check before transferring its conclusion |
|---|---|
| Nonrigid families, §§12–13 and 16–23 | Compare orientations, regular charts, overlap conditions, and extension across the axis. For Lemma 21.1 keep the inclination fixed when taking both resultants. The gcd test excludes an identity in the tilt parameter. It leaves exceptional levels, so justify shrinking and continuation. Compare the two repeated-stretch choices in Figures 19 and 20. |
| Appendices A–C | Check the sign of the second form and the translation from signed distance to offset lengths. The sphere obstruction in Appendix A and the meridian calculation in Appendix B have shorter hypotheses than the full appendices. In Appendix C the phase depends on a leaf label. Check the two product rules separately. |
| Appendix D | Both pressure components are required for coordinates. Check positivity and the exact powers of L in the reconstruction. Keep continuity distinct from ambient compatibility. At each move from a leaf identity to a coefficient identity, identify the independent variables, allowed shrinking, exceptional zero sets, and differentiability in the transverse parameter. |
| Appendices E–G | Check that obtaining the direction of a screw leaves an unrestricted tangent angle. For Appendix F separate reconstruction at nonzero twist from transport on a real constant-rank ball. Verify invariance of the kernel, vanishing curvature there, and independence after spatial projection. Appendix G uses actual generators on a common open set. |
| Appendix H.1–H.10 | Start with one irreducible component meeting the ordinary chart. Check preservation of its ideal, finiteness on the chosen affine chart and the distinction between the finite normalization and the rational graph before regularity is proved. Seidenberg requires a derivation of the ring. For the singular coefficient check the rescaled normal derivation in a logarithmic coframe, its tangency to the divisor, and the order estimates back on the chosen normalization. |
| Appendix H, minimal family | Verify positivity of every surviving weight and the smoothness of the punctured minimal cone. Check transversality in finite charts, invariance of rank strata and the finite-stabilizer factors in the top Chern number. Check that the extension of the partial connection preserves the required mixed curvature condition and that the rank-two kernel argument covers all remaining ranks. |
| H.12–H.14 | Check the change of representative between K+ equal to i and 2i. For the auxiliary cut, verify the model over the chosen local Gaussian integers, the graph inverse, the equality of powers in the special fibre, finite generation, persistence of the marked section and contraction of prime chains. The modular Hilbert counts alone supply no characteristic-zero dimension statement. |
| Appendix I, stationary curves | For every outgoing curve demand an incidence on the selected component. Trace a point of the finite lift through each change of slice. The table in Appendix H separates B and C₀(0) by the pair of readings (1,4) and (0,2). Even a full B mark alone does not contain the extra incoming data. |
| Appendix I.28–I.33 | The local d already counts sliced dimension. Distinguish projection order, number of places, and generic length on the normal cone. Check how top cycles extend over completed branches and whether the weight comparison suffices at every active end. Audit poles of the differential on the complete smooth curve, including infinity, and the sign change when multiplying by reciprocal rates in (I.25)–(I.27). |
| Appendix J | Check existence of a full contracting lift, then existence of the entire comparison curve through it. Separate the normal cone along that curve from the positively graded cone at the point. In J.10 check convergence with generic multiplicities, localization on singular support, and orientation. In the final dimensions require the same valuation for the two projected motions. |
| Appendix K.5–K.8 | Verify the exact series before subtracting a leading profile, finite generation of the extended Rees algebra, the dimension formula at each component, and the survival of the fields on chart completions. Establish a common normalized minimum over all divisors and all seven entries. Show nonzero integral residue and test every place over infinity. At the last plane check divisibility of the third trace, the coefficient −3 and finite positive order of the pulled-back ideal. |
| Return to the body | Check the complex-dimension-to-real-rank implication via projection, including singular image points. Only then restrict to an open regular ball. Check closure on dense open subcases, and local classification across interfaces. The mechanics requires one scalar law on the body, with its own pressure. |


## Scope of the checks

The [verification record](CHECKS.md) covers the manuscript comparison, internal references, physical layout and results of the complete replay. The [calculation register](registers/replays.tsv) separates driver arithmetic from the implications to be proved by a reviewer.
