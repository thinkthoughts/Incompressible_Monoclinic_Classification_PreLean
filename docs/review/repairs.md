# Reconstructed input for the shear-free check

The helper reconstructs a necessary system on an open set with nonzero normal acceleration.

The [normal acceleration calculation](../../verification/A/shearfree_normal_acceleration_gauge.py) describes itself as an independent reconstruction for Appendix E on the chart with positive acceleration magnitude a. It sets the component A equal to −2 l t / a and uses three skew connection matrices. The curvature equations and scalar commutators determine nine derivatives of B, C, and w. This step depends on the nonzero denominator.

The [small checker](../../verification/A/shearfree_normal_small_check.py) uses this input for its five necessary polynomials and the one-variable contradictions. Run `python scripts/replay.py supplement` from the repository root. See the [transcript](../replays/supplement.txt) and the [scope register](../registers/replays.tsv). The calculation concerns its specified chart. The acceleration-zero case and the passage between open strata require the geometric argument in Appendix E.

The verification directories retain their older letter codes. The shear-free normal result is in Appendix E and the inclination result referred to as Lemma 11.1 in the inherited instructions is now Lemma 21.1.
