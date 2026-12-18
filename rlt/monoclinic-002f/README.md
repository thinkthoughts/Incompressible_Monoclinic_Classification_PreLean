# RLT-MONOCLINIC-002F | The distinct-curvature argument

Parent ab4d5e4b2e2d61a85a108c7faa2f15373b15a5d3. See Gauss.lean and
paper/sections/06_geometry.tex, “Conditional classification with straight
normals”, especially the paragraph after the offset formula.

## Result

Evans.Cartesian.curvature_alternatives proves that at each point the
principal curvatures are both zero, equal and nonzero, or exactly one is
zero. The last case allows either ordering. Equivalently, distinct
curvatures force zero product. This is a pointwise constraint. Identifying
whole surfaces as planes, spheres or cylinders needs further arguments.

## Hypotheses

* Straight U u v n is the 002E hypothesis. It includes an open domain,
  resolution of identity, the three equilibrium tests for the marked
  frame, a differentiable unit normal, straightness Dn[n]=0 and
  differentiability of div n. We additionally require C¹ n.
* Chart U p q n a b supplies a differentiable orthonormal principal frame
  on an open Cartesian neighborhood. The principal directions p,q may
  differ from the marks u,v. The sign convention is Dn[p]=−a p and
  Dn[q]=−b q. The labeled curvatures are differentiable. Dp and Dn are
  differentiable as maps into continuous linear maps. The asymmetry is
  deliberate since only p and n undergo second differentiation.
* Existence of such a frame, straightness itself and the classification
  of the umbilic case are outside this proof. No global labeling or
  distinctness assumption is needed beyond the supplied chart.

## Proof

1. The 002E transport and trace lemmas hold uniformly around a point.
   A tangent principal displacement stays tangent after offset by h.
   Differentiating the trace there gives
   A/(1−ha)² + B/(1−hb)² = 0, where A,B are derivatives of a,b along
   that displacement. Evaluation and differentiation at zero imply
   A+B=0 and aA+bB=0. Distinctness forces both rates to vanish. This
   avoids differentiating an unordered pair or assuming path existence.
2. metric_rule differentiates Cartesian dot products. commutation
   derives the bracket term from symmetry of second derivatives. Applying
   it to n gives codazzi, which makes both mixed frame derivatives zero.
3. Dp[p]=a n. Commuting derivatives on p then gives ab=0. These are the
   specific Euclidean compatibility identities needed here. Neither Gauss
   nor Codazzi is postulated. Restriction to a small open neighborhood
   of a distinct point removes patch-wide distinctness from the result.
4. cylinder_chart and cylinder_straight verify the hypotheses on the
   axis complement using the 002D shell tests. The outward normal gives
   signed curvatures 0 and −1/r. cylinder_check applies stationary_frame
   to verify vanishing axial and angular derivatives of −1/r.

## VPS replay

Use Linux x86_64, Git, Python 3.9+ and Elan. Allow time for a Mathlib
source build. The recorded Lean version string is platform specific.

```bash
set -euo pipefail
git clone -b rlt-monoclinic-002f https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-002f
cd evans-002f/rlt/monoclinic-002f
elan toolchain install "$(cat lean-toolchain)"
bash accept.sh
git status --short
```

Expect 26 declarations, three rejected mutations and a clean tree.
The script checks predecessor and current evidence hashes, builds Gauss,
checks pinned git dependencies and re-elaborates Gauss.lean with warnings
fatal. Only propext, Classical.choice and Quot.sound are permitted.
The audit compares results.json and axioms.txt byte for byte. The three
mutations change the Gauss product, the rate derivative and the signed
cylindrical curvature. For intentional regeneration in a disposable copy
run lake build Gauss and python3 audit.py --record.
