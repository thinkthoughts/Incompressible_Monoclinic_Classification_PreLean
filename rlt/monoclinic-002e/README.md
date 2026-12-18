# RLT-MONOCLINIC-002E | Rigidity along tangent paths

Parent 569eaf33552115afca4ff2d4914eb9723eeb6290. This proves the offset
argument in “Conditional classification with straight normals”, in
paper/sections/06_geometry.tex. The main Lean theorem is
Evans.Cartesian.straight_rigidity in Rigidity.lean.

## Result and precise hypotheses

Given two points connected by a differentiable path tangent to the
marked planes, the unordered signed principal curvature pairs at those
points agree. The signs use S = −Dn on tangents.

* Straight requires an open domain, the Cartesian identity
  u⊗u + v⊗v + n⊗n = I, the 002C BasisTests including their derivative
  conditions, differentiable unit n, Dn[n]=0 (expressed by advect),
  and differentiable div n. The final theorem also requires C¹ n.
* Joined supplies a path on [0,1] in the domain with ordinary derivatives
  including at the endpoints and n·γ′=0 everywhere on that interval.
* Principal supplies two unit vectors at each endpoint, resolution of
  the coordinate axes by those vectors and n, and eigenvector equations
  for Dn with eigenvalues −a and −b. The endpoint frames may differ.
  No intermediate principal frame or continuous eigenvalue labeling
  is required.

## Argument

1. Differentiate the resolution of identity locally. The two dyad tests
   imply curl div(n⊗n)=0. Straightness gives div(n⊗n)=(div n)n.
   Symmetry of the work derivative, contracted with n, implies that
   grad(div n) is parallel to n. The mean value theorem gives leaf_constant.
2. For z(t)=x+th n(x), the discrepancy f(t)=n(x)−n(z(t)) satisfies
   f′=−h Dn(z(t))[f(t)]. Compactness bounds the derivative of n along
   the segment. Grönwall gives f=0. The tube lemma makes this transport
   uniform near a compact path for small positive and negative h.
3. Offset paths remain tangent. Differentiate normal transport in a
   principal direction to obtain k/(1−hk). Denominators are nonzero
   near zero. The trace is minus normal divergence, so the two endpoint
   traces agree for all sufficiently small offsets.
4. Evaluation and differentiation at zero give equality of the sums
   and sums of squares. Factoring a quadratic gives the unordered pair.

plane_straight checks the input conditions for a constant plane frame.
trace_alone_insufficient shows why one trace cannot determine the pair.
The scalar pairs (0,2) and (1,1) agree at zero and differ at offset 1/4.

No twist hypothesis is needed for this path formulation. The proof does
not construct leaves, establish straightness from equilibrium, produce
principal frames, or classify surfaces. The remaining Gauss–Codazzi and
classification arguments are outside this result.

## VPS replay

Use Linux x86_64 with Git, Elan and Python 3.9+. Allow for compilation
from source. The recorded Lean version string is platform specific.

```bash
set -euo pipefail
git clone -b rlt-monoclinic-002e https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-002e
cd evans-002e/rlt/monoclinic-002e
elan toolchain install "$(cat lean-toolchain)"
bash accept.sh
git status --short
```

Expect 24 declarations, three rejected mutations and a clean tree.
accept.sh checks the predecessor and current manifests. The audit checks
the locked git dependencies, re-elaborates Rigidity.lean with warnings
fatal, permits only propext, Classical.choice and Quot.sound and compares
axioms.txt and results.json byte for byte. Controls change the offset
sign, trace formula and unequal-offset example. For intentional evidence
regeneration in a disposable copy run lake build Rigidity followed by
python3 audit.py --record.
