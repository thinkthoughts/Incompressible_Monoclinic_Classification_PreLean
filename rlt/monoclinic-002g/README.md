# RLT-MONOCLINIC-002G | Geometric reconstruction

Parent 43bb5fd2a991decc77bbd24b348fdca085a58847. See the straight-normal
argument in paper/sections/06_geometry.tex after the offset formula.
The main result is Evans.Cartesian.reconstruct in Surfaces.lean.

## Statement

Fix a base point x in the open domain. Define leaf U n x to consist of
all endpoints of differentiable tangent paths from x in U, using 002E
Joined. It contains x. One plane, sphere of positive radius or circular
cylinder of positive radius contains this entire set. The center, axis
and radius in the relevant branch are constructed from data at x.
Distances use the Cartesian dot product, independently of the Pi norm.

Geometry bundles the 002E Straight assumptions (including the marked
frame tests and straight unit normal), C¹ regularity of the normal, and
the 002F Chart assumptions on differentiable labeled principal curvatures
and frame fields on an open neighborhood. The sign convention is S = −Dn.
No separate classification or surface rigidity theorem is assumed.

## Proof

* fixed_labels applies 002E to each path prefix. Continuous labels cannot
  exchange distinct values since an intermediate value would be required.
  freeze integrates a vanishing derivative on the unit interval.
* With equal curvature k at x, n(y)+ky is fixed along the paths. For k=0
  the normal is fixed and the tangent condition gives a plane through x.
  For k nonzero the center is x+n(x)/k and the radius is |1/k|.
* In the distinct case 002F gives exactly one zero curvature. Restrict
  to neighborhoods of distinct points to calculate both frame derivatives.
  The zero-curvature direction D is fixed along each path. For nonzero
  curvature k the projection of y+n(y)/k perpendicular to D is fixed.
  Thus the axis passes through x+n(x)/k with unit direction D(x).
  The proof supplies a perpendicular displacement of squared length 1/k²
  from this line at every reachable point, for both curvature orderings.
* standard_cylinder specializes to the outward radial normal away from
  the axis. cylinder_center gives the point (0,0,z) and constant_radius
  recovers x²+y². separate_shells excludes a tangent path from (1,0,0)
  to (2,0,0).

This proves containment. It does not assert that the reachable set is a
whole surface or relatively open, establish existence of a principal
chart or straightness, exclude the spherical case, or verify the full
classification.

## VPS replay

Use Linux x86_64, Elan, Git and Python 3.9+. Allow for compilation from
source. The recorded Lean version string is platform specific.

```bash
set -euo pipefail
git clone -b rlt-monoclinic-002g https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-002g
cd evans-002g/rlt/monoclinic-002g
elan toolchain install "$(cat lean-toolchain)"
bash accept.sh
git status --short
```

Expect 23 declarations and three rejected mutations, then a clean tree.
The script verifies predecessor and current evidence hashes, builds the
package, checks pinned git dependencies and re-elaborates Surfaces.lean
with warnings fatal. The axiom allowlist is propext, Classical.choice
and Quot.sound. The audit compares results.json and axioms.txt byte for
byte. Negative controls alter the radius calculation, shift the cylinder
axis and assert separation of a point from itself. To regenerate evidence
in a disposable checkout run lake build Surfaces and python3 audit.py --record.
