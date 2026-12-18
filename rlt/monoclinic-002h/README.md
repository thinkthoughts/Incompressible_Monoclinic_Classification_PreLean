# RLT-MONOCLINIC-002H | Spherical exclusion

Parent fd9886395e819163098141167ec18f6e86da957a. The target is
“Spherical normal exclusion” in paper/appendices/A.tex and its use in
paper/sections/06_geometry.tex. Exclusion.lean gives an independent
real moving-frame proof. It bypasses the stereographic factorization
argument and makes no claim about the separate polyanalytic lemma.

## Two results

* spherical_pressure_exclusion rules out simultaneous local pressures
  for D(u), D(v), D(u+v) on a nonempty open Cartesian domain. The marked
  fields u,v are smooth (ContDiffOn of order infinity). The unit normal n
  and a nowhere-zero signed radius ρ are differentiable, with
  ρ(x)n(x)=x−center. CompleteOn requires the three dyads to sum to I.
  Matrix inversion gives orthonormality. A local pressure is a scalar
  with the required Fréchet derivative on an open neighborhood of each
  point. No global pressure, principal chart or straightness is assumed
  in this result. radial_exclusion gives the curl-test version.
* plane_or_cylinder narrows 002G's conclusion under Geometry plus smooth
  u,v. It uses the 002E straight-normal equilibrium hypotheses and the
  002F differentiable principal chart. zero_product proves ab=0 at every
  point. Indeed if ab were nonzero at one point, continuity and 002F
  would force equal nonzero curvatures on an open neighborhood. There
  the marked directions are principal as well. The resulting contradiction
  leaves plane or circular cylinder containment for the tangent-path set.
  No coverage, existence of charts, necessity of straightness or full
  classification is claimed.

## Proof map

Write X,Y for differentiation along u,v, A = v·Dᵤu and B = v·Dᵥu.
For a round patch take Dᵤn = −ku, Dᵥn = −kv with k nonzero.
The radial case follows by differentiating ρn = x−center, giving
k = −1/ρ. Put K = k²/2. Its tangential derivatives vanish by 002E's
normal divergence identity. The sign and factor in K matter.

The metric derivative rule and Cartesian product rule give the forces
B u + A v + k n and −2A u + 2B v for D(u) and the mixed dyad.
Closedness and the derivative commutator give

    XA − YB = −2AB
    XB + YA = A² − B²
    XB − YA = −A² − B² − k²
    [X,Y] = −A X − B Y.

Set C = XA + AB. Then YA = A²+K, XB = −B²−K and YB = C+AB.
Applying the commutator to A,B gives

    XC = −4BC + 2AK
    YC =  4AC + 2BK.

Applying it to C gives 2C² + 2K(A²+B²) − K² = 0. Differentiating
this constraint in the two directions and eliminating the mixed terms
gives

    (A²+B²)(4C² + K(A²+B²+K)) = 0.

Positivity of K forces A=B=0 on the patch, contradicting YA=A²+K.
flat_control checks a constant plane frame satisfying equilibrium with
both curvatures zero. The proof does not exclude the zero-curvature case.

## VPS replay

Use Linux x86_64 with Git, Elan and Python 3.9+. Allow for a Mathlib
source build. The Lean version string is platform specific.

```bash
set -euo pipefail
git clone -b rlt-monoclinic-002h https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-002h
cd evans-002h/rlt/monoclinic-002h
elan toolchain install "$(cat lean-toolchain)"
bash accept.sh
git status --short
```

Expect 37 declarations, three rejected mutations and a clean tree.
The script verifies evidence hashes for 002A through 002H and checks
locked git dependencies. The audit re-elaborates Exclusion.lean with
warnings fatal and compares results.json and axioms.txt byte for byte.
Only propext, Classical.choice and Quot.sound are permitted. Controls
alter the XC coefficient, invariant coefficient and curvature sign.
For regeneration in a disposable copy, build Exclusion with Lake and
run python3 audit.py --record.
