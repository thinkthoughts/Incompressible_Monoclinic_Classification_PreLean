# RLT-MONOCLINIC-002D | Plane, polar and cylindrical tests

Parent 15c61474c44cbe0e8c7f8635c14c264bdda5d599. See Families.lean and
paper/sections/05_frame.tex, especially the polar force calculation
and the P, Q and R frames. The results establish sufficient Cartesian
curl-divergence tests in the displayed coordinates. They do not classify
all solutions or establish constitutive equivalence.

## Results

All three basis theorems use 002C BasisTests. This includes existence of
the stress derivatives used in divergence and all first coordinate
partials of the force. By 002C these tests extend to constant rotations.

* P. plane_basis upgrades the 002A zero forces to BasisTests on all space
  for two arbitrary height profiles tangent to the horizontal planes.
  No height derivative of a tangential component enters divergence.
* Q. Write t=x²+y². On t>0, polar p q is p eᵣ + q eθ for constants p,q.
  polar_force gives the force with radial coefficient (p²−q²)/r and
  circumferential coefficient 2pq/r. polar_basis proves the three tests.
  polar_mixed and polar_diagonal give twice the 002B vortex. For that
  diagonal, polar_local gives a pressure on a ball around every point
  while polar_obstruction rules out one pressure on the whole axis
  complement. The proof uses the 002B square obstruction.
* R. cylinder f g is f(t)eθ + g(t)e_z. cylinder_basis allows two such
  fields with all four profiles differentiable on the positive half-line.
  In particular the pitches can vary between shells. shell_force gives
  −B(t)²(x,y,0) for B=f/√t, hence the force points inward or vanishes.
  SmoothPos means differentiability at each positive argument only.
  Unit length and mutual orthogonality are unnecessary for these tests.
  For an orthonormal pair one can take (f,g), (−g,f) with f²+g²=1.

spin_jet differentiates the Cartesian components along each coordinate.
spin_force uses the 002A product rule. spin_test differentiates the force
on the open domain and uses t B′+B=0 for its angular coefficient in
the unnormalized basis (−y,x,0). axis_excluded records the singular set.
No extension across the axis or global cylindrical pressure is claimed.

## VPS replay

Use Linux x86_64 with Git, Elan and Python 3.9+ and allow for a Mathlib
source build. The recorded Lean version string is platform specific.

```bash
set -euo pipefail
git clone --branch rlt-monoclinic-002d https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-002d
cd evans-002d/rlt/monoclinic-002d
elan toolchain install "$(cat lean-toolchain)"
bash accept.sh
git status --short
```

Expect 16 declarations and three rejected mutations, then a clean tree.
The script verifies 002A–D evidence hashes, checks git dependencies and
re-elaborates Families.lean with warnings fatal. The audit permits only
propext, Classical.choice and Quot.sound. It compares axioms.txt and
results.json byte for byte. The negative controls alter the radial force
coefficient, the curl sign and the diagonal factor. For regeneration in
a disposable copy run lake build Families and python3 audit.py --record.
