# RLT-MONOCLINIC-002C | Constant-angle frame in Lean

This extends 002B commit 57bcda468d2678cd3f6fef3c7cba9f36cef37f4c.
The target is “An orthonormal pair in the same plane” in
paper/sections/05_frame.tex. See Frame.lean, especially pressure_rotations.

## What the proof establishes

* On an open set, Test requires the stress partials entering divergence,
  all coordinate partials of divergence, and zero Cartesian curl of divergence.
  Test.combine proves closure under constant linear combinations. Openness
  gives a neighborhood where the divergence identity can be differentiated.
* triple_basis obtains the mixed tensor by subtracting both dyads from
  the full diagonal dyad. dyad_expand uses the coefficient ab on the
  symmetric sum. basis_directions gives every constant linear combination.
* frame_change passes between (u, qu+sv) and (u,v) for real constants
  q,s with s nonzero. raw_tests isolates the curl equations under explicit
  regularity hypotheses. rotations proves the converse using 0, π/2, π/4.
* For unit u,w with dot product q, gram verifies that (w−qu)/s is unit
  and perpendicular to u when s²=1−q² and s≠0. evans_frame chooses the
  positive square root for q²<1. The algebra also covers q=0.
* pressure_rotations connects all three original pressure equations to
  the rotated tests on an open convex domain. It requires Regular and C¹
  work for the three original divergences. The algebra does not need unit
  lengths. The geometric interpretation uses the hypotheses of gram.
* collapsed_frame shows why s=0 cannot be included in the general algebra.
  Both input arrows are e₁. With transverse field (0,x₁²,0), the mixed
  divergence is (0,2x₁,0) and its third curl component is 2. This transverse
  field is a counterexample for unrestricted fields, not a unit frame.

Spatially varying rotations, constitutive equivalence and the full
classification theorem are outside this result.

## VPS replay

On Linux x86_64 with Elan, Git and Python 3.9+ installed, run

```bash
set -euo pipefail
git clone -b rlt-monoclinic-002c https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-002c
cd evans-002c/rlt/monoclinic-002c
elan toolchain install "$(cat lean-toolchain)"
bash accept.sh
git status --short
```

Allow time for a Mathlib source build. The script checks both predecessor
manifests, builds the package, re-elaborates Frame.lean with warnings fatal,
checks axiom dependencies against propext, Classical.choice and Quot.sound,
and compares axioms.txt and results.json byte for byte. The Lean version
string is platform specific. Expect 14 declarations and rejection of three
mutations (mixed coefficient, Gram normalization and shear force), then
a clean tree. To regenerate evidence in a disposable copy after building,
run python3 audit.py --record.
