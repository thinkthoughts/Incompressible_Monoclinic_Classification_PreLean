# RLT-MONOCLINIC-002B | Pressure and curl in Lean

Starting point is 002A at 98bcf2c6cbd7c1ddbca733575af4439e107b765a.
The target is the local potential test in paper/sections/02_foundations.tex
and its three uses in paper/sections/05_frame.tex (24.1–24.2).

## Results and hypotheses

* B1. PressureOn means the Fréchet derivative of p is the work covector of F
  at each point. pressure_iff identifies this with differentiability and
  the Cartesian gradient equation. pressure_balance recovers 002A BalanceAt
  for F = divT T given ForceAt T x (divT T x). This last certificate matters
  because total derivatives alone do not prove that stress partials exist.
* B2. pressure_closed needs an open domain and differentiable work.
  curl_iff_symm converts the three Cartesian equations to symmetry on all
  displacement pairs. Symmetry of second derivatives gives necessity.
* B3. pressure_test assumes open convex U and C¹ work on U. For nonempty U
  choose c in U. Integrate work at c+t(x−c) on displacement x−c from 0 to 1.
  Symmetry makes the endpoint derivative of this integrand equal to the
  time derivative of t times the work covector. A compact closed neighborhood
  times [0,1] bounds the derivative for differentiation under the integral.
  The fundamental theorem yields work at x. The empty case is vacuous.
  round_test uses the L² norm explicitly since the default Pi norm is sup.
* B4. pressure_unique gives one additive constant on an open preconnected
  domain. It requires neither convexity nor a derivative of the force.
* B5. three_dyads applies the test with separate C¹ work hypotheses for the
  divergences of D(a), D(b), D(a+b). The diagonal is unnormalized. No angle
  condition enters this step. The theorem concerns divT values. For classical
  stress balance also supply the B1 stress derivative certificates.
* B6. On the complement of the third axis, (-y,x,0)/(x²+y²) has C¹ work
  and zero curl. local_vortex gives a pressure near every point.
  vortex_no_pressure rules out a global one because along four successive
  square edges its derivative would be 1/(1+t²)>0. Openness alone fails.
  This does not establish convexity as necessary.
* B7. results.json records Lean declarations and rejected mutations.
  axioms.txt records the axiom dependencies. The audit re-elaborates all
  002B sources together with warnings fatal and permits only propext,
  Classical.choice and Quot.sound. It checks the locked git dependencies.

This stage leaves the constitutive reduction, angle change of basis,
classification, and independent kernel replay outside its claims.

## VPS replay

Use Linux x86_64 with Git, Python 3.9+, Elan and network access for Lake.
Allow time for a source build if no Mathlib cache is installed.

```bash
set -euo pipefail
git clone --branch rlt-monoclinic-002b https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-002b
cd evans-002b/rlt/monoclinic-002b
elan toolchain install "$(cat lean-toolchain)"
bash accept.sh
git status --short
```

Expect 25 declarations and three rejected mutations, then a clean tree.
The script compares regenerated evidence byte for byte. For intentional
regeneration in a disposable checkout run lake build Pressure followed
by python3 audit.py --record. The Lean version string is platform specific.
