# RLT-MONOCLINIC-002A | Cartesian identities in Lean

**PASS** for 13 library theorems, five example theorems and three rejected
proof mutations on Lean 4.19.0 and Mathlib c44e0c8ee63ca166450922a373c7409c5d26b00b.
This independent development starts at 001F commit
5d48ce4b09c7439bac19e8789583754f078e56d2. It does not import the
abstract 001F operators or assume their derivative laws.

## What is proved

Open [Cartesian.lean](Cartesian.lean) in namespace Evans.Cartesian.
The current body uses Cartesian triples Fin 3 → ℝ with coordinates 0,1,2.
All fields are defined on the whole coordinate space. Pointwise hypotheses
refer to the indicated point. Restriction and gluing on open sets are future work.

| Declaration | Content | Manuscript correspondence |
|---|---|---|
| line_self, partials_of_differentiableAt | Coordinate replacement recovers the point and Fréchet differentiability supplies the required real line derivatives | 02_foundations.tex 215ff |
| outer_partial, outer_force, dyad_force | Div(a⊗b) = (b·∇)a + (div b)a. Taking b=a requires no unit length | 001B B2 and 05_frame.tex 37–49 |
| polarisation, mixed_force | D(a+b) = D(a)+D(b)+S(a,b) and the force of the full symmetric sum | 05_frame.tex 37–71 |
| height_transverse, layer_force, plane_pressure, plane_zero | A height-only stress contributes only the derivative of column 2. Zero tangential entries in that column give pressure T₂₂ if its derivative exists. A zero column gives zero force | 04_families.tex 392–394 |
| P_forces, P_tests | Horizontal profiles u(z), v(z) give all three zero forces and hence all three zero curl-divergences | P sufficiency in 05_frame.tex 291–313 |

Source references use paper/sections at ad1b2a08ae97b99386fe137b9d7bff0e97853fe7.
The P result includes arbitrary height turns because the only assumptions
are u₂=v₂=0. Horizontal derivatives hold height fixed and the differentiated
vertical column vanishes identically. No vertical derivative of a varying
tangential entry is needed. The theorem checks the three equations and
does not construct an orthonormal frame or classify solutions.

Mathlib's total derivative can return zero when a derivative does not exist.
ForceAt includes HasDerivAt witnesses for every differentiated stress entry.
BalanceAt also includes the pressure partials. P_tests first establishes
identically zero forces, so the curl differentiates constant functions.

## Tests and trust boundary

[Checks.lean](Checks.lean) verifies a(x)=(x₀,0,0), its partial derivatives
and first force component 2x₀. At x₀=1 the advection term alone is insufficient.
It also checks pressure p=x₂ for T=x₂I and the sign of curl(0,x₀,0).
[Audit](audit.py) re-elaborates both files together with warnings fatal,
prints each theorem's [axioms](axioms.txt), checks the dependency revisions
and rejects unexpected axioms. The allowed standard axioms are propext,
Classical.choice and Quot.sound. The three controls change a tangency
hypothesis, duplicate a mixed dyad or omit the divergence contribution.
Each altered proof must fail elaboration. See [results](results.json).
Mutation rejection tests the proof scripts. It does not establish the
negation of every mutated proposition.

This is Lean kernel checking with imported Mathlib dependencies. Independent
kernel replay and second-machine verification remain NOT_RUN. No claim
about the complete classification or Evans's own formalization follows.

## Replay from a fresh Linux x86-64 checkout

Use Git, Bash, GNU coreutils, Python 3.10+, elan and network access.
The first source build took about 53 minutes here on two CPU cores.
Allow time and disk for Lean, Git dependencies and Mathlib build products.

```bash
set -eu
git clone -b rlt-monoclinic-002a https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git source
cd source/rlt/monoclinic-002a
elan toolchain install leanprover/lean4:v4.19.0
bash accept.sh
git status --short
```

Expect PASS for 18 declarations and 3 rejected mutations and a clean tree.
The script disables automatic Mathlib cache downloads on dependency update.
The source build was used because the binary cache returned HTTP 403.
With dependencies in place, rerun the same script to reuse compiled modules.
The audit still checks the development from source. The recorded Lean version
string is platform specific. For evidence regeneration in a disposable copy
run lake build Cartesian followed by python3 audit.py --record.

## Next boundary

002B should formalize the pressure/curl implications under explicit
regularity and domain assumptions. 002C concerns the constant-angle change
of basis. 002D can reuse P_tests and address polar and cylindrical frames.
Independent kernel checks and the comparison with a public Evans release
remain separate tasks.
