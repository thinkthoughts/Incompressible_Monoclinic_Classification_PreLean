# RLT-MONOCLINIC-001B — report and VPS replay

**PASS B1–B10 within the stated scope.** See [derivations](derivations.md),
[assumptions](assumptions.tsv) and [individual records](results.json).
The oblique example has nonzero force. The perpendicular example proves
the third geometric test can add information. Varying the opening invalidates
the constant-coefficient argument. A nonzero period prevents global pressure.

Verified all 99 predecessor manifest entries at eb9692f341146601b011d0d378c03b9cd9dd2875
before deriving. The handoff and manuscript were available. The independent
commit **fe7aba00b289aee80bb0fc8f00aa31a4cf0684eb** is the reconciliation
boundary. I opened the three implementations only afterwards. Source and
isolated replay baseline is ad1b2a08ae97b99386fe137b9d7bff0e97853fe7.

## Reconciliation

All three runs PASS with assertions enabled. [Upstream records](upstream.json)
include inputs, commands relative to the baseline root and captured output.

* research/check_force.py lines 21–51 agrees with B1 and B5's product rule.
  At the centre w and ∇w vanish, Hess w=ggᵀ, leaving curl(T∇w)=g×Tg.
  For dependence on x alone the curl is (0,−T₃₁″,T₂₁″), exactly the sign
  in B9 after scaling x=ℓr. Its varying-angle example tests a different
  field and weighted coupling, so its linear successes coexist with B9.
* verification/E/check_geometry.py lines 10–14 uses dn n+tr(dn)n,
  precisely B2 with Jacobian columns as derivative directions. It checks
  a specialised substitution and takes the product rule as input.
* verification/atlas/check_forces.py lines 6–20 gives B7 at (R,0) with
  rr=A², tt=B², rt=AB, zero slopes and axial terms. Its target becomes
  ((A²−B²)/R,2AB/R,0), also giving B10's tangential force.
  Lines 25–29 and research/check_force.py line 46 use qS, consistent with
  B3 and B6. At q=0 this stress disappears while the geometric S survives.

**Disagreements.** None found in overlapping formulas. One qualification
to the handoff's length wording is that q=−1/2 gives a unit diagonal.
**Open question.** Does B8 admit an oblique witness? B8 settles only q=0.
These programs do not independently establish the potential converse, all-turn
equivalence, period obstruction or the specific B8–B9 examples.
Lemma 24.1 proof, 001C and full classification verification remain NOT_RUN.

## Acceptance and replay

On a Linux VPS with Git, GNU coreutils, Bash and Python 3.12 with venv
(recorded 3.12.14), run in a fresh directory with repository access.

```bash
set -eu
git clone -b rlt-monoclinic-001b https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git source
python3.12 -m venv venv
. venv/bin/activate
python3 -m pip install sympy==1.14.0 mpmath==1.3.0
cd source
bash rlt/monoclinic-001b/accept.sh
git status --short
```

Expect the final PASS line and clean status. The manifest covers independent
inputs and outputs plus reconciliation and replay files. Written PASS means
the named section supplies the requested argument under the registered
assumptions, assessed by the author. Null execution fields indicate written
work. Its hash covers the section from its level-two heading through the
byte before the next heading or EOF. Replay checks integrity only for prose.
Computational PASS requires zero exit and matched output (combined stdout
and stderr, SHA-256). Independent residuals compare with exact targets,
including nonzero witnesses. B4 computes the forward identity only.
Replay ignores timing differences. A failed assertion or mismatch fails
acceptance. Missing support is UNSUPPORTED, expired runs TIMEOUT, unavailable
prerequisites BLOCKED and unattempted work NOT_RUN.
