# 001F | What Evans can use

[Roadmap](ROADMAP.md) · [Lean source](Evans.lean) · [Axiom report](axioms.txt) · [Exact cases](submission/evidence/mechanics.json) · [RLT-RV assessment](assessment.json)

## Lean contribution

Five lemmas compile with Lean 4.19.0 using Init alone. From this directory
run `lean Evans.lean`. The main target is **Evans.P_forces** for the P row
of 05_frame.tex 291–313. Index 2 means the third coordinate. Both horizontal
vectors can depend on height, without a unit or angle restriction. Their
two projectors (dyads for general vectors) and full mixed stress each have
zero divergence. At any fixed point the only derivative inputs for this
result are that horizontal derivatives of height profiles vanish and the
vertical derivative of zero vanishes. The proof first reduces the divergence
to the gradient of the normal entry (plane_pressure), then kills that
entry by tangency (plane_zero). A control changes the second vector's
vanishing component to index 1. Lean rejects the resulting proof.

The other two lemmas prove polarisation and the component divergence
formula given the scalar product rule and elementary algebra. No added
axioms or proof holes. The compiler reports at most propext and Quot.sound.
These are conditional results over abstract scalar operations. Instantiating
the derivative rules with Mathlib real partials for smooth data remains
NOT_RUN after cache access returned HTTP 403. No Lean proof of the curl
classification, formal comparison with Evans's declarations, or external
kernel replay is claimed. See 001D for the uncompiled full target templates.

## Mechanics and controls

Source locations use paper/sections at ad1b2a08ae97b99386fe137b9d7bff0e97853fe7.
All lengths use consistent dimensionless coordinates. Smooth maps and
profiles, regular local charts, det F=1, zero body force and 0<q²<1 are
assumed. Keep the law fixed in space and allow its own pressure.

* 02b_classification.tex 7–37. In physical bases the gradient is the
  coordinate Jacobian multiplied on the left by current scale factors and
  on the right by inverse reference scale factors. An angular increment
  contributes radius times angle. F0 gives its constant matrix, F1 and F2
  have unit determinant and F3 gives A(kb−δa). F4 uses the radial derivative
  and two equal tangential stretches r/R in Q-transported axes. Multiplying
  by det Q yields +1 for either orientation. F5 gives Aᵣ²ME (symbol A
  in code, r in its logarithm denotes the fixed reference scale).
  Wrong-volume examples give 2. Signed cases, F3's zero triple and F5's
  affine overlap are separate checks.
* Table 10 in 001D order. Twelve exact synthetic points use q=3/5 and
  its complementary sine 4/5. The transported cross product recovers
  (4/5)F⁻ᵀm for reference face normal m. F0 uses uniform shear, principal
  planes or double stretch. Its rigid rows use identity. F1 sends X-layers
  to cylinders, F2 sends cylinders to planes, F3 preserves cylinders.
  F5 with shear sends a radial unit vector to eᵣ+eθ while the face normal
  stays radial. Q remains horizontal. At zero shear R is also possible.
  Each point checks all eight stress channels for the required splitting
  except uniform, where constancy suffices. The recorded example stress
  uses W=y₁+y₄+y₈+y₉y₆. Frozen force values assume constant components
  in moving axes and omit any profile derivative.
* Row 11 is an exclusion. For F4, (r/R)³=ε+C₀/R³ has derivative
  −3C₀/R⁴. Thus t=(r/R)² varies for C₀≠0 and I₁=t⁻²+2t has regular
  levels away from t=1. By the regular-layer proposition a parallel
  tangent Gram frame would require zero Gaussian curvature. The sphere
  has curvature 1/r². This uses the manuscript's regular-layer result
  (04_families.tex 72–89). Rigid members return to F0.
* 04_families.tex 388–410. In the plane and shell cases tangency and
  block preservation keep every weighted sum of channels block diagonal.
  All coefficients depend only on the transverse label. Differentiation
  gives p=Tₙₙ on planes and p=Tᵣᵣ+∫(Tᵣᵣ−Tθθ)dr/r on cylinders.
  For Q all polar coefficients are constant. The local potential is
  (Tᵣᵣ−Tθθ)log r+2Tᵣθ θ with period 4πTᵣθ. Omitting the 2 leaves
  a residual 1/r at unit mixed entry.
* Two inadmissible extensions have explicit witnesses. In rigid Q take
  N₁=eᵣ, N₂=z eᵣ+√(1−z²)eθ on 0<z<1. W=y₉y₄ yields curl
  (4z/r)eθ. In F5 take Aᵣ=K=1, M=2, E=1/2 and attempt R with
  N₁=EΘ, N₂=R EΘ+√(1−R²)E_Z on 0<R<1. For W=y₁y₉ the stress
  is 2r²B. Since Bᵣθ=1, the angular force is 8r and axial curl is 16.
  Each witness excludes that particular choice. Neither proves general
  necessity.

## Evidence and replay

RLT-RV d432ab1b250b84db3f0033a0c0691091ea18a1a0 executes alternate.py
using direct Cartesian derivatives on the pinned cases in requirements.json.
Both requirements returned VERIFIED_PASS. That label applies only to these
two command checks. One author wrote both methods. Independent human review
and VPS replay remain NOT_RUN. The matrix integrity column is NOT_CHECKED
for engine checks. File integrity is checked separately with SHA-256.
No physical measurements were used. Physical validation is UNSUPPORTED.

On Linux with Git, Bash, GNU coreutils, Python 3.12, venv and elan installed,
run in a fresh directory with network access.

```bash
set -eu
git clone -b rlt-monoclinic-001f https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git source
python3.12 -m venv env
. env/bin/activate
python3 -m pip install sympy==1.14.0 mpmath==1.3.0
elan toolchain install leanprover/lean4:v4.19.0
cd source
bash rlt/monoclinic-001f/accept.sh
git status --short
```

Expect PASS 001F scoped replay and clean status. The script checks the
001D manifest, compiles Lean with warnings fatal, compares the axiom
report, runs the negative control and compares regenerated symbolic data
and the fresh RLT-RV matrix. package.py regenerates native inputs in a
scratch checkout. The predecessor and upstream sources are unchanged.
