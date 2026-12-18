# A moving-frame proof of spherical exclusion

[**Read the two-page note (PDF)**](../monoclinic-002i/Spherical-exclusion.pdf) · [Lean theorem](../monoclinic-002i/Review.lean#L67) · [Source manuscript, Appendix A](../../paper/appendices/A.tex#L36)

This companion to John A. Evans's *Universal Deformations of Incompressible Monoclinic Solids* examines one local obstruction. Can a smooth rotation of a tangent frame on concentric spheres make all three required stress divergences local gradients?

**No.** The real moving-frame argument differentiates the two trace-free stress equations and uses the commutator of the marked directions. It reaches a contradiction on an open patch. The argument needs no global choice of frame, and it avoids the stereographic factorization step in Appendix A.

## What to review

1. **The pressure statement.** [`appendix_A`](../monoclinic-002i/Review.lean#L67) uses the ordinary outward unit normal on a nonempty open subset of three-dimensional Euclidean space avoiding a fixed center. It assumes smooth marked fields and resolution of the identity by their dyads and the normal dyad. [`orthogonal_marks`](../monoclinic-002h/Exclusion.lean#L425) derives orthonormality. The three dyads use the two marks and their **unnormalized sum**. The pressure for each may be local.
2. **The geometric calculation.** [`balance_rates`](../monoclinic-002h/Exclusion.lean#L345) derives the stress equations. [`no_round`](../monoclinic-002h/Exclusion.lean#L396) combines them with curvature compatibility. [`spherical_pressure_exclusion`](../monoclinic-002h/Exclusion.lean#L580) gives the radial result without a principal chart.
3. **The extension on page two.** The cancellation works for either sign of constant nonzero Gaussian curvature. Lean checks [the signed algebra](../monoclinic-002i/Review.lean#L9). The full intrinsic extension is a mathematical argument in the note and remains outside this formal release.

The main question for review is whether this proof would simplify the spherical exclusion step in Appendix A. The separate polyanalytic lemma still has other uses in the manuscript. No claim of priority is made.

## Scope of the Lean development

| Stage | Result | Audited declarations |
|---|---|---:|
| [002A](../monoclinic-002a/) | Cartesian stress divergence | 18 |
| [002B](../monoclinic-002b/) | Local pressure and curl | 25 |
| [002C](../monoclinic-002c/) | Constant-angle frame change | 14 |
| [002D](../monoclinic-002d/) | Plane, polar and cylindrical tests | 16 |
| [002E](../monoclinic-002e/) | Straight-normal offsets | 24 |
| [002F](../monoclinic-002f/) | Principal curvature constraints | 26 |
| [002G](../monoclinic-002g/) | Containment in a model surface | 23 |
| [002H](../monoclinic-002h/) | Spherical exclusion | 37 |
| [002I](../monoclinic-002i/) | Outward normal and signed elimination | 7 |
| | **Total** | **190** |

The broader [plane-or-cylinder result](../monoclinic-002h/Exclusion.lean#L481) assumes straight normals, a differentiable principal chart and smooth marks. It proves containment for points joined by tangent paths. Establishing those hypotheses in general and verifying the full classification remain open.

## Evidence and replay

The frozen [002I commit](https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean/tree/33a481ee7f978968c83fe0db9c82b553905501b8) includes the source, SHA-256 manifests, axiom reports and machine-readable results. The recorded audits cover 190 Lean declarations and 27 rejected proof mutations. [The coordinate check](../monoclinic-002i/check.py) adds 21 exact symbolic checks including four controls. The work was AI-assisted. A fresh clone passed on the development machine using cached dependencies. External peer review and replay on a separate machine are pending.

On Linux x86_64 with Git, Elan and Python 3.10+ with venv, use a new directory and allow time for Mathlib compilation.

```bash
set -euo pipefail
git clone -b rlt-monoclinic-outreach https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-review
cd evans-review
python3 -m venv ../evans-env
source ../evans-env/bin/activate
python3 -m pip install sympy==1.14.0
elan toolchain install leanprover/lean4:v4.19.0
bash rlt/evans/replay.sh
```

The [wrapper](replay.sh) prints its temporary directory, saves replay.log there and leaves the caller's checkout untouched. By default it verifies all nine manifests, builds the imported Lean libraries and reruns 002I's audit and symbolic checks. Use `bash rlt/evans/replay.sh --all` instead to replay each stage's own acceptance script at its original commit, sharing one dependency directory. Keep the log before removing the temporary directory.
