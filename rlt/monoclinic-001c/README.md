# RLT-MONOCLINIC-001C | Appendix L review

**PASS for tracing all three questions.** The [independent trace](TRACE.md)
gives the reasoning and precise manuscript locations. The [review register](review.tsv)
separates this verdict from proof obligations. No contradiction was identified.
The full classification and 001D are NOT_RUN.

Verified 001B at aaa5d4e9fa5945159831e5fe479dc4aa2ba3d0ab before branching.
Reconciliation begins after **9c2e0b9db295954eb2a880ecea5eddb0c38d6ad4**.
The independent work used the manuscript and register. The preceding 001B
replay involved the three earlier programs for forces and geometry.
The checks below use isolated copies from ad1b2a08ae97b99386fe137b9d7bff0e97853fe7.

## Findings and reconciliation

**C1.** Equal-stretch sheets can turn with height. For a simple axis tangent
to the plane the varying tilt is obstructed. In verification/atlas/assessor_fibre.py
81–108 both eliminations retain their degrees and have unit coefficient gcds.
The endpoint factors match the independent calculation. The unit over Q
corresponds to integer gcd 4. Smoothness and the submersion argument are
essential when discarding exceptional levels.

An additional case traced after the freeze is the normal simple axis
(04_families.tex 136–151). When c≠0, closure gives directional derivatives
dφ=0 and Zφ=−s/(2r). Commuting them yields −s²/(2r²)=0, leaving radial
dependence only. For c=0 the exclusion relies on the meridian theorem
(B.tex 94ff). Under the full stress test, using both quarter turns would
put both unit components in the intersection of the spans of {1,r⁻²}
and {r,r⁻¹}. Multiplication by r² gives independent polynomial powers,
so both would vanish. This supplement is outside the frozen checks.

**C2.** No drift survives either pressure type under Appendix D's inputs.
In verification/C the fixed-center modular lower bound in verify_rotation_center.py
is complemented by audit_moving_center.py, which gives rank 106 and tangent
minor −29081195392/17001877763. The latter obstructs both components of
center velocity. verify_leaf_obstructions.py checks polynomial mode and
meridian obstructions. affine_radial_certificate.py uses stored polynomial
minors and recomputes exceptional integer determinants. We compare its
regenerated JSON with the pinned file. The stored polynomial minors themselves
were not regenerated. verify_radial_rotation.py 24–37 supplies a Bézout
identity agreeing with the independent monic gcd. Jet separation and the
passage to smooth fields remain written inputs.

**C3.** The manuscript retains the incoming component and distinguishes
the reading w from its normal velocity. Verification directories follow
calculation labels. N/positive.py fixes (−2,−8) and slots 0,8 for Appendix I.
O/derive.py includes slots 17 and 23, O/motion.py handles the delayed
pencil and O/compare.py checks 23 normal rows for Appendix J. U/solve.py
112–139 checks the rank-two columns used in K, including the −p/2 entry.
U/verify.py 193–207 tests the opposite velocity and separation determinant.
These local checks agree with the trace. They do not establish transport
of multiplicities, branch descent or the valuation estimate. Independent
proof of those transitions remains **UNSUPPORTED**. Projected crossings
provide no substitute. No result here changes the upstream review register.

## Exact VPS replay

Use a fresh directory on Linux with Git, Bash, GNU coreutils, g++ with
C++17, Python 3.12 and venv. The temporary filesystem must allow execution
of the two compiled U certificates.

```bash
set -eu
git clone -b rlt-monoclinic-001c https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git source
python3.12 -m venv env
. env/bin/activate
python3 -m pip install sympy==1.14.0 mpmath==1.3.0
cd source
bash rlt/monoclinic-001c/accept.sh
git status --short
```

Expect PASS 001C evidence replay and clean status. The script replays
001B in its own worktree, checks the freeze and both manifests, then runs
independent.py here and each selected upstream driver in a fresh copy of
its verification subdirectory. results.json stores commands, versions,
wall seconds, combined output and SHA-256. PASS requires successful exits
and matching outputs, excluding elapsed times. Written PASS records a
completed author review with cited dependencies. Replay checks prose
integrity only. This is a targeted selection, not an all-groups replay.
