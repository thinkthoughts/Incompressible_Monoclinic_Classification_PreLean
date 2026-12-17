# Correspondence contract

All manuscript paths below are relative to paper/sections at
ad1b2a08ae97b99386fe137b9d7bff0e97853fe7. The literal TeX, line ranges,
printed addresses, hashes and expanded rows are in freeze.json.
Targets.lean gives abstract proposition signatures. Quantify over every
geometric instance satisfying the interpretations below. Arbitrary values
of these structures have no asserted mathematical properties. Concrete
definitions, nonvacuity, equivalence of encodings and proofs remain open.

## Common material data

02_foundations.tex 8–19, 73–117, 119–133, 215ff, 274–304, 318–343.
Use oriented Euclidean 3-space, smooth = C∞. Ball packages an open current
ball D with its reference preimage under a fixed smooth local placement
Ξ with smooth inverse, F=DΞ, det F=+1. Fix two labelled smooth reference
lines with local unit representatives Nᵢ. Require 0<q²<1 pointwise,
q=N₁·N₂. Sign changes preserve the readings. The labels remain distinct.
The opening can vary, and current orthogonality is allowed. At x=Ξ(X)
put aᵢ=FNᵢ, B=FFᵀ, C=FᵀF. Use S(a,b)=a⊗b+b⊗a and D(a)=a⊗a
(the argument distinguishes D from the ball).

| j | reading Iⱼ | elastic channel Tⱼ |
|---|---|---|
|1|tr B|2B|
|2|tr B⁻¹|−2B⁻¹|
|4,6|aᵢ·aᵢ for i=1,2 respectively|2D(aᵢ)|
|5,7|aᵢ·Baᵢ for i=1,2 respectively|2S(aᵢ,Baᵢ)|
|8|q(a₁·a₂)|qS(a₁,a₂)|
|9|q²|0|

Law D ranges over open sets containing I(D) and smooth real functions W
on them in eight independent arguments in the listed order. Use one W
throughout D with no extra X dependence. No stability, ellipticity or
stress-free condition. Put T_W=Σⱼ Wⱼ(I)Tⱼ, differentiating W in its
arguments before spatial differentiation. I₉ can affect coefficients.
Balance means ∀x∈D, ∂ⱼ(T_W)ᵢⱼ=∂ᵢp in Cartesian coordinates, zero
body force. Pressure is a scalar field on D, unique up to a constant.
A differentiable solution has smooth gradient here. Tractions may change.
The quantifier order is fixed specimen and ball, then ∀W ∃p_W ∀x.
No common pressure, pointwise law selection or law-dependent shrinking.
The curl test uses the right-handed curl of this divergence. Its converse
on D uses the Poincaré lemma. Global periods are outside scope.

## 11.2 | fortyfour | p. 31

02a_fortyfour.tex 5–28. Laws44 fixes experiment i to the zero-based
entry of freeze.json laws, each record (m,c) denoting (c·y)^m/m!.
Table 6 gives 7 linear, 19 quadratic and 18 cubic laws, including Z₃²/2
and no Z₃ cube. The direct implication restricts W to this fixed list.
The reverse must recover every W, including at critical levels, with
variable reference angle allowed. Minimality is unclaimed. The proposed
path cubic → centredForms, halfCircle → fiveReadings → turningColumn →
planeForces → laws44 uses neither the isotropic import nor the atlas.

## Section 12 | sec:maps | p. 35

02b_classification.tex 7–37. Imported uses an unmarked smooth positive
isochoric local diffeomorphism, restricted to sufficiently small current
balls, and smooth homogeneous isotropic W=w(y₁,y₂). The same pressure
order and zero body force apply. localFamilies means locally represented
by one of Table 7's F0–F5, including smooth Cartesian extensions. Fixed
Euclidean coordinate choices in both bodies are allowed. The implication
to membership restricts candidates. The converse balances the isotropic
subclass only. The import adds no preferred lines.

The companion PDF at the pinned revision in README matches citation
iso (paper/references.tex 16). Definition 9.1 pp. 29–30, (8.2) p. 29
and Theorem 10.1 with Table 11 p. 34 give the incompressible clause.
At det F=1 the second invariant is tr B⁻¹ and the effective elastic split
is 2(w₁B−w₂B⁻¹). The multiplier can absorb a spherical term. If comparing
with the C³ energy version, smooth universality includes the six polynomial
laws of Table 9 p. 32. Theorem 9.4 p. 33 then supplies C³ universality.
In reverse restrict the law class. This is a conditional bridge using
external results. Section 12 reports a Morrey regularity input for the
general C³ development. No external proof or kernel result is certified.

All six formulas agree under χ=Ξ, L=F for F0, C=C₀ for the radial
offset, n=ω in F4 and A=Aᵣ, R₀=R_* in F5. Keep positive radii,
nonvanishing denominators, local angular branches and fixed origins.
F1/F2 permit either sign of α,β subject to αβ≠0. F3 needs A(kb−δa)=1
and permits negative A on compatible charts. F4 permits det Q=±1 with
r³=(det Q)R³+C₀. F5 requires Aᵣ,R_*>0 and Aᵣ²ME=1, including M,E
both negative. The literal maps are in sources.tab:families.

## 28.1 | rigid | p. 82

05_frame.tex 58–82, 151–164, 291–313 and 08_assembly.tex 5ff.
Frame packages any smooth oriented orthonormal u,v,n=u×v on a Euclidean
open set. Domain is its point subtype. Tests means curl Div vanishes
everywhere on D(u), D(v), S(u,v). No material angle, isotropic theorem
or nonzero shear assumption enters this statement. Necessity gives
τ=n·curl n=0 and ∇ₙn=0 everywhere, local surfaces tangent to n⊥,
straight normal trajectories and a neighborhood of each point with a
single row in fixed axes. Orientation choices permit either normal sign.
Always set v=n×u after choosing the sign.

| row | n | u |
|---|---|---|
|P|±e_z|cos f(z)e_x + sin f(z)e_y|
|Q|±e_z|cos α e_r + sin α e_θ|
|R|±e_r|cos f(r)e_θ + sin f(r)e_z|

Here f is any smooth local function and α constant. The converse takes
each such row to all three tests. Its local form patches because curl Div
is local. Cylindrical formulas require regular charts. The necessity path
uses straight, offsets and twistImpossible, including dimension → realRank
→ transport. A zero at a single point cannot select a neighborhood case.

## 14.1 | atlas and Table 10 | p. 50

02b_classification.tex 41–54, 260–277 and atlas_rows.tex 1–15.
Restore uses the same material data. Interpret small by geometric chart
restriction before any law is chosen. At each point use a sufficiently
small ball in a local description. A precise germ implementation must
justify the chart restriction and exhibit a positive radius. It cannot
define small by truth of balance or membership. Necessity takes universal
equilibrium to existence of a joint placement and layout witness. The
reverse must construct a pressure for every law for every admitted pair.
Neither uniqueness nor a global chart follows.

Uniform means two fixed reference lines. P uses fixed orthonormal E,G
perpendicular to m and inclinations βᵢ(m·X) in E,G. R uses βᵢ(R) in
E_Θ,E_Z. Q uses constant γᵢ in E_R,E_Θ. Each direction has cosine and
sine components in that order. Smooth profiles are independent subject
to obliquity. Prescribed constant opening fixes their local difference.

| Actual map | Allowed reference layouts |
|---|---|
|F0 nonrigid|Uniform in any plane, P with Cm parallel m, R or Q only at double stretch about a possibly offset line parallel to the simple axis|
|Rigid member of any family|P any fixed normal including uniform pairs, R or Q about any fixed line|
|F1|P on X constant planes|
|F2|R on R constant cylinders|
|F3 nonzero (C₀,δ,a)|R coaxial|
|F4 nonrigid|None, an exclusion and never a witness|
|F5 nonaffine|Q always, also R exactly when K=0 and M²≠1|

Resolve F3 zero triple via F5 with Aᵣ=√A, M=k, K=0, E=b.
Route F5 with K=0 and M²=1 to F0. F4 with C₀=0 requires det Q=1
and is rigid. Classify the actual map before accepting a layout.
Require smooth Cartesian extension of placement and both lines at
omitted loci. Two oblique cylinder-tangent lines cannot both extend to
the axis. A fixed polar inclination has no axis limit.

08_assembly.tex 55–63 uses 13.1 for nonrigid rows, and undoing a proper
rigid motion, 24.1 and 28.1 for rigid rows. At identity restore
N₁=u, N₂=qu+√(1−q²)v. Require ∇q parallel n everywhere, allowing zero,
and all three frame forces parallel n wherever ∇q≠0. Thus Q cannot
acquire a height-dependent opening merely from a constant normal.
Converse uses the constructed pressures or closedness extended by continuity
and a potential on the common ball. See freeze.json proposed_dependencies
for the upstream proposed edges. These are planning dependencies, not a
certified proof graph. The unresolved 001C incidence, branch descent and
valuation estimates affect the necessity of 28.1 and hence 14.1.
