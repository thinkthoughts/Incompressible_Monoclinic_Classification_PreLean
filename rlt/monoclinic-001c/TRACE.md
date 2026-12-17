# Appendix L independent review

Questions in paper/appendices/L.tex 65–68 (printed 336) and
docs/registers/appendix_L_review.tsv. All line references use
ad1b2a08ae97b99386fe137b9d7bff0e97853fe7. Letters D–K denote
paper/appendices/*.tex. This review uses the written paper, including
its displayed certificate claims. Selected local calculations are independent.
No implementation for these questions was consulted while preparing this trace.

## C1. Does a rotation remain free inside a repeated eigenspace?

In paper/sections/04_families.tex 154–175 take smooth local signed axes,
r>0, simple direction fixed in polar components (c,s), c²+s²=1.
The two closed forces require a principal plane containing that line and
constant Gram components there. The scalar is the tilt of the second axis.
At constant tilt height independence and closedness force both axial
components proportional to 1/r to vanish. Thus g=0 or c=h=0.

* For c=0 (177–191), a nonzero p forces a closed form to have
  exterior derivative −p² on a pair of axes. Hence p=0. On a varying arc
  avoid 2h+λ=0. Differentiate L along the scaled k direction, using
  Kh=−gβ, Kg=hβ. The two polynomials in β must have a common root.
  Their resultant vanishes on an arc, hence on the circle. The endpoint
  polynomials have gcd 4 over the integers (independent.py), impossible.
  No physical endpoint is assumed.
* For c≠0 (196–232, Lemma 21.1), assume the stated Hessian elimination
  and degree table. Work first inside a submersion box and discard gh=0
  before scaling, after differentiating. For each fixed ζ, a unit coefficient
  gcd at ρ=1/2 gives a coefficient nonzero there for each elimination.
  Unchanged degrees ensure specialization of the determinant. Each chosen
  coefficient has finitely many bad ρ. Remove their union. B' and U divide
  only by 1+ρ. Both P and T are now finite-valued on each connected level,
  hence constant there. A transverse section supplies smooth rate functions.
  No rate formula is continued through an exceptional level.
* Lines 235–272. The three commutators give the two scalar possibilities
  j≠0 or j identically zero. In the former m≠0 would force both ratios
  to m constant, contradicting the third bracket. Integrating (l/j)'=−1/j
  gives u=(z−z*)/r. Closed invariant forms have constant contractions by
  Cartan's formula. The two derivative stresses have disjoint eigenlines,
  so stacked transverse projections on a unit direction have a positive
  uniform lower bound by compactness. Their actual argument has length
  √(1+u²). Hence the least-squares ODE is analytic without poles and its
  speed is O(1/√(1+u²)). Only this ODE is extended, with the remaining
  identities following by analytic uniqueness. The mixed dilation equation
  bounds u(g−ug'), giving g=O(1/|u|) by integration of (g/u)' at each end.
  Thus hg−sug² tends to zero. Integrating its derivative first kills the
  constant term, then forces s∫g²=0. At s=0 constant hg gives a finite set.
* Lines 274–286. For j=0 and m≠0 radius varies at fixed tilt. Both axial
  forces vanish. Avoid 2h²=1 locally. The formula for m excludes s=0,
  and the derivative of l/m in h² is −1/[cs(1−h²)²], contradicting
  commutation. For radial dependence g=Pr+Q/r. When s≠0, h²=U+V/r²
  forces P=0, then Q≠0 would make h affine in r² with an impossible square.
  At s=0 use h=U+V/r² and compare extreme powers to remove P,V then Q.
  A smooth nonconstant tilt on a connected patch must have a regular point,
  so no motion supported only on omitted levels survives.

Family 0 (299–360) supplies the qualification. For fixed simple axis Z,
the two closures imply hb=0. Where h≠0, b=0 and the two formulas for mh
force p=0, contradicting k·kzz=−h². Then b is constant and the bracket
forces b=0. Thus ∇p=p²m propagates zeros by uniqueness or fixes the center
x_horizontal+m/p. Testing the quarter turn too in the nonprincipal case
kills p. For distinct tangential stretches on regular layers the same
identities extend by density across critical levels. In the entire equal
plane, ∂bar w is height independent for w=exp(−2iα). The cited unit-modulus
lemma fixes a nonconstant pole and phase, but ∂bar w=0 allows arbitrary
smooth height turns. Indeed any horizontal dyad depending only on height
has zero divergence by its zero third column. Repeated stretch alone
neither forces uniformity nor licenses arbitrary spatial rotation.

## C2. Can the grid drift between individually admissible surfaces?

D 8–35, 247–281, 352–372 and paper/sections/06_geometry.tex 239–261.
Assume local smooth Euclidean flatness, three closed forces, zero twist,
J≠0, L>0 and fixed phase branches. The trace cancels normal acceleration
in d(ν/L), giving ν=L dt. Write h for the complex pressure difference.
Since dh−b dt=J(e¹+i e²), b=LK, the metric is
ρ|dh−b dt|²/L+L²dt². Its volume density ρ gives
ρ_t+2Re ∂h(ρb)=0. The complex force yields 4ζ_barh=conj ζ and
Φ=ζ²b holomorphic. Take the harmonic phase reduction and stationarity
proofs (D 43–351) as inputs. Even stationary ζ permits nonzero Φ.

With v=1/L, w=(∂t+b∂h+conj b ∂barh)v, c=∂barh b, continuity cancels
the isotropic shift derivative against D log ρ. Thus T=wI/2+v S(c),
where S acts by c times conjugation. Its determinant gives
−Δlog(ρv)/(2ρv)=w²/4−v²|c|². Codazzi gives
w_barh=−(2M v_h+M_h v)/ρ, M=−2ρc. Dropping either w or c changes the test.

* Parallel (D 495–747). For Φ=ik(h−center) retain center velocity
  in differentiated Codazzi. Conditional on the jet elimination it vanishes
  and v=A/|h−center| with constant A. Then w=0 and log(ρv) is harmonic
  away from the center, contradicting c=−b/2≠0. For translations split
  where the imaginary component is nonzero. A varying direction would
  give a nonzero ratio derivative on a box. Commuting the spatial operator
  through time and separating shifted exponential modes excludes it
  (709–747). Fixed oblique direction leaves v=A(t) (667–707) and Gauss
  equates a leaf constant to a positive multiple of exp(−2x).
  Real translations (613–665) give v_y=0, hence a hypersurface-orthogonal
  Killing field. Translation contradicts the bracket on P, rotation the
  meridional resultant. Continuity handles boundaries of the open cases.
* Radial (D 754–926). On a local square root Z of h−center the drift
  becomes σ exp(−σ|Z|²)(ikZ+d)/(2C). The translation test permits k
  and time derivatives simultaneously. Gaussian separation imposes the
  static minors. For nonzero translation normalize its length, then the
  polynomial tests leave (+,1/2), (−,1/4), (−,1/2), each excluded by a
  nonzero 107-minor. This step depends on the jet and minor certificates.
* Angular remainder (D 927–end). On k≠0 reparametrize time as in D.
  With R=σr≠0 and m=∂y², the curl equation gives the companion matrix A
  in independent.py. Differentiate any coefficient row by P'+PA.
  Conjugating by exp(−R) subtracts P. Applying the curl operator to the
  shifted B row and adjoining its derivative yields determinant F.
  Fv=0 implies P₁ F_R v=0 using the first row. Their monic gcd in m
  is m, so v_yy=0 off finitely many radii and then everywhere by continuity.
  The first row gives v=(a+dy)/R across R=1 as well. Evolution gives
  d'=0 and a'=d exp(−R)(R−1), forcing d=0 and a constant.
  Thus v=A/r, w=0. Gauss requires k²=2σCr exp(σr)/A³, impossible
  on a radius interval. Neither family admits drift under these inputs.

## C3. Which component carries the dimension bound?

Start with one irreducible component X of the complex closure of actual
augmented records (paper/sections/07_algebra.tex 92–99, 392–420).
Assume smooth real records on τK≠0 and d=dim X≥4 for contradiction.

1. H 17–38, 736–783, 833–864. Actual records are dense on the open part
   exclusive to X. Localizing there transfers differentiated identities
   to X, then density extends polynomial identities. Keep t=−τ,
   w=Nq₈=B/t on the ordinary chart. Close that graph from X there.
   The equation tw=B alone admits spurious fibers. For example u²=z²
   with zw=u has limits w=±1 over the same crossing, one per branch.
   Neither this example nor a crossing proves incidence. Use H's regularity,
   ordinary cut and stationary lift arguments as inputs. The graph over
   the ordinary open has the same dimension. The two independent actions
   remove exactly two dimensions, n=d−2.
2. I 19–30, 77ff, 1263–1271, 2021–2163, 2225. Preserve w in the
   24-entry graph. Horizontal motions are filled by compatibility.
   T=iN initially specifies only 23 rows. At D₋₂ differentiation of
   h₀ determines the last because h₀,w=−2. This pivot is local.
   The incidence step counts branches with generic cone lengths and
   compares end weights before regrouping by complete curve. Conditional
   on those transport and signed multiplicity arguments, X has a full
   A₀(0) lift or a positive A₀(−2) lift. No switch to a component
   containing a convenient comparison family is allowed.
3. J 23–68, 1504–1533, 1693, 1834–1888, 2097. At the latter lift
   slice slots 0,8 and work in the normalized completed domain at
   (y,w)=(−2,−8). Retain β=w+8. Dα=8α−β+… delays recovery of β
   to the corresponding homogeneous solve, with q=r+N acting one
   degree above the new base terms. For n=3 use the incoming branch
   of R21 whose cone has a=0. Higher twist still needs testing.
   Finite normalization precludes a hidden curve over a recorded point.
   The two velocities must be compared on the same curve. For n=2
   use orders on the smooth complete model of the weight-zero field,
   allowing ramification. Accepting J's exclusions removes the positive
   alternative for n≥2, forcing the other lift of X.
4. K 14–15, 93–108. Take the image in one completed normalized incoming
   domain at A₀(0), keeping nonzero twist as a ring element. Only horizontal
   descent is initially available. In the independent U_r,V₀ directions
   the leading columns for projected Tr,Tw are (1,0),(p−3u,−p/2)
   against (0,Q). Hence the determinant has leading factor p up to a unit.
   Use the multiplied derivation first. Only on p≠0 does Dw=−2Q/p follow.
   This calculation cannot assign that quotient on the stationary plane.
5. K 225–237, 268–326, 328–383. Use the weighted deformation of that
   domain, then a common minimum over divisors of its normalization.
   The cylinder exclusion needs integrality and the whole-line infinity
   test. If the minimum lies over the plane, purity forces n=2 and the
   whole plane. Keep y,w independent. The three traces require the product
   bx(x−χ), since two are tangent. At zero scale the opposite velocity
   divided by this product is −3. With the stated seven-row determinant
   32/3 this gives a unit matrix determinant. In the chosen valuation
   the generated ideal has positive finite order due to scaled twist,
   but each velocity has strictly higher order by the derivative estimate.
   This contradicts generation. Restoring the actions would give d≤3.

**Limits of the trace.** I found no forced component change. Independent
proof of regular extension, incidence and transport, descent on the chosen
completed branch, and the valuation estimate remains UNSUPPORTED here.
The two-column computation checks leading algebra given the paper's columns.
It cannot certify those geometric inputs or the theorem.
