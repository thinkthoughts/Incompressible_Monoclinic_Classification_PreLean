# Independent derivations

Source freeze at ad1b2a08ae97b99386fe137b9d7bff0e97853fe7,
paper/sections/05_frame.tex lines 37, 49, 58–71 and 76.
B4 below states (24.1) and (24.2), B5 the two frame versions.

## B1 — conventions

|Object|Convention|
|---|---|
|Space|Euclidean Cartesian x,y,z, right-handed, ε₁₂₃=+1, repeated indices summed|
|Dyad|(a⊗b)ᵢⱼ=aᵢbⱼ, D(a)=a⊗a, S(a,b)=a⊗b+b⊗a|
|Force|F(T)ᵢ=∂ⱼTᵢⱼ, identical to ∂ⱼTⱼᵢ for symmetric T|
|Test|L(T)ᵢ=εᵢⱼₖ∂ⱼF(T)ₖ, so curl(0,x,0)=e₃|

## B2 — product rule

For arbitrary C¹ components, ∂ⱼ(aᵢaⱼ)=(∂ⱼaᵢ)aⱼ+aᵢ∂ⱼaⱼ.
These terms are the components of (a·∇)a and a div a. No length constraint enters.

## B3 — polarisation

Distribute both slots of (a+b)⊗(a+b). The equal-letter terms give D(a)+D(b)
and the two other terms give S(a,b). Thus given both individual tests, the sum
passes iff the mixed term passes by linearity. Its mixed pressure is p₊−p₁−p₂.
For unit inputs the diagonal has squared norm 2+2q by expansion. Keep it
unnormalised even though it happens to be unit at q=−1/2.

## B4 — local equivalence

For each a in {N₁,N₂,N₁+N₂}, (24.1) asks F(D(a))=∇pₐ with separate
pressures. For C² fields F is C¹, so even a differentiable such pressure is C².
Mixed partials commute and cancel under ε, yielding (24.2), L(D(a))=0.
Conversely this says the C¹ one-form F·dx is closed. Invoke the Poincaré lemma
on the ball (star-shaped about its centre) to get a C² primitive for each.
The additive constants are independent. B10 shows why locality matters.

## B5 — change of basis and turns

Write q=N₁·N₂, s=√(1−q²)>0, u=N₁, v=(N₂−qu)/s, n=u×v.
The numerator is orthogonal to u and has norm squared 1−2q²+q²=s².
Set U=D(u), V=D(v), M=S(u,v). Bilinearity gives

    D(N₂)=q²U+s²V+qsM
    S(N₁,N₂)=2qU+sM.

These hold pointwise. Only now use constancy to pass coefficients through L.
Indeed F(fT)=fF(T)+T∇f, so L adds ∇f×F(T)+curl(T∇f) to fL(T).
By B3 the raw tests give L(U)=0, then sL(M)=0 from the second
expansion, then s²L(V)=0 from the first. Substitution gives the reverse.
For constant α the turned dyad is c²U+d²V+cdM with c=cos α,d=sin α,
so all turns pass. Conversely 0 and π/2 recover U,V and twice the π/4
test minus these recovers M.

## B6 — scope

See assumptions.tsv. The source law W⁽⁺⁾ uses I₈/q and hence requires
q≠0. The frame inversion divides only by s and s².

**Statement only, Lemma 24.1 (NOT_RUN).** At identity on a ball for smooth
labelled lines with 0<q²<1 possibly varying, universal equilibrium is equivalent
to L(U)=L(V)=L(M)=0 together with ∇q parallel to n everywhere (zero allowed)
and F(U),F(V),F(M) parallel to n wherever ∇q≠0.

## B7 — positive, oblique

On the ball of radius 1/2 about (1,0,0), put r²=x²+y²,
u=(x,y,0)/r, v=(−y,x,0)/r. Take N₁=u, N₂=(3u+4v)/5.
Radial derivatives of both basis vectors vanish, angular derivatives are
v,−u respectively and v·∇=∂θ/r. Thus div u=1/r, div v=0.
By B2 the force for Au+Bv with constant coefficients is
((A²−B²)u+2ABv)/r. Since ∇log r=u/r and ∇atan(y/x)=v/r,
pressures are (A²−B²)log r+2AB atan(y/x) for
(A,B)=(1,0),(3/5,4/5),(8/5,4/5) respectively. The first force never vanishes.

## B8 — perpendicular counterexample

Take N₁=e₃ and N₂=(cos z,sin z,0) on any ball. Both are divergence-free
and constant along themselves, hence both forces vanish. The sum differentiates
N₂ in z, giving (−sin z,cos z,0) with curl (sin z,−cos z,0) of norm one.
This does not settle the oblique variant.

## B9 — variable opening

On a ball of radius π/8 about (π/4,0,0) take e₁ and (cos x,sin x,0).
Here q=cos x and s=sin x are positive. The recovered basis e₁,e₂ is
constant so all frame tests vanish. But F(D(N₂)) differentiates the first
column in x, giving (−sin 2x,cos 2x,0), with curl (0,0,−2sin 2x).
The residual is −2e₃ at the centre. This violates the lemma's gradient condition.

## B10 — period obstruction

Remove the z-axis from space. The B7 force for A=B=1/√2 is
(−y,x,0)/(x²+y²), locally ∇θ and hence curl-free. On γ(t)=(cos t,sin t,0)
it equals γ′, giving integral of 1 from 0 to 2π, namely 2π.
A global gradient would integrate to zero by the chain rule.
The domain retracts radially and vertically onto this circle.
