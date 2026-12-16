# Proposition 16.3 using only the cubic tests

**Optional independent route.** The proof on pages 53–54 now uses Lemma 11.6 directly. To cross-check it by a different method one can match a stress through two spatial derivatives at the particle where the curl is taken. This uses the energy degree of Proposition 11.1. The construction below may use arbitrary cubic laws, available once Theorem 11.2 has been proved. It does not prove sufficiency of the 44 laws.

Use the article's hypotheses and conventions, especially genuine obliquity, incompressibility, a principal open patch and one law throughout the body. Here $P$ is the current marked plane. Write $\mathcal L=\mathrm{curl}\,\mathrm{div}$. In the current Gram frame set $U=u\otimes u$, $V=v\otimes v$ and $D=u\otimes v+v\otimes u$. The names below subdivide the row **commonPlane** in the proposed declaration plan. They are suggestions for a proof, not existing Lean declarations.

## 1. Solve the plane block

Write $a_1=r u$ and $a_2=\ell u+m v$ with $r,m>0$. The three columns of the coefficient matrix below are the elastic stresses for $I_4,I_6,I_8$ in the ordered basis $U,V,D$.

```math
M=\begin{pmatrix}
2r^2&2\ell^2&2qr\ell\\
0&2m^2&0\\
0&2\ell m&qrm
\end{pmatrix},\qquad \det M=4qr^3m^3.
```

For a desired block $aU+bV+dD$ take

```math
c_6=\frac{b}{2m^2},\qquad
c_8=\frac{d-\ell b/m}{qrm},\qquad
c_4=\frac{a-2\ell^2 c_6-2qr\ell c_8}{2r^2}.
```

Set the five other coefficients to zero. This uses the full symmetric sum in $D$. The sign of $q$ is locally fixed and its magnitude is recovered from $I_9$. The values of $r,\ell,m$ are recovered from $I_4,I_8,I_6$ as on page 55. The inverse therefore depends smoothly on the readings near the particle. The excluded loci are precisely where a transported line vanishes, the lines become dependent or the reference product vanishes. The standing hypotheses exclude all three.

## 2. Match the gradient of one cubic law

At a regular particle choose a reading $s=I_k$ with nonzero differential. By Lemma 16.2 all reading gradients are normal to $P$. In local submersion coordinates the other two partial derivatives of each reading vanish. Shrink to a coordinate box so that $I_j=\iota_j(s)$ there, with $\iota_k(s)=s$. This is the only use of a regular coordinate in the construction.

Choose any smooth functions $c_j(s)$, for example the three coefficients above for the desired block $f(s)U$. We need the gradient of a law along the reading curve to agree with $c_j$ in value and first and second derivatives at $s_0$, the reading of the chosen particle. Let $J_2$ mean the Taylor polynomial at $s_0$ through degree two, with the usual factorials. Put $B_j=J_2 c_j$ and define a polynomial $A$ by

```math
A'=J_2\left(B_k-\sum_{j\ne k} B'_j\iota_j\right),\qquad A(s_0)=0.
```

For independent reading variables $y_j$ take

```math
W(y)=A(y_k)+\sum_{j\ne k}B_j(y_k)y_j .
```

This is a polynomial of total degree at most three. Its coefficients are numbers fixed in the experiment. For $j\ne k$ the derivative $W_j$ along the curve equals $B_j$. For the remaining derivative,

```math
W_k(\iota(s))=A'(s)+\sum_{j\ne k}B'_j(s)\iota_j(s).
```

Applying $J_2$ gives $B_k$ by cancellation. The subtraction in $A'$ is essential even if $c_k=0$. In this computation replacing $\iota_j$ by $J_2\iota_j$ changes no coefficient through degree two.

By the chain rule each difference $W_j(I(x))-c_j(s(x))$ and all its spatial derivatives through order two vanish at the chosen particle. Multiplication by the smooth $T_j$ preserves these vanishings by the product rule. Consequently $\mathcal L(T_W)$ and $\mathcal L(\sum_j c_j T_j)$ have exactly the same value there. The cubic tests give zero for the first expression by linearity, since constants give zero stress. We may choose a different polynomial to test a second particle. Each polynomial is a single law on the whole specimen.

## 3. Obtain normal forces and pass to critical points

For $H=U,V,D$ the identity $H\nabla s=0$ holds on the regular box. There we have

```math
\mathcal L(f(s)H)=f(s)\mathcal L(H)+f'(s)\nabla s\times\mathrm{div}\,H.
```

The previous construction for $f=1$ and then $f=s$ shows that $\mathcal L(H)=0$ and $\mathrm{div}\,H$ is parallel to $\nabla s$ at the chosen regular particle. In particular every force is normal wherever some reading varies regularly.

On the interior where every reading gradient vanishes, take a connected ball. The readings there are constant, so the plane block can be selected with constant coefficients by a linear law. This proves closedness there. The union of the regular locus and the interior of its complement is dense. Continuity gives closedness everywhere. No claim about the direction of the individual forces at the remaining critical points is needed.

## 4. Prove the converse separately

On a principal patch the stress modulo a scalar identity is a linear combination of $U,V,D$ with smooth reading-dependent coefficients by (16.2) and incompressibility. For any such coefficient $g$, its spatial gradient is normal by the chain rule. Thus $H\nabla g=0$ identically. The extra term in $\mathcal L(gH)$ is $\nabla g\times\mathrm{div}\,H$. It vanishes at a regular particle by force normality. It also vanishes when all reading gradients vanish, since then $\nabla g=0$. The identity term contributes a gradient. A local pressure exists on a sufficiently small ball for each law.

## Scope of the finite check

Run `python scripts/check_common.py` from the project root. The script checks the inverse block and all eight choices of regular reading with independent quadratic Taylor coefficients. It compares all 64 gradient entries through degree two. It uses no large verification data. The recorded output is `docs/checks/common.txt`. The chain rule, local submersion argument, smooth inverse, density step and local pressure primitive remain mathematical arguments. The check does not validate the preceding stress span or any later classification.
