# Universal Deformations of Incompressible Monoclinic Solids

**John A. Evans**  
Ann and H.J. Smead Department of Aerospace Engineering Sciences  
University of Colorado Boulder · [john.a.evans@colorado.edu](mailto:john.a.evans@colorado.edu)

**[Read the manuscript](release/Monoclinic.pdf)** · **[Explore the interactive Monoclinic Deformation Atlas](https://monoclinic-deformation-atlas.leapingmedal8.chatgpt.site)** · **[Review the proof](docs/REVIEW.md)**

At each particle of an elastic body, draw two lines meeting at an oblique angle. Bend the body, twist it, or leave every particle where it is. **Which markings allow that same placement to be an equilibrium for every stored energy in the class?**

The body is incompressible and free of body forces. Each law uses one smooth function of eight scalar arguments throughout the body. The balancing pressure may depend on the law. The two labelled material lines and their angle may vary with position.

**Working manuscript · 16 December 2026.** [Theorem 14.1 and Table 10](release/Monoclinic.pdf#page=53) give the proposed local classification. Independent mathematical review and Lean formalization of the monoclinic results are pending. The [computational checks](docs/CHECKS.md) cover specified steps of the argument.

## One cylinder, two choices of material plane

[![Figure 25. A marked horizontal patch before and after logarithmic shear. In the end views a radial ray becomes a spiral.](docs/images/family-5.png)](https://monoclinic-deformation-atlas.leapingmedal8.chatgpt.site)

*[Figure 25, p. 46](release/Monoclinic.pdf#page=49). Follow the gold ray from left to right. The teal and rust arrows mark the two lines at the same particle.*

Open **Family 5** in the [atlas](https://monoclinic-deformation-atlas.leapingmedal8.chatgpt.site). Start with **Nonzero logarithmic shear**. Both lines lie in a horizontal plane. Now select **Exact zero log**. The horizontal layout still works. A second choice appears, with both lines tangent to coaxial cylinders. [Figure 26, p. 47](release/Monoclinic.pdf#page=50) shows those cylinders rolled out flat. The nonaffine example keeps $M^2\ne 1$ as the shear $K$ goes to zero.

## What if every particle stays put?

At the identity, no stretch singles out a direction. Fix the angle between the lines and choose local unit representatives $N_1,N_2$. For each vector and for their sum, take the divergence of its dyadic square. Each resulting force must be a pressure gradient. Locally this amounts to three curl tests.

```math
\mathrm{curl}\,\mathrm{div}(a\otimes a)=0,
\qquad a\in\lbrace N_1,N_2,N_1+N_2\rbrace.
```

Must the planes spanned by the two lines fit together into surfaces? Must their normals follow straight lines? [Theorem 28.1, p. 82](release/Monoclinic.pdf#page=85) gives the proposed answer. Compare its three orthonormal frames with the actual oblique markings in [Figure 27, p. 49](release/Monoclinic.pdf#page=52). Restoring a variable angle requires a further argument on [p. 129](release/Monoclinic.pdf#page=132).

## Where to begin

Pages below use the printed numbering. The PDF has three Roman-numbered preface pages after the contents. If a viewer ignores a page link, use the printed number or the PDF outline.

| I want to understand… | Start here |
|---|---|
| How this problem grew out of Ericksen’s problem | [Preface](release/Monoclinic.pdf#page=6), pp. i–iii, and [concluding remarks](release/Monoclinic.pdf#page=340), pp. 337–338 |
| Why 44 fixed laws suffice | [Theorem 11.2 with a notation key](research/Monoclinic_44_Laws.pdf), pp. 31–34, and the [44 laws](research/laws44.tsv). The paper makes no claim of minimality. |
| Which markings go with each placement | [Part II](release/Monoclinic.pdf#page=38), pp. 35–50. For a rotating pair under constant strain, see [Figure 36](release/Monoclinic.pdf#page=70). |
| How geometry and algebra work together | [The two twist cases](release/Monoclinic.pdf#page=89), pp. 86–101, and [Figure 66](release/Monoclinic.pdf#page=112), p. 109, comparing three dimension arguments |
| Which inferences need scrutiny | [Appendix L, p. 336](release/Monoclinic.pdf#page=339), the [proof map](docs/PROOF_MAP.md) and the [three review questions](docs/registers/appendix_L_review.tsv) |

## Earlier work and authorship

The constitutive class includes the isotropic laws. That observation brings the six families of [Ericksen’s problem](https://github.com/johndtuesday/Ericksen_Classification) into the argument. Section 12 specifies the imported result. The additional force equations determine which material layouts each placement supports.

Section 2 discusses [Jingbei Bai’s work on Ericksen’s problem](https://mechanicsarxiv.org/index.php/engineering/preprint/view/155), the anisotropic program of [Arash Yavari and Alain Goriely](https://doi.org/10.1016/j.jmps.2021.104598), the role of material symmetry and the later treatment of Family 5. The [source guide](docs/SOURCES.md) locates the inputs.

John A. Evans directed the investigation and wrote the [preface](paper/preface.tex) and [concluding remarks](paper/concluding-remarks.tex). ChatGPT contributed to the mathematical arguments, computations, diagrams and exposition and drafted the main manuscript under his direction. The preface describes the role of human understanding in the choice of proof strategy.

## Reproduce the work

Use Python 3.12 with assertions enabled and GNU Make. From the repository root, verify a fresh copy before regenerating files.

~~~sh
make manifest
python -m pip install -r requirements.txt
make review
~~~

[Build and verification instructions](docs/CHECKS.md) cover TeX, C++17 and the individual commands. Use `make paper` for the [manuscript](paper/Monoclinic.tex), `make preview` for the image above and `make replay` for all 24 calculation groups. The [verification register](docs/registers/replays.tsv) explains how each calculation enters the argument.

## Citation, reuse and corrections

Please cite John A. Evans, *Universal Deformations of Incompressible Monoclinic Solids*, identifying the date or commit and the verification status of that version. See [CITATION.cff](CITATION.cff).

[CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers the original scholarly work and illustrations. [Apache-2.0](LICENSES/Apache-2.0.txt) covers the software. See [licensing and attribution](LICENSE.md) for the scope of each grant.

Corrections and references to related work are welcome at [john.a.evans@colorado.edu](mailto:john.a.evans@colorado.edu). Please include the version, printed page and the precise inference or hypothesis at issue. The [source index](docs/registers/current_statements.tsv) maps printed results to LaTeX labels and lines.
