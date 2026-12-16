# Checking the 44-law theorem

The [reading copy](Monoclinic_44_Laws.pdf) opens with a key to the eight readings, the stress conventions, and the local pressure test. The next four pages are the actual pages 31–34 of the manuscript. Internal links are omitted in this excerpt. The theorem has no dependency on the classification of the placements or the rigidity theorem for orthonormal frames.

## Reproduce Table 6

[laws44.tsv](laws44.tsv) has one row per law. Read the first entry as an integer degree $m$ and the next eight as an integer vector $c$ in the column order $(1,2,4,5,6,7,8,9)$. Use
$$
W(y)=\frac{(c\cdot y)^m}{m!}.
$$
In particular the final row means $(y_1+3y_4+3y_6+3y_9)^2/2$. Check the entire ball for each row. The centre used to isolate a cubic is a constant linear combination of the tested laws up to an additive constant in the energy. No specimen-dependent choice of additional tests is required.

Run from the root of the extracted package with Python assertions enabled.

~~~sh
python research/check_tests.py
python research/check_force.py
~~~

[check_tests.py](check_tests.py) constructs the rows, checks distinctness and agreement with the TSV, computes the interpolation determinants, and verifies the plane determinant, the mixed quadratic coefficient, the block formulas, the two circle identities and virtual work. [check_force.py](check_force.py) starts from the TSV and checks the centred curl in coordinates, the example on page 30 and the force implications below. See the [transcript](checks.txt).

## A finite cross-check of Lemma 11.6

The human proof uses an affine function and a quadratic at four values of one parameter. The following check uses only row spans over the rationals and avoids selecting a nonzero derivative in advance.

On a regular box the derivatives of $(H,K,y_1,U,y_9)$ with respect to $s$ form a nonzero vector $v$ by the Gram reconstruction. Discard the two squares involving $L$ and express the other 17 as squares of linear forms in those five coordinates. If $r$ is one such row, its rate is $r\cdot v$. The corresponding tangential force is the same combination of the four tangential forces for $(H,K,y_1,U)$, dropping the last column because $T_9=0$. By (11.3), every row for which the rate is nonzero therefore gives a zero tangential force.

All zero-rate rows span a proper subspace of five-space. Since the full list spans five-space, a basis of that subspace can be extended with list rows to four independent rows. Enumerate all four-row choices and compute integer normals by signed minors, removing common factors and signs. Each resulting hyperplane contains a maximal set of rows that can have rate zero together. Rows outside it must have nonzero rate for the original vector. Using only those rows is conservative even when additional rows are active.

There are 177 distinct hyperplanes. In every case the rows outside, with the last coordinate deleted, have rank four. This proves the needed force implication under the hypotheses of the lemma and also recovers normality of $f_1$ directly. The determinant computations do not establish those hypotheses.

For comparison, discard the last square and take $v=(0,0,1,-1,1)$. Then $Z'_0=1$, $Z'_1=Z'_2=0$. All remaining active rows of this subsystem have zero $U$ coefficient. The last square adds the missing direction because $Z'_3=1$. This explains its use in the argument. Realizability of that rate in a body is a separate question. There is no lower bound on the number of laws here.
