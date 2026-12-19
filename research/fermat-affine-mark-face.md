# One affine face for the two thirteens

**PROVED criterion, FINITE-EXACT instances.** For any binary invariant of rotation and the [Rule 90 carry update](fermat-marked-cycles.md), the XOR over all the marked classes at \(F_5\) is just its sum on one affine face of the ordinary input cube. The face is given by
\[
                     x_0=x_1=0,\qquad x_{10}+x_{15}=1 .
\]
At \(F_6\) the same holds with the last condition replaced by
\[
              x_6+x_7+x_{18}+x_{19}+x_{20}+x_{22}+x_{27}
                                       +x_{29}+x_{31}=1.
\]
Here \(x=r-1\) and bit zero is the least significant. These are tests of **every** such invariant at the respective widths. They do not require that its support be restricted to units. In particular these faces meet exactly the [two 13-hit cycles](fermat-two-thirteens.md) in an odd number of **input words** apiece. Every other cycle receives an even number.

The two faces are different in size and in the number of bits tested. The common mechanism is that all the top coefficients together can be read through a list of just \(k/2-1\) parities. No dependence on a single special run of the dynamics is assumed.

## A universal compression of the top coefficients

Set \(k=2^n,\ n\ge3,\ m=k/2,\ P=2^k+1\). Let \(Y\) be any function on the signed rotation classes, with or without time invariance. For each \(I\) let \(C_I\) be the coefficient on all bits except \(I\) in the unique multilinear polynomial of the lift. Equivalently it sums that lift over \(x_i=0\) for \(i\in I\). Put
\[
          B=C_{\{0,1\}},\qquad B_j=C_{\{0,1,j\}}
                           \quad(2\le j\le m-1).
\]
Then
\[
                  \deg Y\le k-4
              \iff B=B_2=\cdots=B_{m-1}=0 .                    \tag{1}
\]
These \(m-1\) tests are linearly independent before imposing time invariance.

**Proof.** It suffices to calculate the tests on the indicator of a single class, then extend linearly. A class is a cycle of \(2k\) signed rotations, with \(x_{i+k}=1+x_i\). Put \(E_i=x_i+x_{i+1}\), of odd weight on the \(k\)-circle. Write \(R_a=\sum_{i\bmod k} E_i E_{i+a}\bmod2\). On this class \(R_0=1,\ R_a=R_{k-a},\ R_m=0\). Also
\[
                     \sum_{\substack{1\le a<m\\a\text{ odd}}} R_a=0 .
\]
The sum counts pairs of set bits of opposite index parity, an even number because the total weight is odd.

With two or three omissions a complementary pair of rotations contributes exactly when the specified bits all agree. Thus one class contributes \(B=1\) by the odd number of seam-adjusted changes. It contributes
\[
           B_j=j+\sum_{a=1}^{j-1}R_a\pmod2.
\]
Indeed sum \((1+E_i)(1+\sum_{u=0}^{j-1}E_{i+u})\) over the \(k\) choices of \(i\). The tests recover \(R_1,\ldots,R_{m-2}\) by triangularity and \(R_{m-1}\) by the odd-distance sum. All these formulas extend to sums of classes by replacing the single-class constant 1 by \(B\).

The coefficient missing no sites or one site is zero. For two sites at distance \(a\) the coefficient is \(aB\). For three sites, translate their sorted indices so the first is zero, with no wrap of the three chosen sites. On each class the contribution for \(0<a<b<k\) is
\[
                 a+b+\sum_{u=0}^{a-1}\sum_{v=0}^{b-1}R_{v-u}
                         \pmod2.                                \tag{2}
\]
This expands the two equal-bit tests from the first chosen site, comparing to the other two. Thus vanishing of the short list kills every coefficient down through degree \(k-3\), proving (1).

For independence suppose a linear combination of \(B,R_1,\ldots,R_{m-2}\) vanishes on all classes. A singleton \(E\) kills the coefficient of \(B\). Regard the remaining coefficients as symmetric edge weights on the \(k\) sites depending only on cyclic distance, with weight zero at distances \(m-1,m\). Every three-element \(E\) gives triangle sum zero, since every odd \(E\) is allowed. Therefore the weight on \(i,j\) is \(f(i)+f(j)\) with \(f(i)\) the weight on \(0,i\) and \(f(0)=0\). Translation invariance makes \(f\) additive, hence a multiple of index parity. Distance \(m-1\) is odd and has weight zero, forcing that multiple to vanish. This proves independence.

## When one face is enough

Now require tripling invariance as well. Let \(\delta\) be the minimum spatial degree of an invariant \(Y\) with marked pairing one, or infinity if none exists. By (1), the condition \(\delta\ge k-3\) is equivalent to the marked functional vanishing on the kernel of the short list. This means precisely that the functional is some linear combination
\[
                     \alpha B+\sum_{j\in S}B_j .
\]
For \(S\ne\varnothing\) this is the sum on just one affine face
\[
           x_0=x_1=0,\qquad \sum_{j\in S} x_j=1+|S|+\alpha\pmod2 .
\]
This follows by expanding its last indicator, using \(B_j=\sum_{x_0=x_1=0}(1+x_j)Y(x)\). An empty \(S\) gives zero or the two-bit test. At a composite the pairing cannot be \(B\) alone, since all unit cycles have even length on classes while some unit cycle has odd pairing. The [degree bound for mixed denominators](fermat-marked-subtrace.md#a-uniform-degree-bound-attained-at-the-two-13s) also gives \(\delta\le k-3\) there. Hence at a composite this one-face representation holds **exactly** at \(\delta=k-3\). This is a sharper shape statement than allowing arbitrary sums of [faces up to a temporal difference](fermat-carry-fourier-degree.md#an-exact-dual-threshold-for-the-marked-invariant).

At the two displayed widths the only invariants in the kernel are spanned by the constant and the unit indicator. Their vanishing on the marks agrees with the [complementary-divisor theorem](fermat-complementary-coefficients.md), which works at all widths. Whether the kernel contains other functions can depend on the number and lengths of the cycles. For example, if there are \(c\) cycles then its dimension is at least \(c-m+1\).

## Exact checks and limitations

At \(F_5\), in the [13-coordinate basis](fermat-marked-subtrace.md#thirteen-cycles-at-the-first-composite), \(B_{10}\) and \(B_{15}\) are the masks \(\mathtt{003}\) and \(\mathtt{00a}\). Their XOR is \(\mathtt{009}\). This shortens the [five-coefficient formula](fermat-marked-subtrace.md#a-five-coefficient-certificate). No one coefficient of degree at least 29 suffices. The [checker](../04-computation/experiments/fermat_marked_subtrace.py) reconstructs every three-site row using (2), compares directly on the low 16 sites, and tests the target against the entire set of rows.

At \(F_6\) use the [29-coordinate basis](fermat-six-degree.md#the-29-coordinates). The prescribed set \(S\) of nine sites and \(\alpha=1\) select the mask \(\mathtt{00c}\). This is the smallest \(|S|\) for the short list in (1), as found by the [checker](../04-computation/experiments/fermat_six_degree.py) over the 16 solutions of that linear system. The minimum of four in the same-width [coordinate certificate](fermat-six-degree.md) instead allows arbitrary three omitted sites. Both formulas pick out the same two cycles.

Run both commands at the repository root.

    python3 -B 04-computation/experiments/fermat_marked_subtrace.py
    python3 -B 04-computation/experiments/fermat_six_degree.py

**OPEN.** A face obtained by fitting to known cycle rows is a compression of the pairing. It is not proof that the pairing is nonzero at a new width. At a prime every positive-dimensional face has zero sum against every invariant, since all invariants are constant.
