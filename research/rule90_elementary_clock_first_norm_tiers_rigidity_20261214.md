# Classifying the first real-norm tiers of elementary Frobenius clocks

Work in \(G=\mathbb F_p^d\), with augmentation-one rational comparison operator \(U\) whose Fourier phases are \(\widehat U(\chi)=\exp(2\pi i f(\chi)/p)\) for a homogeneous \(f:G^\vee\to\mathbb F_p\). This is the elementary-clock classification used in the [seminar's planar norm gap](https://github.com/eliottcassidy2000/math/blob/756c66c6147a4f776e226217feb5a640f47d9892/research/heraclitus_frobenius_common_rational_kakeya_real_norm_gap_20261214.md). The [marked finite-torus Kakeya carrier](https://github.com/eliottcassidy2000/math/blob/98cd373e82ea4772d623b3fb30352012e4adfd44/01-canon/theorems/THM-4235-finite-four-dimensional-torus-kakeya-quadratic-carrier.md) motivates retaining the actual direction of a projection, not just its cardinality.

**Result 1.** In every dimension all operators of minimum nonshift norm \(3-2/p\) are translates of
\[
\delta_0+m_{b+W}-m_W,\qquad \dim W=1,\quad b\notin W,
\]
where \(m_A\) is uniform probability on \(A\). They are supported on two parallel affine lines in one affine two-plane. At odd p the number is \(p^d{d\brack1}_p(p^{d-1}-1)\). At p=2 it is \(2^d{d\brack2}_2\). For d<2 the tier is empty.

**Result 2.** At p=2 the next attainable norm after 2 is \(5/2\) (d≥3). Every such operator is supported on an affine three-flat. There are \(8\cdot 2^d{d\brack3}_2\) of them: choose the direction of the flat, the unique location of the large coefficient, and one of eight normalized cubic phases on that flat after removing its linear phase. For d=2, 2 is the largest norm.

## Why equality in a marked projection retains the entire support

Every physical quotient pushes forward the signed coefficient measure and restricts the Fourier function. Both coefficient vectors have squared 2-norm exactly 1 by Parseval, because all their Fourier values have modulus 1. If 1-norm is preserved in a quotient, each fiber has coefficients of a common sign, since its triangle inequality is sharp. Then the equality of squared 2-norms implies there is at most one nonzero coefficient in each fiber: every cross term within a fiber is nonnegative and a pair of nonzeros makes it strictly positive. Thus signs, weights, and individual sites survive such a quotient bijectively on support.

## First tier

Restrict a nonadditive phase to a dual plane on which it is nonadditive. The plane formula is \(U_g=(A_g-1)/p\), with \(A_g\) the number of the selected one-per-direction lines through g. Minimum norm means exactly \(p-1\) uncovered points. If the maximal concurrence is r and \(s=p+1-r\), the planar bound is at least \(s(p-s)\); for odd p equality requires r=p, since r=2 gives \(p(p-1)/2\) holes and the intermediate choices give strictly more than \(p-1\). Thus the configuration is a pencil of p lines with its missing line moved. At p=2 the same description holds with a choice of any of the three positive sites as center.

Use the equality-in-projection fact and translate the chosen large positive site to 0. The coefficients upstairs are the center \((p-1)/p\), a set P of p small positives \(1/p\), and a set N of \(p-1\) negatives \(-1/p\). For *any* dual linear functional χ, pushforward along χ is exactly the unit mass at \(f(\chi)\). If \(f(\chi)\ne0\), its coefficient 1 must use all p small positives, since the center is excluded; every point of P therefore has χ-value \(f(\chi)\). At the zero fiber precisely all the negatives are needed to cancel the center. Conversely, if χ is nonzero and constant on P and zero on N (nonzero refers to the constant), the pushed measure gives exactly that phase. Fix \(b\in P\) and set W to the span of N and the differences P−b. We have proved
\[
f(\chi)=
\begin{cases}
\chi(b),&\chi\in W^\perp,\\
0,&\text{otherwise}.
\end{cases}
\]
Fourier inversion gives the displayed difference of uniform measures. The phase is not identically zero, so \(b\notin W\); comparison of the coefficient at zero gives \(|W|=p\). The normal form conversely has the required Fourier phases and norm. The count follows by choosing the center, line W, and nonzero coset b+W. At p=2 the three choices of positive center describe the same operator, giving the stated count.

## Second binary tier

Write the signs as \((-1)^f\), with f Boolean and \(f(0)=0\). If f has degree at least three in its multilinear Boolean representation, some coordinate three-face has odd weight: select three variables from a nonzero monomial of degree at least three, and their third derivative is a nonzero multilinear polynomial, hence is 1 at some address. Restriction to a dual *affine* three-flat Fourier-transforms to signed fiber summation after modulation by a character; its 1-norm cannot increase. For a sign word on eight points of odd weight, all unnormalized Walsh sums are 2 mod 4. Their squares sum to 64; consequently seven have magnitude 2 and one magnitude 6. The 1-norm after dividing by eight is \(5/2\). If f has degree at most two, its alternating polar form has even rank \(2r\); splitting into r hyperbolic pairs plus a linear/null part yields 1-norm \(2^r\) by tensoring the two-variable Walsh transform. Thus degree-two operators give 1, 2, or at least 4, never a point between 2 and \(5/2\). The lower bound is attained by a single-point sign change on a cube, normalized at zero.

If the norm is \(5/2\), apply the same marked three-flat where the restriction has odd weight. The modulated measure still has unimodular Fourier values. Equality in projection says that its eight nonzeros form a section of the three-dimensional quotient, with one coefficient of magnitude \(3/4\) and the other seven of magnitude \(1/4\). These are also the support and magnitudes of the original measure. Translate the large site to 0. For any other support site v, its image in the quotient is nonzero, and the quotient is partitioned into four pairs with that image as displacement. The autocorrelation of the original measure at v must be zero, by unimodularity of its Fourier transform. In the unordered pair sum, (0,v) contributes \(\pm3/16\); only the other three quotient pairs can contribute, each at most \(1/16\). All three must occur with actual physical displacement v. Thus the support is invariant under translation by each of its own elements, so is an actual three-dimensional subgroup, not an arbitrary section. This last step uses labeled pair incidence, not just how many points the support has.

On that subgroup multiplication of Fourier signs by a linear phase translates the large coefficient to 0. Walsh inversion then leaves precisely the eight normalized possibilities: \(U=\delta_0-\chi/4\) (where \(\chi\ne1\) is any of the seven nontrivial characters, expanded as a sign vector on the subgroup), or \(U=-\delta_0+1/4\) (constant on the subgroup apart from the displayed delta). This gives the stated sharp census.

## Replay and what the comparison means

Direct integer Walsh enumeration of all sign words with f(0)=0 gave:
- dimension 2: 4 at norm 1 and 4 at 2;
- dimension 3: 8, 56, 64 at norms 1, 2, 5/2;
- dimension 4: 16, 560, 1920 at those tiers; the next observed norm is 11/4.

The key mixed check is autocorrelation at the marked physical displacement. Absolute coefficient sums alone let an arbitrary section pass; only the pair comparison forces an entire affine flat. This is a finite obstruction to dispersing the first two signed corrections over unrelated clock directions. It places no restriction on arbitrary tournament path networks or on actual-prime Gilbreath folds, and does not construct an absolute shtuka.
