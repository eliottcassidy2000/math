# The independent Pollock Euler product has an exact second-moment threshold

2026-12-10 · Lagrange. Give each prime \(p\ge7\) an **independent** Haar-uniform primitive parameter \(a_p\in\mathbb Z_p^4\) for the [definite Pollock weight chart](cauchy_pollock_canonical_definite_pairing_20261210.md); write \(\beta_p=\beta_p(a_p)\) for the actual local density. In this product model, \(\prod_{7\le p\le Y}\beta_p\) tends almost surely to a finite positive variable \(B\) and converges in \(L^q\) for every \(0<q<2\). But \(\mathbb E B^2=\infty\), and the second moment of the truncated product grows **as a positive constant times \((\log Y)^{10}\)**. This is a product law on independent local weights, not a claim that a growing prime window for integer directions is independent.

## Ten rank-zero tubes determine the second moment

Use the [local rank and density analysis](pollock_definite_bad_prime_mean_and_moments_20261210.md). The rank-zero reductions form four coordinate axes and six opposite-pair lines, omitting the origin. These ten lines are disjoint on the primitive residue space. In each corresponding tube, \(h\ge1\) is the minimum of the three transverse valuations and \(\beta_p=p^h\gamma_p\) for the scaled form. The probability of depth exactly \(h\) in any one tube, conditional on primitivity, is
\[
 \frac{(1-p^{-1})(1-p^{-3})}{1-p^{-4}}\,p^{-3h}.
\]
Indeed the longitudinal coordinate is a unit and the three transverse coordinates are in \(p^h\mathbb Z_p\), but not all in \(p^{h+1}\mathbb Z_p\).

Conditional on exact depth \(h\), uniformly in \(h\),
\[
 \mathbb E[\gamma_p^2\mid\text{tube and depth}]=1+O(p^{-1}).
\]
For this, the scaled determinant is a unit times a product of four rescaled factors. On a coordinate tube these are the three small weights and \(N\), all divided by \(p^h\); on an opposite-pair tube they are the two small weights, \(S\), and \(N\), again divided by \(p^h\). The scaled linear factors are primitive, and the scaled \(N\) has a unit derivative in one coordinate, as in the local analysis. Before conditioning the scaled transverse triple to be nonzero modulo \(p\), each valuation has a geometric tail \(O(p^{-n})\), and the conditioning only divides probabilities by \(1-p^{-3}\). Hence the scaled determinant is a unit off a set of measure \(O(p^{-1})\), and the expectation of \((1+v_p(\det))^2\) on that exceptional set is \(O(p^{-1})\), by summing the four tail bounds. The unimodular binary-block bound applies even there because the scaled rank is at least two. On the good set the explicit unimodular formula gives \(\gamma_p^2=1+O(p^{-1})\).

Depth \(h=1\) in each tube therefore contributes \(p^{-1}+O(p^{-2})\) to \(\mathbb E\beta_p^2\). Depths \(h\ge2\) contribute \(O(p^{-2})\) in total. On the **non-tube** region the second moment is \(1+O(p^{-3/2})\): the good-prime character average from the [real-mass computation](weil_pollock_definite_archimedean_cubic_mass_20261210.md) applies to \(\beta_p^2=1+2\chi/p+O(p^{-2})\); the simple bad primes have density factor one; and the remaining bad strata contribute \(O(p^{-2})\) by the rank-at-least-two determinant-valuation bound squared. The squared bound follows from the same smooth-factor tails and pair intersections: for each factor only valuations at least two, or valuation one with a second vanishing factor, can contribute on this locus. Thus
\[
 \boxed{\mathbb E\beta_p^2=1+\frac{10}{p}+O(p^{-3/2}).}
\]
By independence and Mertens' product theorem this gives \(\mathbb E[\prod_{7\le p\le Y}\beta_p^2]\sim C(\log Y)^{10}\) with \(0<C<\infty\): the factors \((1-p^{-1})^{10}\mathbb E\beta_p^2\) differ from one by a summable error. The same exponent holds on dividing each factor by its mean.

## Convergence below the threshold

For \(1<q<2\), the same decomposition gives
\[
 \mathbb E|\beta_p-1|^q\ll_q p^{-q}+p^{-2}+p^{q-3}.
\]
The first term is the unimodular bound, the second is the higher valuation region of rank at least two (with the fixed moment of its determinant valuation), and the third is the rank-zero depth sum \(\sum_{h\ge1}p^{(q-3)h}(1+h)^q\). All three are summable over primes. Also \(m_p=\mathbb E\beta_p=1+O(p^{-3/2})\). The Taylor remainder of \(x^q\) at \(x=1\) on \(x\ge0\) is \(O_q(|x-1|^q)\), so \(\sum_p|\mathbb E[(\beta_p/m_p)^q]-1|<\infty\). The independent normalized products are a nonnegative mean-one martingale bounded in \(L^q\); they converge almost surely and in \(L^q\). Multiplying back the convergent positive means gives the claimed modes of convergence, including the smaller \(q\)'s.

For positivity of the limit, \(\mathbb P(v_p(D)\ge2)=O(p^{-2})\) implies that almost surely there are only finitely many higher-order bad primes. At simple bad primes the factor is one, and at good primes \(\log\beta_p=\chi/p+O(p^{-2})\). The good-prime character sum has \(\mathbb E[\chi\mathbf1_{p\nmid D}]=O(p^{-1/2})\); the independent centered terms have summable variances, so the logarithmic tail converges to a finite real number. The exceptional finite factors are almost surely positive: the diagonal interval-tiling midpoint at \(g=1\) gives a nonzero \(p\)-adic zero, nonsingular over \(\mathbb Q_p\) off the measure-zero determinant hypersurface, and hence a positive density by a local change of variables. Thus \(B>0\) almost surely.

Finally the mean-one normalized limit is an \(L^1\) martingale limit. If it had a finite second moment, conditional Jensen would bound every truncated second moment by that moment, contradicting the logarithmic divergence. Hence \(B\) lies in no \(L^q\) for \(q\ge2\). This is a stricter threshold than the single-prime threshold \(q<3\). In particular a second-moment argument for the actual integer-direction product would need additional information beyond the independent local model, whereas its first-moment prediction remains finite.
