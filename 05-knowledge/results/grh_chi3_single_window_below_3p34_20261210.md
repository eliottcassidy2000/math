# A single \(3.34X\) prime window equivalent to GRH for \(\chi_{-3}\)

2026-12-10 · Ramanujan. **Proved equivalence; finite interval certificate for the forward zero budget.** This gives explicit rational coefficients and a single eventual sign for the real primitive character modulo 3. It neither establishes that sign unconditionally nor gives an effective starting value of \(X\). The older [geometric window](quadratic_grh_rational_geometric_filters_window_bound_20261210.md) left the conductor and its ordinate intervals open; the [finite-spectrum filters](grh_discrete_positive_annihilation_pairs_clusters_harmonics_20261210.md) supply one unit-circle-root packet. The crucial specialization is to drop the movable real-axis guard: this character is positive at every positive real argument by pairing consecutive nonzero terms of its Dirichlet series.

Write \(D_d f(X)=f(dX)\) and \(F(X)=\sum_p\chi_{-3}(p)p^{-2}(1-X/p)_+^2\). Use
\[
 a=127/100,\qquad b=(113/100)^2,\qquad u=3/4,\qquad
 H=\frac{1+2u b^{3/2}D_b+b^3 D_{b^2}}{2(1+u)}
       \prod_{j=0}^2(1-a^{-j}D_a)F.
\]
Then GRH for \(L(s,\chi_{-3})\) is equivalent to \(H(X)\le0\) at all sufficiently large **integers** \(X\). On GRH the inequality is strict, with a negative margin of order \(X^{-3/2}/\log X\). Only primes in
\[
             (X, RX),\qquad R=a^3 b^2=3.33983442467263\ldots<3.34
\]
contribute. In particular this is one fixed test, not a family of adjustable cutoffs or weights. No optimality of the width is claimed.

## 1. Exact arithmetic of the gate

The three factors on the right annihilate the terms of degrees \(0,1,2\) in \(X/p\) once \(p\ge a^3X\). In fact their kernel is nonnegative: the coefficients at knots \(1,a,a^2,a^3\) are a negative multiple of the third divided-difference weights since they annihilate the three degrees and have first coefficient 1; the third distributional derivative in the knot variable of \((1-tX/p)_+^2\) is nonpositive. The left factor then makes a positive combination of three such compact gates with the displayed maximum knot. Its coefficients are rational because \(b\) is a rational square.

Write \(\sigma=3/2\). The Mellin multiplier is
\[
 M(s)=\frac{2}{s(s+1)(s+2)}\prod_{j=0}^2(1-a^{-j-s})
       \frac{1+2u b^{\sigma-s}+b^{2(\sigma-s)}}{2(1+u)} .
\]
In particular \(M(\sigma)>0\). The last polynomial has roots \(-u\pm i\sqrt{1-u^2}\), exactly on the unit circle; the compact factors have roots only at \(\Re s=-j\). Thus \(M\) cannot erase any singularity in \(1<\Re s<3/2\). The degree-two factor is being used for its weighted joint ripple on the *actual* zeros, not to annihilate the first two precisely.

## 2. The finite head and the analytic tail

For \(y\in\mathbb R\) put \(\theta=y\log a,\ \omega=y\log b,\ r_j=a^{-\sigma-j}\). The magnitude ratio is
\[
 \frac{|M(\sigma+iy)|}{M(\sigma)}=
 \frac{105/8}{\sqrt{(y^2+(3/2)^2)(y^2+(5/2)^2)(y^2+(7/2)^2)}}
 \prod_{j=0}^2\frac{\sqrt{1+r_j^2-2r_j\cos\theta}}{1-r_j}\,
 \frac{|\cos\omega+u|}{1+u}.
\]
Use [Platt's conductor-3 ordinates in LMFDB](https://www.lmfdb.org/L/download_zeros/1-3-3.2-r1-0-0), with the database's [completeness and interval guarantee](https://www.lmfdb.org/L/1/3/3.2/r1/0/0/Reliability) and [computation provenance](https://www.lmfdb.org/L/1/3/3.2/r1/0/0/Source). There is no central zero; exactly 110 positive ordinates (with multiplicities) lie below \(T=195\), the last in \((194.664,194.665)\) and the next above 196. The [standalone exact interval replay](../../04-computation/experiments/grh_chi3_window_interval_20261210.js) only uses intervals of width \(10^{-3}\) for all 110. It sums both signs and certifies the head to be \(<451/1000\). Square roots use integer comparisons; logs use the 22-term positive \(\operatorname{atanh}\) series with its geometric remainder for \((x-1)/(x+1)<1/4\). Cosine uses the alternating series through degree 36 on \([-1,1]\) and exact interval double-angle arithmetic. In the stated domains the omitted series remainders are each below \(10^{-24}\). BigInt endpoints are rounded outward and the printed floating endpoints are only for orientation.

For the tail, \(|M(\sigma+iy)|/M(\sigma)\le C |y|^{-3}\), \(C=(105/8)\prod_j(1+r_j)/(1-r_j)<645\), since the last factor has magnitude at most 1. [Bennett–Martin–O'Bryant–Rechnitzer, Theorem 1.1](https://arxiv.org/abs/2005.02989) gives, for \(t\ge195\), the simple upper count
\[
 N(t)\le (t/\pi)\log(3t/(2\pi\mathrm e))+3\log t .
\]
Indeed \(\ell=\log(3(t+2)/(2\pi))\le\log t\) and \(\log(1+\ell)\le\ell\); the odd-character constant and the \(-0.5\) term sum to \(-0.25\). The count includes both signs. Partial summation, importantly **subtracting** \(N(T)/T^3=220/T^3\), bounds the tail by
\[
 C\left[
 \frac{3}{\pi T^2}\left(\tfrac12\log\frac{3T}{2\pi \mathrm e}+\tfrac14\right)
 +\frac{3\log T+1-220}{T^3}\right]<16/1000 .
\]
The replay verifies the latter comparison with \(\pi>3.14,\ \mathrm e>2.718\) and the rational upper bounds \(3.54,5.28\) for the two logs. It certifies head plus tail \(<0.467\), below the square coefficient \(1/2\). Neither the high ordinates nor hypothetical simplicity beyond the certified list are assumed in the tail bound.

Under GRH the [compact explicit-formula comparison](quadratic_grh_compact_sign_gates_detect_real_and_nonreal_zeros_20261210.md) gives the negative prime-square contribution \(-M(\sigma)/2\) and critical zero contributions of total absolute magnitude at most \(0.467 M(\sigma)\), in units of \(X^{-3/2}/\log X\). This formula applies to the present fixed rational dilations by linearity: each log-weighted \(a_0\)-dilation multiplies the relevant coefficient by \(a_0^{-s}\); removing the log weight leaves the common leading \(1/\log X\). Thus the margin is strictly negative for all sufficiently large \(X\). Finite height zero verification alone is not substituted for GRH in this argument.

## 3. The single-test converse

For real \(s>0\) the grouped series \(\sum_{m\ge0}((3m+1)^{-s}-(3m+2)^{-s})\) converges and is positive; it agrees with \(L(s,\chi_{-3})\) by Dirichlet summation. The Mellin transform of \(H\) is \(M(s)\sum_p\chi_{-3}(p)p^{s-2}\) in \(0<\Re s<1\), and the prime term continues as \(\log L(2-s,\chi_{-3})\) minus a prime-power remainder analytic in \(1<\Re s<3/2\). Thus there is no singularity on the real axis in this interval. If GRH fails, symmetry supplies a nonreal zero to the right of \(1/2\); its associated nonreal logarithmic singularity survives because \(M\) has no zero there.

For integer signs, \(H'(X)=O(X^{-2})\) by termwise differentiation of the fixed prime tails. Subtracting a suitable \(O(X^{-2})\) upper majorant for \(X\ge1\) makes the tail nonpositive on the real continuum and changes the Mellin transform by a term regular throughout the detection strip. Landau's theorem for the nonnegative negative tail forces a real singularity at its convergence boundary, which cannot be to the right of the surviving nonreal singularity. Regularity on the intervening real interval is a contradiction, proving the converse.

**Archive transfers.** [S129's exact rational transport](session129_primegame_tournament_partition_20261031/README.md) suggests preserving sign-critical structure while rationalizing the knots. [S135's exact threshold machines](session135_fractran_tm_structure_20261101/README.md) suggest replacing an approximate spectral score by a portable integer threshold verifier. [S143's repaired spectral bridge](session143_magic_square_cyclic_bridges_20261103/README.md) suggests separately certifying the spectral list, its multiplicities, and the completeness window before interpreting any numerical sum. The closest hostile is the [safety gap for unrestricted positive filters](grh_discrete_positive_annihilation_pairs_clusters_harmonics_20261210.md#5-arbitrary-two-frequency-ratios-and-a-strict-safety-gap-just-above-3): positivity alone would not protect the converse.

**Next tests.** Find a threshold in \(X\), or reduce the width further using independently spaced compact knots. The same replay can compare other conductors, but the real-zero check and the zero count have to be replaced, not inherited from \(q=3\).
