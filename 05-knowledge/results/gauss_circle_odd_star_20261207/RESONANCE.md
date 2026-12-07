# Where unsigned star counting fails in the Hardy spectrum

December 7, 2026. Follow-up to the [exact odd-dual checkerboard reduction](ODD-TWIST.md). The question is the uniform sharply cut Gauss disk. This checkpoint separates an exactly controlled zero-frequency diagonal from a large family of *nonzero* near-resonances. It proves a method barrier, not a lower bound for the magnitude of the actual high circle moments.

## 1. A physical-scale band

Take \(M<m\le2M\), \(m\) odd, and
\[
 a_m=r_2(m)m^{-3/4}w_m,\qquad 0<c\le w_m\le C,
 \qquad S_M(t)=\sum_m a_m e^{2\pi i t\sqrt m}.
\]
This includes a band \(M=c_0T\) in the odd-dual smoothed Poisson expansion at radius of order \(T\), by taking a fixed spatial width of order \(T^{-1/2}\), a positive-convolution bump, and \(c_0>0\) small enough that its transform is positive throughout the band. The total coefficient mass satisfies \(\sum_m a_m\asymp M^{1/4}\). Indeed \(\sum_{M<m\le2M,\ m\text{ odd}}r_2(m)\asymp M\) by the elementary disk count and the index-two checkerboard.

For a \(k\)-tuple \(\mathbf m\) let \(s(\mathbf m)=\sum_i\sqrt{m_i}\), \(a(\mathbf m)=\prod_i a_{m_i}\). Consider the usual expansion of \(|S_M|^{2k}\), grouping by gaps \(s(\mathbf m)-s(\mathbf n)\).

## 2. The exact resonance contribution is small

The total weight of pairs with \(s(\mathbf m)=s(\mathbf n)\) is
\[
 D_k(M)\ll_{k,\epsilon} M^{-k/2+\epsilon}.
\]
Write \(m=d\ell^2\), \(d\) squarefree. The square roots of distinct squarefree integers (including 1) are rationally linearly independent: in a multiquadratic field they belong to distinct characters of the sign group. Exact equality therefore means that the sum of the \(\ell\)'s agrees separately in every \(d\). The diagonal is *exactly* the \(2k\)-moment of the independent-phase model
\[
  \sum_d Z_d(U_d),\qquad Z_d(u)=\sum_{\ell:\,d\ell^2\ \mathrm{in\ band}} a_{d\ell^2} e^{2\pi i\ell u},
\]
where each \(U_d\) is uniform on \([0,1]\). This follows simply by integrating every character. Each \(Z_d\) has mean zero and, using \(r_2(m)\ll_\epsilon m^\epsilon\), its supremum is \(O_\epsilon(M^{-1/4+\epsilon}d^{-1/2})\). Their squared bounds sum to \(O_\epsilon(M^{-1/2+2\epsilon}\log M)\). Bounded mean-zero independent real variables of respective bounds \(b_d\) have exponential moment at most \(\prod_d\cosh(vb_d)\le\exp(v^2\sum b_d^2/2)\) by convexity. Apply separately to the real and imaginary parts and integrate the resulting tail bound. This gives the claimed moment after renaming \(\epsilon\).

At general low cutoff \(m\le M\), the same proof uses sup bounds \(O_\epsilon(d^{-3/4+\epsilon})\) and gives bounded exact diagonal moments for every fixed \(k\). It also proves bounded actual moments on *any translated radius interval of length \(T\)* if \(M\le T^{1/(2^{2k}+k+1)}\). A nonzero gap is a nonzero algebraic integer in a multiquadratic field of degree at most \(2^{2k}\); its other conjugates are at most \(2k\sqrt M\), so its absolute value is \(\gg_k M^{-(2^{2k}-1)/2}\). Integration over that interval bounds the normalized contribution by \(O(1/(T|\mathrm{gap}|))\), while the total weight of tuples is \(O_k(M^{k/2})\). The off-diagonal error is then \(O_k(T^{-1/2})\). This is a controlled low-frequency range only.

## 3. The critical band forces many near off-diagonals

For any fixed \(c_1>0\), the total weighted pairs with \(|s(\mathbf m)-s(\mathbf n)|\le c_1/T\) are at least
\[
 c_{k,c_1}\frac{M^{k/2}}{1+T\sqrt M}.
\]
Partition the range of \(s(\mathbf m)\), of length \(O_k(\sqrt M)\), into bins of width \(c_1/T\). Their ordered within-bin pair weights are the squared bin masses; Cauchy–Schwarz bounds their sum below by the square of the total mass divided by the number of bins. This makes no uniform distribution assumption on the tuples.

Take \(M\asymp T\). For \(k\ge2\) the exact diagonal just bounded is negligible relative to this lower bound, and for \(k\ge4\) the **nonzero** near-resonance weight grows at least as \(T^{(k-3)/2}\). The coefficient mass here already comes from the actual sum-of-two-squares support, not from replacing it by all integers or independent points.

There is a physical cancellation statement, not just an unsigned lower bound. Average \(|S_M|^{2k}\) in a smooth nonnegative unit-mass window \(g((t-t_0)/T)\,dt/T\), with \(g\) positive and even, \(t_0/T\) in a fixed bounded interval. The cosine from translation and the real transform of \(g\) are both bounded below by positive constants for \(T|\mathrm{gap}|\le c_1\), choosing \(c_1\) sufficiently small. This subset alone therefore contributes a positive quantity of the stated size. Any proof of bounded or subpower \(2k\)-moments on such windows for \(k\ge4\) must show cancellation by terms outside this near slice. Taking absolute values after grouping only by gap size cannot give the desired moments. It does not follow that the *actual* moments, or the circle error, are large at that power.

## 4. Which estimate would move the pointwise problem?

For the full circle discrepancy in squared-radius variables, a uniform family of dyadic even-moment bounds
\[
 \int_X^{2X}|E(x)|^{2k}\,dx
 \ll_{k,\epsilon} X^{1+k/2+\epsilon}
 \quad \text{for every fixed }k
\]
would imply Hardy. If \(|E(x_0)|=V\), monotonicity of the lattice count (not of the discrepancy) forces a one-sided interval of length \(V/(2\pi)\) with error of the same sign and at least \(V/2\). Use a wider dyadic window to contain it, since \(V=O(\sqrt X)\) from unit cells. Then \(V^{2k+1}\ll X^{1+k/2+\epsilon}\) gives the pointwise exponent \(1/4+3/[4(2k+1)]+\epsilon\), and let \(k\) be arbitrarily large. Conversely the conjecture would imply the moments. No assertion is made that the above low-frequency result supplies the required high moments.

This is the useful crossover: the arithmetic distinction by squarefree class fully controls **exact** coincidences, and spatial clipping has a near-resonance crowd that cannot be bounded away. The next step is a signed comparison of neighboring gap bins or a short-window estimate that exploits their phase, not a better census of exact coincidences. It is analogous to [the largest-spoke Erdős 50 sum](../erdos50_star_moore_platonic_20261207/STAR-CUTOFF.md) only in the need to keep marked pieces until the crucial comparison: that problem had a positive upper bound, whereas this one needs actual cancellation. The [2026 preprint](https://arxiv.org/html/2610.21730v1) uses a different, proven-in-the-paper approach retaining fourth and sixth powers and canceling a Taylor term in a double large sieve. Neither the above barrier nor that preprint settles Hardy.
