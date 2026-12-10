# Disjoint monomial blocks lift exactly when their denominator costs can be partitioned

[Gauss's disjoint-block bounds](slack_seminar_disjoint_monomial_zero_sets_optimal_walsh_lifts_20261210.md) leave one bit between the autocorrelation lower bound and the two-phase construction for three disjoint cubics. The two-phase construction in fact always gives the **exact** minimum for disjoint monomials. Three disjoint cubics require amplitude **32**, not 16.

Let \(Q=\sum_{i=1}^m M_i\) modulo two, where \(M_i\) is a nonconstant product of \(k_i\) coordinate bits and the blocks are disjoint. Write \(w_i=k_i-1\). Either choice of required support, \(Q=0\) or \(Q=1\), admits an integer signal with Walsh values \(0,\pm q\) and exactly that nonzero support if and only if
\[
v_2(q)\ \ge\
1+\min_{I\subseteq[m]}\max\!\left(\sum_{i\in I}w_i,\ \sum_{i\notin I}w_i\right).
\]
In particular this gives the amplitude for arbitrary mixtures of degrees, not just when the total denominator cost splits evenly. For \(m\) disjoint cubics the minimum is \(2^{1+2\lceil m/2\rceil}\).

## Sufficiency: two phases

Write \(j=v_2(q)\). For a single monomial on \(k_i\) bits, its phase is \(1-2\mathbf1_{\text{rare point}}\), whose normalized inverse Walsh coefficients have denominators dividing \(2^{k_i-1}\). The denominator bounds multiply on disjoint blocks. If a partition gives both sums at most \(j-1\), use the sum (or difference) of the phases from its two parts, multiplied by \(q/2\). This has the specified zero set and an integer inverse. The two parts need not have the same dimension, only sufficiently small costs.

## Necessity: average on the odd orbits and then compare complementary frequencies

Translate the rare point in each block to the vector zero. Identify block \(i\) with the additive group of \(\mathbb F_{2^{k_i}}\), and average the alleged signed spectrum over the independent multiplicative groups of those blocks. They fix zero and are transitive on the nonzero labels. Each orbit has odd size. The associated affine changes of frequencies preserve spatial integrality, so the averaged inverse is integral over the ring \(\mathbb Z_{(2)}\) of rationals with odd denominator.

Divide the averaged spectrum by \(q\). It is now a function \(E(z_1,\ldots,z_m)\) of the \(m\) **outcome bits** \(z_i=\mathbf1_{x_i=0}\). On the required parity class it has odd numerator and odd denominator, being an average of an odd number of signs; on the other parity class it is zero. Write its unique multilinear expression
\[
E(z)=\sum_{T\subseteq[m]}c_T \prod_{i\in T}z_i,\qquad c_T\in\mathbb Z_{(2)}.
\]

In the original frequency space the normalized inverse of \(\prod_{i\in T}z_i\) is \(2^{-\sum_{i\in T}k_i}\) times the indicator of the spatial points whose nonzero blocks are contained in \(T\). Therefore evaluating the averaged spatial inverse on a point with precisely the nonzero blocks \(S\) gives the sum of \(q\,c_T\,2^{-\sum_{i\in T}k_i}\) over \(T\supseteq S\). All these sums are integral in \(\mathbb Z_{(2)}\), so Boolean Möbius inversion gives the individual valuations
\[
v_2(c_T)\ \ge\ \sum_{i\in T} k_i-j.
\]

Now take the normalized Walsh transform of \(E\) on the much smaller **outcome cube**. At frequency \(S\) it equals
\[
(-1)^{|S|}\sum_{T\supseteq S} 2^{-|T|}c_T.
\]
If \(\sum_{i\in S}w_i\ge j\), every term is in \(\mathbb Z_{(2)}\) by the valuation inequality. But \(E\) is supported on one parity class; its outcome Walsh coefficients at \(S\) and \(S^c\) are therefore equal up to a common sign. If no partition has both costs at most \(j-1\), every complementary pair has at least one integral coefficient, so **all** normalized outcome Fourier coefficients are integral in \(\mathbb Z_{(2)}\).

That is impossible. Inverting on the outcome cube would make every \(E(z)\) congruent modulo two to the same sum of its normalized Fourier coefficients (all characters are one modulo two). In fact \(E\) is odd on one parity class and zero on the other. This proves necessity for arbitrary signs before averaging, not merely for signs that are constant on the rare-point orbits.

## Consequences

* Three cubics have costs \(2,2,2\), whose best split is \(2+4\). Thus \(v_2(q)=4\) fails despite satisfying the autocorrelation and Boolean-degree tests. Amplitude \(2^5=32\) works.
* More generally the odd number of cubics that eludes evenly split autocorrelation arguments always costs exactly one extra bit. Quadratic blocks have cost one and can absorb that imbalance when present in the appropriate parity.
* The obstruction uses the same local outcome pattern as the two-phase construction, but tests it twice: first through valuations of the original spatial slices, then in the parity symmetry of the complementary outcome frequencies. This is what forces a genuine partition of costs rather than merely a bound on their sum.
