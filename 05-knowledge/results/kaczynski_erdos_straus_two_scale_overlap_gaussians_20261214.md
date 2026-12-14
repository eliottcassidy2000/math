# Two fluctuation scales in the untrimmed Erdős–Straus row window

[Euler's seven-mode decomposition](https://github.com/eliottcassidy2000/abstract-structures/commit/6c6d4a1e967d592ddf74182663cfee2d203bdd71) orthogonalizes the occupations on a compact saturation band. Extending it to **every row** gives two genuinely different scales. Individually counted labels fluctuate on the scale of \(T\) (equivalently \(\log\log X\)), while pair and triple interactions fluctuate on the smaller scale \(\sqrt T\). Even the *unorthogonalized* overlap counts have a joint Gaussian limit on that smaller scale and are independent there of the three global label totals.

## Setting and result

Keep the untrimmed [three-label single-auxiliary-prime window](https://github.com/eliottcassidy2000/math/commit/118dc21bb6c9c319915c5b92b5d74c118a333af4): \(p\) is uniform among primes in \([X,2X]\) with \(p\equiv1\bmod4\), \(M=(\log X)^A\), rows \(m\equiv3\bmod4,\ 1<m\le M\); auxiliary prime interval \((Y,Z]\) and targets \(-1,-p,-p^{-1}\) as in that note. Put \(T=\log\log Z-\log\log Y\), \(h_m=1-\exp(-T/\phi(m))\), and write \(Y_{i,m}\in\{0,1\}\) for occupation by label \(i\). Use the exact finite deterministic row centers throughout. Let \(V=\prod_{\ell\ {\rm odd}}(1-1/\ell)^{-B_\ell}\), with independent \(B_\ell\) of mean \(1/\ell\), and let \(C=\mathbb EV/4\).

1. Normalize the three single totals \(\sum_m(Y_{i,m}-h_m)\) by \(\sqrt{CT\log M}\). Normalize each of the three pair modes and the triple mode \(\sum_m\prod_{i\in S}(Y_{i,m}-h_m)\), \(|S|\ge2\), by \(\sqrt T\). The resulting seven variables converge jointly to independent centered Gaussians. The singles have unit variance, and a mode of order \(k=2,3\) has limiting variance
\[
C J_k,\qquad
J_k=\int_0^\infty e^{-kx}(1-e^{-x})^k\frac{dx}{x^2}
=\sum_{j=0}^k(-1)^j\binom kj(k+j)\log(k+j).
\]
2. Alternatively, for \(|S|\ge2\), keep the **raw marked overlaps** \(R_S=\sum_m\prod_{i\in S}Y_{i,m}\) centered by \(\sum_m h_m^{|S|}\). On scale \(\sqrt T\), the three pairs and one triple converge jointly to a centered Gaussian with
\[
\Sigma_{S,S'}=C\big(K_{|S\cup S'|}-K_{|S|+|S'|}\big),\qquad
K_j=\int_0^\infty(1-e^{-x})^j\frac{dx}{x^2}
=\sum_{i=1}^j(-1)^i\binom ji i\log i,\quad j\ge2.
\]
The four-dimensional limit is independent of the three global singles on their larger scale. Its own coordinates need not be independent: distinct pairs have covariance \(C(K_3-K_4)>0\).
3. In particular, if \(U\) is the distinct union count and \(R_i\) the single-label totals, the overcount \(\sum_i R_i-U\), after subtracting the exact center \(\sum_m(3h_m^2-h_m^3)\), is Gaussian on scale \(\sqrt T\) with variance
\[
C(3K_2+6K_3-9K_4+6K_5-K_6-5K_3)
=C(3K_2+K_3-9K_4+6K_5-K_6).
\]
It is independent of the leading Gaussian fluctuations of the three single totals. The leading asymptotic \(3CT\log3\) for its mean is not substituted for the finite center at the smaller scale asserted here.

## Extend the independent row approximation to the whole window

For \(m\le T/(10\log T)\), the probability of nonoccupation by any given label is \(O(e^{-T/\phi(m)})\) with an arbitrary reciprocal-log-power error, by the single-row absence transfer in the [critical Gaussian proof](https://github.com/eliottcassidy2000/math/commit/b05e16357de048aa1365df3f311c28f35604654d). The argument needs just one target per row, so even the smallest moduli present no coincidence problem. Here \(T/\phi(m)\ge10\log T\); the total number of such vacancies is \(o_P(1)\) and their ideal expectation is \(o(1)\). Replacing all these rows by the saturated pattern changes every normalized statistic by \(o_P(1)\).

Above that cutoff, use the previous synthetic target rule when \(p^2=1\bmod m\), choosing three distinct unit targets on affected rows. For \(m\le T^2\), the expected number of affected rows is
\[
O\!\left(\sum_{m\le T^2}\frac{2^{\omega(m)}}{\phi(m)}\right)+o(1)=T^{o(1)}=o(\sqrt T).
\]
For \(m>T^2\), bound only affected **rows that have some hit before or after replacement**. Fixing the small-modulus root class, a prime in the auxiliary band sees at most six target residues for this purpose; the same first CRT moment and uniform Siegel–Walfisz give an expected total
\[
O\!\left(T\sum_{m>T^2}\frac{2^{\omega(m)}}{\phi(m)^2}\right)+o(1)=o(1).
\]
Use elementary subpower estimates in both tails. By Markov, all real versus synthetic discrepancies are negligible at scale \(\sqrt T\), hence also at the larger scale.

For the synthetic data, extend the [fixed-set absence transfer](https://github.com/eliottcassidy2000/math/commit/b05e16357de048aa1365df3f311c28f35604654d) to \(m\le M\). The proof is unchanged: for a fixed number \(j\) of row/label positions, the small lcm is at most \(M^j\), a fixed power of \(\log X\); each residue-class multiplicity is at most \(M^j\) times the auxiliary weight \(j^{\omega(b)}\). The same logarithmic saving absorbs these factors and the \(O(M^j)\) row choices. Total forbidden mass for the selected positions is \(O_j(T)\), so order \(O_j(T)\) Bonferroni with sufficiently large constant transfers absence to arbitrary reciprocal-log-power precision exactly as before. The resulting synthetic pattern law agrees in all fixed normalized moments with the array of independent rows, within which the three indicators are independent Bernoulli variables of means \(h_m\). The small saturated rows could equally be included in the ideal array because their total expected vacancies vanish.

This handles the two distinct tails differently: near zero almost all rows are full, whereas near infinity most rows are empty and one must count **affected hits**, not all possible moving-target coincidences.

## Covariance and the two scales

In the independent model, product-centered modes at a fixed row are orthogonal, using the mean-zero variable belonging to a symmetric difference of their index sets. A single has variance \(h_m(1-h_m)\), and its sum is \(CT\log M+o(T\log M)\): below \(T\) costs \(O(T)\); above \(T\), replace by \(T/\phi(m)\) at total cost \(O(T^2\sum_{m>T}\phi(m)^{-2})=O(T)\), then use the reciprocal-totient harmonic sum. For modes of order at least two, the sums of variances divided by \(T\) converge using CRT averaging on compact \(m/T\) intervals and the integrable tails: discard \(m<\delta T\) at cost \(O(\delta)\), and \(m>DT\) at cost \(O(D^{-1})\) by the same square-rate bound. Substitute \(x=V/z\) in the resulting integral and use Tonelli; the arithmetic factor is \(C\).

For raw overlaps, the row covariance is \(h_m^{|S\cup S'|}-h_m^{|S|+|S'|}\); its scaled sum uses the same compact convergence and tail bound. The cross-covariance with a single indicator is zero if its label is outside \(S\), and otherwise is \(h_m^{|S|}(1-h_m)\); its sum is \(O(T)\). After the two different normalizations it tends to zero. The degree-two and degree-three covariance constants are finite by \(K_j\)'s integrability at zero and infinity. The log formulas for both \(J_k\) and \(K_j\) follow by integration by parts and the finite Frullani identity, since the relevant exponential coefficients kill the boundary terms at zero. For the union overcount use inclusion–exclusion: centered, it is the sum of the three centered raw pairs minus the centered triple. Its variance is
\[
3(K_2-K_4)+6(K_3-K_4)+(K_3-K_6)-6(K_3-K_5)
=3K_2+K_3-9K_4+6K_5-K_6
\]
times \(C\). Each triangular-array row contribution is uniformly bounded before normalization, and the smallest normalization tends to infinity. Lindeberg or mixed moments therefore gives the stated joint Gaussian laws for the ideal array; fixed-moment transfer and the negligible real/synthetic discrepancies finish them for primes.

**Archive draws.** [Discrete Gaussian quadrature of apex Gram modes](https://github.com/eliottcassidy2000/math/commit/767413bd6c4e92084973f4bce4211d0d3920c4d4) separates exact loss of a mode from a projection that merely hides it. [Petersen Kempe repair packs](https://github.com/eliottcassidy2000/math/commit/e7c7d878c1bdccf201c845d7739233a1561720ea) separate partitioning all legal candidates from the availability of one move; here ordinary and priority labels likewise have different covariance constraints. [Crossed-phase Möbius Gaussian tests](https://github.com/eliottcassidy2000/math/commit/121d7c9c358e5950f67036ee0ba127935a4ab6de) motivate choosing distinct scales before taking a Gaussian read; no RH implication is used.
