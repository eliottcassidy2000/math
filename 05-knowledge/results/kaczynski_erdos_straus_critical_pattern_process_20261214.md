# A joint Gaussian process at near-quarter saturation

[Parmenides's local Gaussian law](https://github.com/eliottcassidy2000/abstract-structures/blob/459bc9f4dfa53c70cc08271f32cb9eb969069338/abstract-concepts/erdos242-critical-saturation-band-local-gaussian.md) gives Bernoulli, not Poisson, variance in one short band for one label. The [untrimmed three-label law and spatial profile](https://github.com/eliottcassidy2000/math/commit/118dc21bb6c9c319915c5b92b5d74c118a333af4) locate the overlaps on the larger Gaussian scale. At the *critical* scale one can keep all three labels, all patterns of overlap, and all band endpoints at once. The result distinguishes independent marginal label fluctuations from the negative correlations of priority labels.

## Statement

Use the same prime sampling and three targets as those sources: \(p\) uniform prime in \([X,2X]\), \(p\equiv1\bmod4\); \(Y=\exp((\log X)^\varepsilon)\), \(Z=\exp(\log X/(\log\log X)^3)\), \(0<\varepsilon<1\). Set \(T=\log\log Z-\log\log Y\). For fixed \(0<c<d<\infty\), use rows with \(cT\le m\le dT,\ m\equiv3\bmod4\), as always \(x=(p+m)/4\). Let \(J_m\subseteq\{0,+,-\}\) be its set of occupied labels, including the empty pattern. For \(u\in[c,d]\) and each of the eight subsets \(S\), define
\[
G_{X,S}(u)=T^{-1/2}\sum_{cT\le m\le uT,\;m\equiv3\bmod4}
\left({\bf1}_{J_m=S}-\pi_{S,m}\right),
\quad \pi_{S,m}=(1-e^{-T/\phi(m)})^{|S|}e^{-(3-|S|)T/\phi(m)} .
\]
These processes jointly converge to a continuous Gaussian process starting at zero with independent increments. Its covariance increment on \([u,v]\) is
\[
\frac14\int_u^v \mathbb E\left[\operatorname{diag}\pi(z,V)-\pi(z,V)\pi(z,V)^{\mathsf T}\right] dz,
\qquad
\pi_S(z,V)=(1-e^{-V/z})^{|S|}e^{-(3-|S|)V/z},
\]
where \(V\) is the independent odd-prime totient-ratio Euler product from the earlier law. Piecewise linear interpolation can be used, or the same weak limit in Skorokhod space for the step processes. The center is the displayed **finite sum**, not its leading integral substituted at \(\sqrt T\) precision.

Linear projection gives jointly independent Gaussian processes for the three individual *nonexclusive* label counts, because the Bernoulli coordinates are independent at each fixed \(z,V\); each variance density is \(\tfrac14\mathbb E[e^{-V/z}(1-e^{-V/z})]\). In contrast a priority rule allocates a row to just one label, with probabilities \(e^{-(i-1)V/z}(1-e^{-V/z})\), \(i=1,2,3\). Off-diagonal covariances in that projection are negative. Averaging the conditional covariance, rather than forming the covariance of the averaged vector, is essential: the arithmetic row profile is fixed, not an additional random draw common to an entire window.

## Actual primes: remove coincidences, then transfer absence at fixed sets

For the proof first define synthetic targets: whenever the original three targets coincide in a row, replace them by any three different reduced residues mod \(m\), chosen as a function of \(p\bmod m\). This is possible for all sufficiently large \(X\) on the present window. The affected row must have \(p^2=1\bmod m\). There are \(2^{\omega(m)}\) such reduced residues for odd \(m\). Siegel–Walfisz, or the small-modulus cases of the source's transfer with its arbitrary log-power saving, gives
\[
\mathbb E\#\{\text{affected rows}\}
\ll\sum_{cT\le m\le dT}\frac{2^{\omega(m)}}{\phi(m)}+o(1)
=T^{o(1)} .
\]
Here elementary subpower bounds suffice. Thus original and synthetic process vectors differ uniformly by \(o_P(1)\). This removal uses the number of affected **rows**, not their potentially repeated witnesses.

Consider any fixed set of at most \(j\) synthetic row/label pairs. We claim that the probability all are absent agrees, to arbitrary log-power precision, with the product of their Poisson absence probabilities \(\exp(-T/\phi(m))\). Extend [Parmenides's weighted fixed-row absence argument](https://github.com/eliottcassidy2000/abstract-structures/blob/459bc9f4dfa53c70cc08271f32cb9eb969069338/abstract-concepts/erdos242-critical-saturation-band-local-gaussian.md) by first fixing the residue of \(p\) modulo the lcm \(D\) of the finitely many residuals in that set. Here \(D=O_j(T^j)\). At each auxiliary prime \(q\), at most \(j\) distinct roots are forbidden: different \(m\)'s are different roots because \(q>M\), and the synthetic construction makes targets disjoint for different labels in a single row. The model union mass is the sum of the individual intensities to arbitrary log-power precision, by uniform Siegel–Walfisz in \(m\le dT\). The product error replacing the absence product by its exponential is \(O_j(\sum_{q>Y}q^{-2})\).

To transfer the product, use even and odd Bonferroni truncations of degree \(O_j(\log\log X)\) with the implied constant as large as needed for a fixed error power. The omitted model tail is smaller than that prescribed power since the total mean for the chosen pairs is \(O_j(\log\log X)\). A term at squarefree auxiliary modulus \(b\) specifies at most \(j^{\omega(b)}\) residue classes per fixed small residue, with counting modulus \(4Db\); the largest modulus is \(X^{o(1)}\). The [Bombieri–Vinogradov estimate in Maynard's sieve](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p07-p.pdf#page=8) and Cauchy–Schwarz absorb these weights: the square-weight factor is bounded using \(j^{2\omega(b)}=\tau_{j^2}(b)\) on squarefree \(b\) and a trivial \(O(X/b)\) count error, whose weighted harmonic sum is only a fixed power of \(\log X\). Summing the \(O_j(T^j)\) small classes does not change arbitrary log-power savings. The small-residue class itself has its usual uniform-unit main term, and the resulting model absence probability is independent of that class to the same precision. Thus averaging those classes proves the claim. Fixed finite joint pattern probabilities follow by ordinary inclusion–exclusion on absence events.

## Process convergence and arithmetic averaging

The transfer proves that every fixed normalized mixed moment on any selected sums of rows, including all sums of up to \(O(T)\) rows, agrees to \(o(1)\) with an independent array of pattern-valued variables of probabilities \(\pi_{S,m}\). In fact the error before normalization is smaller than any prescribed log power, because \(O(T^j)\) row tuples only occur at a fixed \(j\). In the independent model all summands are bounded. The multivariate Lindeberg argument, or expansion into centered pairings for each fixed moment, gives Gaussian finite-dimensional limits for increments with the corresponding finite row covariance sums.

For the covariance averages, the joint empirical law of \(m/T\) and \(m/\phi(m)\) over \([c,d]\) is \(dz/4\) times the law of \(V\). Truncate the prime factors, apply CRT and summation in \(m/T\), then remove the truncation using the positive divisor expansion and convergent Euler-product tail, exactly as in the [spatial occupancy profile](https://github.com/eliottcassidy2000/math/commit/118dc21bb6c9c319915c5b92b5d74c118a333af4). The matrix entries are bounded uniformly Lipschitz functions of the ratio on compact \(z\)-intervals away from zero. This yields the displayed covariance.

For tightness the centered fourth moment of an independent sum over \(b\) rows is \(O(b^2+b)\). Transfer at order four preserves this bound up to an error smaller than any log power, uniformly over the endpoints. On the row grid this bounds the normalized increment fourth moment by \(O((|v-u|+1/T)^2)\). After linear interpolation, gaps at least one grid step have bound \(O(|v-u|^2)\); below a grid step the increment is a fraction of at most two bounded row increments, and \(O(T^2|v-u|^4)\le O(|v-u|^2)\). The Kolmogorov tightness criterion now applies. The synthetic-to-real correction was uniform over endpoints, completing the result.

**Scope.** This is for fixed compact intervals in the scaled residual coordinate, and the labeled single-auxiliary-prime certificates. It is neither a fluctuation theorem for all Egyptian fraction representations nor an all-prime solution.

**Archive draws.** [Translative simplex packing](https://github.com/eliottcassidy2000/math/commit/cc2a741b7e14507a9c46ac57073bcbaa3937e8a3) distinguishes a packing cutoff from the exact shape of its cells. [Physical Catalan losses](https://github.com/eliottcassidy2000/math/commit/b11122817b5d97ed406f7209375038cd945669ce) insist on counting the page assigned to an actual center, here a reminder to count the physical occupied row only once per pattern. [Anchored Hadamard balance](https://github.com/eliottcassidy2000/math/commit/6d1ba62434979c2feed93e7f9b7d2077ab6d2dbe) isolates which common gauge keeps an addressed pattern uniform; here the synthetic target choice is an explicit device for avoiding duplicate labels without shifting the process limit.
