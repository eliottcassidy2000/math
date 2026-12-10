# Erdős 50: synchronized bilateral mass spikes at every local exponent

Let \(\mu\) be the law of \(W=\sum_p X_p\log(p/(p-1))\), with independent \(\Pr(X_p=1)=1/p\). For each \(0\le\alpha\le1\), in every nonempty open interval \(J\subset(0,\infty)\) there is a set of Hausdorff dimension \(\alpha\) on which **both one-sided lower local dimensions equal \(\alpha\)**, and the two one-sided upper densities are infinite along the **same sequence** of radii. At \(\alpha=1\) the synchronized lower bounds on the two density quotients can exceed any prescribed nondecreasing subpower gauge, still on a set of full Hausdorff dimension in \(J\).

This strengthens the [one-sided prime Cantor construction](heraclitus_erdos50_prime_cantor_local_dimension_spectrum_20261210.md). It excludes finite derivatives on these sets, not at every point of the distribution; [Erdős 50](https://www.erdosproblems.com/50) is not settled. Changing coordinates to \(e^{-W}\) gives the same bilateral statements for the limiting totient-ratio law.

## 1. Place two mass packets on opposite sides of an infinite address

Write \(w(p)=\log(p/(p-1))\) and \(w(d)=\log(d/\varphi(d))\) for squarefree \(d\). Choose a fixed finite address \(d_0\) with \(w(d_0)\) strictly inside \(J\) (finite large-prime sums are dense). Beyond it choose one prime \(q_j\) per window \([Y_j,2Y_j]\), with \(Y_{j+1}\ge BY_j^2\) for a fixed sufficiently large \(B\). Start \(Y_1\) large so that the whole address set stays in \(J\). For \(x=w(d_0)+\sum_j w(q_j)\), put \(d_n=d_0\prod_{j\le n}q_j\), and at stage \(n\) write \(Y=Y_{n+1}\). Uniformly over the address choices,
\[
                  \frac{1}{2Y}\le x-w(d_n)\le \frac{2}{Y}
\]
for large \(n\), by the next chosen prime and the much smaller remaining tail.

For the left packet, specify exactly the primes of \(d_n\) through \(Y\). This has probability
\[
            \frac{1}{\varphi(d_n)}\prod_{p\le Y}(1-1/p)
                    \asymp\frac{1}{\varphi(d_n)\log Y}.
\]
The independent tail through primes above \(Y\) is at most \(1/(4Y)\) with probability tending to one, by its mean \(O((Y\log Y)^{-1})\). This puts the packet to the left of \(x\).

For the right packet, specify the same prefix \(d_n\) **and exactly one additional prime**
\[
                          Y/8\le p\le Y/4
\]
through \(Y\), with all others omitted. This band lies above the earlier chosen primes. Its increments lie between \(4/Y\) and \(9/Y\) for all sufficiently large \(Y\); thus with the same quiet tail it puts the packet to the right of \(x\). The events for different additional primes are disjoint. By the prime number theorem their total probability, before the independent quiet tail, is
\[
  \frac{1}{\varphi(d_n)}\prod_{p\le Y}(1-1/p)
                      \sum_{Y/8\le p\le Y/4}\frac1{p-1}
             \asymp \frac{1}{\varphi(d_n)(\log Y)^2}.
\]
In particular, at the common radius \(r_n=11/Y_{n+1}\),
\[
       \min\{\mu([x-r_n,x]),\mu([x,x+r_n])\}
                   \gg \frac{1}{\varphi(d_n)(\log Y_{n+1})^2}.          \tag{1}
\]
One additional prime costs only a logarithm after summing the whole band, not a power of the scale. An individual alternative address would not prove this.

## 2. Exact bilateral dimensions

Let \(\log Y_{n+1}/\log Y_n\to A\) for \(2\le A<\infty\), and put \(\alpha=1/(A-1)\). The Euclidean separation between distinct choices at level \(j\) is \(\gg Y_j^{-2}\), by differentiating \(w(t)\), and subsequent changes are \(O(Y_{j+1}^{-1})\); our choice of \(B\) keeps at least half the separation. The number of primes at level \(j\) is \(Y_j^{1+o(1)}\). The uniform product probability \(\nu\) therefore gives each level-\(n\) cylinder weight \(Y_n^{-A/(A-1)+o(1)}\). To see the exponent, divide \(\sum_{j\le n}\log Y_j\) by \(\log Y_n\); the preceding log scales approach a geometric progression with ratio \(1/A\) and are dominated by a summable geometric bound. The cylinder diameters are \(O(Y_{n+1}^{-1})\). An interval of length \(r\in[Y_{n+1}^{-1},Y_n^{-1}]\) meets at most \(O(1+rY_n^2)\) level-\(n\) cylinders. Dividing their total mass by \(r^s\), the two terms are bounded for each \(s<1/(A-1)\), exactly as in the fixed-ratio construction. Therefore \(\nu\) is Frostman for every \(s<\alpha\).

Since \(\varphi(d_n)\le C 2^n\prod_{j\le n}Y_j\), (1) implies both one-sided lower local dimensions are at most \(\alpha\); for \(A>2\) both density quotients diverge at these radii by a positive power of \(Y_{n+1}\). For \(A=2\), first take \(Y_{n+1}=B Y_n^2\). The exact identity \(Y_{n+1}/\prod_{j\le n}Y_j=Y_1B^n\), together with \(\log Y_{n+1}\asymp 2^n\), gives divergence at least of order \((B/8)^n\) in (1).

The usual disjoint-ball covering bound gives Hausdorff dimension at most \(a\) for the set where the **symmetric** lower local dimension is at most \(a\). Hence, by Frostman's bound and a countable union, the symmetric lower local dimension is at least \(\alpha\) at \(\nu\)-almost every point. Each one-sided lower dimension is at least the symmetric one (its mass is smaller), so both are exactly \(\alpha\) there. This also shows that at the specific common radii the two logarithmic mass exponents converge to \(\alpha\). The resulting set has dimension \(\alpha\). For exponent zero use \(Y_{n+1}=B Y_n^{n+2}\); the same packets give lower exponent zero on both sides and both quotients diverge, and the universal dimension bound gives zero.

## 3. Arbitrarily fast subpower bilateral density at dimension one

Let \(\omega(t)\ge1\) be nondecreasing with \(\log\omega(t)=o(\log t)\). Define \(Y_{n+1}=B_nY_n^2\) where
\[
 B_n \ \ge\ B\,2^{10n}(\log Y_n)^4(1+\omega(Y_n^3))
\]
is the ceiling of the right side. Then \(\log B_n/\log Y_n\to0\) (the \(Y_n\)'s grow at least doubly exponentially), so the metric proof still has \(A=2\), and \(Y_{n+1}\le Y_n^3\) eventually. Now \(Y_{n+1}/\prod_{j\le n}Y_j=Y_1\prod_{j\le n}B_j\) exactly. Dividing (1) by \(r_n\) gives a lower bound of order \(\prod_{j\le n}B_j/[2^n(\log Y_{n+1})^2]\). This eventually exceeds \(\omega(Y_{n+1}/11)=\omega(1/r_n)\), uniformly in the address. Thus subpower growth of either quotient need not mean anything close to a flat tangent, even at local exponent one. The smooth monotone coordinate change to \(e^{-W}\) swaps left and right; compact subintervals and rescaling the gauge by a fixed constant preserve the conclusion.

The [Zeckendorf–Ferrers carry chambers](https://github.com/eliottcassidy2000/math/commit/fd0edc270231be0c5201c241cd5d5a680ebaa373) suggested reserving a disjoint band instead of changing the entire prefix; [finite-resolution Farey budgets](https://github.com/eliottcassidy2000/math/commit/d535bc8c5f0703d4007fc3ed195ed0f23613e7b6) suggested distinguishing metric size from the probability gauge; [the bivariate packing defect](https://github.com/eliottcassidy2000/math/commit/2515fa06919caec2e7bf1d2bdc38fc532af15568) suggested taking both packet contributions at the same resolution.
