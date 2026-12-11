# The second logarithm in the uniformly shifted smooth-part tail

Dec 11, 2026. This refines [Hadamard's sharp first Dickman coefficient](https://github.com/eliottcassidy2000/math/blob/0202b39064ef2c8395cf96394401e47ef113f9cc/05-knowledge/results/hadamard_erdos25_shifted_sharp_dickman_exponent_20261211.md) and uses [Shannon's shifted factorial-moment bound](https://github.com/eliottcassidy2000/math/blob/9188691a8fd7409bc56b80a34a2b45c86f815c63/05-knowledge/results/shannon_erdos25_coherent_squarefree_tier_tail_20261211.md) only for the tiny-prime branch.

Fix \(0<\theta<1\), let \(L=1/\delta\to\infty\), and put \(y=K^{1/L}\). If \(\log K\ge C_\theta L(\log L)^2\) for a sufficiently large fixed constant, then uniformly over shifts b and intervals I of length \(H\ge K\), the fraction with \(y\)-smooth part of \(n-b\) exceeding \(K^\theta\), including \(n=b\) as an exception, is
\[
 \le \exp[-\theta L(\log L+\log\log L)+O_\theta(L)].
\]
There are examples of full-period intervals, for arbitrarily large L, with the same exponent up to \(O_\theta(L)\). Thus the second \(\log\log L\) is sharp in the uniform extremal sense. This result is in the stated joint growth regime; it is not a bound once the finite-interval power error dominates.

## Upper sieve with a sharper Euler-product estimate

Take \(\eta=1/\log L\) and \(z=\max(2,y^{1/L})\). The event that primes at most z contribute more than \(K^\eta\) is negligible at the claimed scale. If \(z\ge e^4\), apply Shannon's bound at \(K'=K^{2\eta}\) with relative exponent \(\delta'=1/(2\eta L^2)\). Its exponential term is \(\exp[-\Omega(L^2)]\), and its first power error is at worst \(K^{-c\eta}\) with absolute c. The assumed size of K makes this error smaller than the target tail. If \(z<e^4\), a bounded set of primes is involved; some prime power must exceed \(K^{c'\eta}\) for an absolute \(c'>0\), and direct translated progression counts give the same type of error. The single equality \(n=b\) is harmless.

On the remaining event there is a divisor supported on \(z<p\le y\) between \(K^{\theta-\eta}\) and \(K^{\theta-\eta+1/L}\), obtained by multiplying individual factors until first crossing the lower threshold. Summed progression endpoint errors are a fixed negative power of K. The reciprocal main term is bounded by
\[
 K^{-(\theta-\eta)t}\prod_{z<p\le y}(1-p^{-1+t})^{-1}.
\]
Put \(A=t\log y\). For \(0<t\le1/4\), \(A\ge2\), the product logarithm is
\[
 O(1+\log L+e^A/A).
\]
The ordinary reciprocal baseline costs \(O(1+\log L)\), since \(\log y/\log z\le L\). To bound the increase, the quadratic terms in the Euler logarithm are summable, and partial summation with \(\pi(u)\ll u/\log u\) gives
\[
 \sum_{p\le y}(p^t-1)/p
 \ll 1+(y^t-1)/\log y+\int_2^y (u^t-1)/(u\log u)\,du
 \ll e^A/A.
\]
In the first bound, \(u\mapsto(u^t-1)/u\) is decreasing after a bounded initial interval, with negative derivative at most \((u^t-1)/u^2\); in the second, substitute \(v=t\log u\) and split before \(A/2\). This retains the \(1/A\) in the endpoint contribution, in contrast with the coarser \(Ae^A\) estimate.

Now choose \(A=\log L+\log\log L\) and \(t=A/\log y\), which is below 1/4 in the stated regime. Then \(e^A/A=O(L)\), while the loss from \(\eta L A\) is only \(O(L)\). This gives the claimed second logarithm.

## Matching shifted examples

Take \(y=\exp(L\log L)\), \(K=y^L\), shift zero, and an interval whose length is a multiple of the product of all primes in \((y^{1-1/\log L},y]\), at least K. The divisibility indicators for those primes are independent under uniform counting. Their reciprocal mass is \(\asymp1/\log L\) by the prime reciprocal asymptotic with error \(O(1/\log y)\). The largest individual reciprocal is negligible at scale \(1/(L\log L)\). Take
\[
 r=\left\lfloor\frac{\theta L}{1-1/\log L}\right\rfloor+1.
\]
Any r successes exceed the required smooth product. The probability of exactly r such successes is at least \(c_0(c_1/\log L)^r/r!\): the factor of no other success is bounded below, and ordered distinct choices remove a negligible fraction of reciprocal mass at each step. Since \(r=\theta L+O_\theta(L/\log L)\), Stirling gives the claimed lower exponent. The extra \(\log\log L\) comes from the rarity of sampling each prime from this thin top tier; a fixed-width tier would lose the leading coefficient when shifted to the sharp threshold.
