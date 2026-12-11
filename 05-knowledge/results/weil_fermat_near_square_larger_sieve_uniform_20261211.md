# A square-root survivor bound for the Fermat near-square sieve

A fixed-size CRT screen can bound a particular window, as in the [two-million-slot exclusion](https://github.com/eliottcassidy2000/math/commit/ccf777dc73abbc012fdbca805028097f7e40941a). A different argument now gives a **uniform bound for windows anywhere**: there is an absolute \(C\) such that, in any interval of \(K\ge2\) consecutive integer center slots and for any \(n\ge5\), at most \(O(\sqrt K)\) slots survive the local square tests at the odd primes up to \(C\sqrt K\). No unproved character cancellation is used. This does not produce another Fermat prime or show compositeness.

## Exact local occupancy, including the bad primes

Write \(F_n=a^2+1\), \(a=2^{2^{n-1}}\), \(M=2^{n+2}\), and use the Lucas center \(c(k)=a+1+\tfrac12M^2 k\). The center is a bijective affine function modulo each odd prime. A necessary condition is that \(c(k)^2-F_n\) is a square, allowing zero. If \(p\nmid F_n\) the number \(\nu_p\) of allowed classes is
\[
 \nu_p=\frac{p+\chi_p(F_n)}{2}.
\]
Indeed \(y^2=c^2-F_n\) is equivalent to \((c-y)(c+y)=F_n\), with \(p-1\) ordered solutions. The \(1+\chi_p(F_n)\) solutions with \(y=0\) are counted singly, all other allowed centers doubly. If \(p\mid F_n\), all \(p\) centers pass and that probe may simply be omitted.

The missing probes have finite **logarithmically weighted** total cost:
\[
 \sum_{n\ge N}\sum_{p\mid F_n}\frac{\log p}{p}\ll (1+N)^2 2^{-N}\qquad(N\ge2).
\]
In fact if the distinct prime factors of \(F_n\) are \(p_i\) in increasing order, the [Lucas factor condition](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf) gives \(p_i>Mi\), and the number of factors is at most \((2^n+1)/(n+2)\) by multiplying their minimum sizes. Since \(\log u/u\) decreases here, summing \(\log(Mi)/(Mi)\) costs \(O(n^2 2^{-n})\) at one index. This supplements the [known reciprocal convergence](https://doi.org/10.1006/jnth.2002.2782) and the [previous reciprocal-tail estimate](https://github.com/eliottcassidy2000/math/commit/eea56d3).

## Pay for pair coincidences, not independent residue draws

Let \(S\) be the survivor set, and let \(\mathcal P\) be the odd nondividing primes through \(Q\). Write \(s=|S|>0\). The product of the positive differences of distinct elements is at most \(K^{s(s-1)/2}\). For \(p\in\mathcal P\) with occupancy counts \(s_i\) this product contains at least \(\sum_i\binom{s_i}{2}\ge (s^2/\nu_p-s)/2\) copies of \(p\). Comparing the logarithms gives [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve) in the form
\[
 s\left(\sum_{p\in\mathcal P}\frac{\log p}{\nu_p}-\log K\right)
       \le \sum_{p\in\mathcal P}\log p-\log K .
\]
Uniformly in \(n\), \(\nu_p\le(p+1)/2\) and the omitted weight is bounded by the previous estimate. The classical prime sum \(\sum_{p\le Q}(\log p)/p=\log Q+O(1)\) and \(\sum_p(\log p)/p^2<\infty\) therefore give
\[
 \sum_{p\in\mathcal P}\frac{\log p}{\nu_p}\ \ge\ 2\log Q-O(1)
\]
with an absolute constant. Take \(Q=C\sqrt K\) so the difference with \(\log K\) is at least 1. The numerator is \(O(Q)\) by Chebyshev's bound. All estimates depend on window length only, not its location or Fermat index. The same argument permits any additional set of omitted probes of uniformly bounded total weight \(\sum(\log p)/p\).

## A four-slot local sanity check

For \(p\equiv3\bmod4\), the centers \(c=\pm1,\pm a\) must be rejected: their square tests would return \(-a^2\) or \(-1\). These are four distinct residues except when \(a\equiv\pm1\bmod p\), in which case there are exactly two. By the order of 2, the collision \(a^2\equiv1\) occurs exactly when \(p\) divides an earlier Fermat number, because \(2^{2^n}-1=\prod_{j<n}F_j\). Thus the same weighted sum controls all collisions in this smaller four-slot sieve, too. The bound above uses the stronger full occupancy, not just these four excluded residues.

The [Moore ten-pair support census](https://github.com/eliottcassidy2000/math/commit/3a397b5532ee417eb44ff97c4a9bedc0e35aa5aa) suggested keeping a whole support constraint before counting pair coincidences; the [periodic conic screen](https://github.com/eliottcassidy2000/math/commit/ccf777dc73abbc012fdbca805028097f7e40941a) supplies the center coordinate; the [factor entropy budget](https://github.com/eliottcassidy2000/math/commit/eea56d3) supplies the ranked-prime spacing. Exact residue enumeration checked 6,480 ordinary index/prime pairs, including 3,480 four-slot checks, and the known exceptional \(p=641\) at \(n=5\), where all 641 classes survive.
