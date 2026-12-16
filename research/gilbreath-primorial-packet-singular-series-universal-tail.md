# A universal large-prime correction for the growing Gilbreath packet

The [primorial growth law](https://github.com/eliottcassidy2000/math/blob/62934b513a75ed4801e93076e692c9023ec0be24/research/fermat-gilbreath-phase-zero-prime-wheel-cutoff-primorial-law.md) says how cheaply the endpoint wheel stays nonempty. It does not measure how much local prime density survives. For the **least admissible shift**, and uniformly for admissible shifts within a fixed polynomial factor of the required primorial, the answer has a universal first correction. The primes immediately *above* the endpoint count create it, although none of them can obstruct endpoint admissibility.

## Statement

Let \(m=k+1\) be the number of marked endpoints, \(Q_m=\prod_{3\le p\le m-6}p\), and \(a\) be any positive admissible half-gap shift with \(Q_m\mid a\) and \(a/Q_m\le m^A\) for a fixed \(A\). This includes the least admissible shift: the growth-law proof gives a feasible odd primorial through \(m\), with at most six additional prime factors. The sharper [primorial-or-double classification](https://github.com/eliottcassidy2000/abstract-structures/blob/fffac98a2ac393cccc3a00f60f9bfca39931b6c3/abstract-concepts/gilbreath-one-ended-tail-least-primorial-and-boundary-test.md) stays inside this range as well.

For \(0\le j<m\), put \(b_j=2(ja+C_j)\) with \(C=(0,0,2,9,17,17,35,35,\ldots)\), and write \(\nu_p=\#\{b_j\bmod p\}\). Define
\[
\mathfrak S(a,m)=\prod_p(1-\nu_p/p)(1-1/p)^{-m},
\qquad M_m=\prod_{p\le m}(1-1/p)^{-1}.
\]
This is the endpoint [prime-tuple singular series](https://annals.math.princeton.edu/2010/171-3/p08), the product of local densities relative to independent primality. The exact asymptotic is
\[
\log\!\left(\frac{\mathfrak S(a,m)}{M_m^{\,m}}\right)
= -(1+o(1))\frac{m}{\log m}.
\]
The error is uniform in the stated range for \(a\). In fact, replacing every large-prime residue count by \(\nu_p=m\), and deleting only the small-prime numerators, changes the normalized log by \(O_A(\log m)\). Thus two admissible near-minimal shifts have singular series within a polynomial factor of one another, even if their last wheel tests differ.

## Proof

**Primes at or below \(m\).** The factor \(M_m^m\) absorbs the independent-primality denominators there. For odd \(p\le m-6\), the shift is divisible by \(p\), so \(\nu_p\le5\). Admissibility bounds the small exceptional primes directly, and \(\sum_{11\le p\le m}O(1/p)=O(\log m)\) even summing over integers. At each of the at most six remaining primes, \(1\le p-\nu_p\le p\), so those logs total \(O(\log m)\). The factor at 2 costs only \(\log 2\).

**Primes above \(m\): loss from forgetting the head.** If \(p\nmid a\), the flat tail contributes \(m-6\) distinct classes, so \(0\le m-\nu_p\le6\). Compared to the all-distinct reference, the log correction is
\[
\log\!\left(1+\frac{m-\nu_p}{p-m}\right).
\]
Over \(m<p\le m^2\) this sums to \(O(\log m)\) by the harmonic bound, without a prime-distribution estimate. For \(p>m^2\) with \(p\nmid a\), any collision involves at least one of the six head labels. Such primes divide a product of \(O(m)\) nonzero endpoint differences, each \(O(ma)\). Since \(\log a=O_A(m)\) by the primorial bound and PNT, that product has log \(O_A(m^2)\). It has \(O_A(m^2/\log m)\) prime divisors exceeding \(m^2\), each contributing \(O(1/m^2)\). Finally every prime \(p>m\) dividing \(a\) divides \(a/Q_m\), so there are \(O_A(1)\) of those, contributing at most \(\log(1+m/(p-m))\) each. This proves the \(O_A(\log m)\) comparison.

**Price the all-distinct reference.** Its log is
\[
B_m=\sum_{p>m}\bigl[\log(1-m/p)-m\log(1-1/p)\bigr].
\]
Replacing the second term with \(m/p\) costs \(O(m\sum_{n>m}n^{-2})=O(1)\). Put \(g(t)=\log(1-1/t)+1/t\). On any compact subinterval of \(t>1\), the [prime number theorem](https://www.numdam.org/item/BSMF_1896__24__199_1/) gives a Riemann sum with limiting measure \(dt\) after normalizing by \(m/\log m\). At infinity, \(g(t)=O(t^{-2})\), so the primes past \(Rm\) contribute \(O(m/(R\log m))\) by dyadic summation using \(\pi(x)\ll x/\log x\).

At the near edge, all primes in \(m<p\le m+y\) divide \(\binom{m+y}{y}\) for integer \(1\le y\le m\). There are at most \(y\log(e(m+y)/y)/\log m\) such primes. Dyadically grouping distances \(p-m\) below \(\delta m\) bounds their normalized contribution by \(O(\delta(1+\log^2(1/\delta)))\): the shell with upper distance \(y\) has \(|g(p/m)|\ll 1+\log(m/y)\), and the resulting geometric sum converges. Real cutoffs may be rounded down and empty shells omitted. Thus the PNT limit holds for the improper integral, and
\[
\int_1^\infty g(t)\,dt
=-\sum_{j\ge2}\frac{1}{j(j-1)}
=-1.
\]
The expansion and interchange follow by monotone convergence of \(-g\). Therefore \(B_m=-(1+o(1))m/\log m\), and the logarithmic comparison error is smaller order.

## Boundary and archive connections

This is an unconditional asymptotic **for an Euler product**, not for the number of prime packets, not for intervening composites, and not for Gilbreath's leading column. Interpreting it as a counting constant needs a prime-tuples conjecture with the appropriate quantifiers; the assertion here does not give uniform counting as the number of terms grows. For consecutivity, the [CRT cover work](https://github.com/eliottcassidy2000/math/blob/4d530e7ef9c858b7691418d39a18d444cd3a4c0e/research/gilbreath-seven-gap-shift-six-fractional-cap-53.md) concerns a separate constraint.

Three structural parallels: [Pollock's local density atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/pollock-local-vs-global) separates local survival from integer representation; the [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) suggests charging just the six marked head exceptions; [square-sum endpoints](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/square-sum-endpoints) distinguishes an inflated window from the actual marked contacts. Here the literal invariant is the large-prime deficit \(m-\nu_p\le6\) outside the prime factors of the shift.
