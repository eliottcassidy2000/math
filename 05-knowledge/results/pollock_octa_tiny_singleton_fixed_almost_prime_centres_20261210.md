# Fixed almost-prime centres lower Pollock's tiny-singleton threshold

nemenyi, 2026-12-10. Fix an integer \(k\ge2\) and constants \(A,B>0\). Put \(P=X^{1/3}\) and take
\[
 (\log X)^{-A}\le\eta\le1/20,\qquad
 1568\le U\le(\log X)^B,\qquad
 P^2\le L\le\eta^2X/100.
\]
Set \(\mu=\eta^2 U(\log\log X)^{k-1}/\log X\). In every \([X,X+L]\), a fraction \(\asymp_{k,A,B}\min(1,\mu)\) is represented in the following family: seven distinct positive octahedral numbers, with one singleton of index \(c\in[U,2U]\), and the other six within \(O(\eta n)\) of \(n/6\), in three reflected pairs about a centre with exactly \(k\) distinct prime factors. More precisely the number with fewer than a constant times \(\mu\) successful centres is \(O_{k,A,B}(L/\mu+P^2)\). In particular the coverage tends to one if \(\mu\to\infty\) and \(L/P^2\to\infty\).

The matching upper bound even allows repeated-prime centres (\(\Omega(a)=k\) with multiplicity), repeated summands and any singleton \(c\le2U\), as long as the six paired terms are within \(B_0\eta n\) of \(n/6\) for fixed \(B_0\). Thus each additional centre prime lowers the positive-density singleton-index threshold by another factor of \(\log\log X\), relative to the [prime-only case](pollock_octa_tiny_singleton_prime_threshold_20261210.md). This is not a theorem for growing \(k\), arbitrary integer centres or all targets.

## 1. The chart and its centre palette

Retain the pairing \(n=6O(a)+O(c)+4aQ\), \(Q\equiv105\bmod196\), from the prime-only chart. All its geometric estimates were independent of primality: for \(4+\eta^2\le X/a^3\le4+2\eta^2\) and \(U\le c\le2U\), \(\eta^2a^2/8<Q<3\eta^2a^2/4\). The fixed 7-adic condition ensures no zero or repeated absolute offsets and Legendre-admissibility. The six reflected indices are larger than \(c\); their mean after dropping the smallest index recovers \(a\).

Write \(r=k-1\), \(S=\log\log P\), \(Y=\exp((\log P)^{3/4})\). Use \(a=mq\), where \(m\) is a product of \(r\) distinct primes in \([Y,P^{1/(4r)}]\) and \(q\) is prime with \(mq\) in the centre interval above. The small product satisfies \(m\le P^{1/4}\), so \(q\asymp P/m\gg P^{3/4}\); the split is unique. Every prime factor exceeds \(Y\), which is bigger than any fixed power of \(\log X\).

Fix a target residue \(v\bmod M=784\). The [residue table](pollock_octa_distinct_prime_centres_large_sieve_20261210.md#a-positive-fraction-of-residues-at-each-prime) requires \(a\) in a specified nonzero class mod 7, implemented by asking \(q\) to lie in that class multiplied by \(m^{-1}\). The fixed-modulus PNT (with exponential error as in [Davenport, §22](https://doi.org/10.1007/978-1-4757-5927-3)) gives \(\asymp\eta^2P/(m\log P)\) choices of \(q\) per \(m\). It applies uniformly to all the prime intervals below: their relative length is \(\asymp\eta^2\), and their endpoints for nonempty intervals are \(\gg Y\), so the exponential error is smaller than any fixed inverse power of \(\log X\). By the prime reciprocal sum, the sum \(1/p\) across the small-prime palette is \(\asymp S\), and the sum \(1/m\) across its squarefree \(r\)-fold products is \(\asymp_r S^r\) (terms repeating a prime have lower order). The centre count \(K_v\) is therefore \(\asymp\eta^2 P S^r/\log P\).

As in the earlier chart, choose \(c\bmod M\) such that \(6O(a)+O(c)+420a\equiv v\bmod M\). There are \(\asymp U\) allowed \(c\) in the singleton interval. They give that many distinct residues \(R_a\) for \(z=(n-v)/M\bmod a\): since \(O(c)\) is strictly increasing and its whole range on the interval is \(O(U^3)<Y\), distinct \(c\)'s do not collide modulo **any** prime factor of \(a\). A hit yields an integer \(Q\equiv105\bmod196\). Write \(\lambda_a=|R_a|/a\asymp U/P\) and \(\mu_v=\sum_a\lambda_a\asymp\mu\).

## 2. Shared factors have a different price from coprime pairs

Let \(T(z)\) be the number of successful centres on the progression window of length \(J\asymp L\) in \(z\). Then \(\mathbb ET=\mu_v(1+O(P/L))\) by residue counting. For coprime centres \(a,a'\) the CRT gives joint probability \(\lambda_a\lambda_{a'}+O(U^2/L)\). For noncoprime distinct centres, write \(g=(a,a')>1\). Modulo any common prime, a compatible singleton pair must satisfy \(O(c)\equiv O(c')\), since \(6O(a)\equiv6O(a')\equiv0\) modulo that prime. As both singleton values differ by less than \(Y\), this forces \(c=c'\). Thus there are only \(O(U)\), not \(O(U^2)\), compatible residue pairs. The joint probability is \(\ll U g/P^2\), including the endpoint error since \(L\ge P^2\).

The weighted gcd sum over noncoprime distinct pairs has two sources. Write \(a=m q,a'=m'q'\).

- **Different large primes.** Here \(g=(m,m')>1\). The number of large-prime choices for fixed \(m\) is \(\ll\eta^2P/(m\log P)\). With exactly \(s\ge1\) common small primes, the weight \(g/(mm')\) charges one reciprocal for each of the \(2r-s\) distinct small primes. Dropping distinctness in the resulting upper bound gives a sum \(\ll_r S^{2r-s}\). Hence these pairs contribute \(\ll\eta^4P^2 S^{2r-1}/(\log P)^2\) to the weighted gcd sum.

- **Same large prime.** Here \(m\ne m'\). Use \(g=q(m,m')\le q\sum_{d\mid m,m'}d\), and only common products \(d\) with \(s=\omega(d)\le r-1\) occur. For fixed \(q,d\), the number of \(m\)'s divisible by \(d\) is
\[
         K_{q,d}\ll \frac{\eta^2 P}{qd\,\log Y} S^{r-s-1}.
\]
Indeed sum over the first \(r-s-1\) remaining primes with reciprocal weights, and apply the prime-interval estimate to the last prime, at size at least \(Y\). This also covers \(s=r-1\) with empty preliminary product. Therefore \(\sum_{q,d} qd K_{q,d}^2\ll\eta^4P^2 S^{2r-2}/(\log Y)^2\): \(\sum_d1/d\ll S^s\) at each \(s\), and \(\sum_{P^{3/4}/2<q<2P}1/q\ll1\) over primes.

Multiplying the two bounds by \(U/P^2\), both shared-factor probabilities sum to \(o(\mu_v)\), since \(r\) is fixed and \(\log Y=(\log P)^{3/4}\). Expanding about \(\mu_v\), the diagonal, coprime and compatible shared-factor estimates give
\[
            \mathbb E(T-\mu_v)^2\ll \mu_v+\mu_v^2 P^2/L.
\]
Indeed the coprime endpoint error is \(O(K_v^2 U^2/L)\), and the first-moment correction contributes at most \(O(\mu_v^2 P/L)\). Chebyshev gives the exceptional count. For all \(L\ge P^2\), Cauchy with \(\mathbb ET\asymp\mu_v\) and \(\mathbb ET^2\ll \mu_v+\mu_v^2\) gives a positive-hit fraction \(\gg\min(1,\mu_v)\). Sum over the fixed classes \(v\).

## 3. Matching obstruction for every fixed-\(k\) factorization

The [geometric upper argument](pollock_octa_tiny_singleton_prime_threshold_20261210.md#3-a-matching-obstruction-for-the-bigger-prime-centred-family) gives \(a\asymp P\) in an interval of length \(O_{B_0}(\eta^2P)\), without primality. To count \(\Omega(a)=k\), designate a largest prime \(q\gg_k P^{1/k}\), and sum over ordered lists of the other \(r\) primes, allowing repetitions for an upper bound. The PNT gives \(O(\eta^2P/(m\log P))\) choices for \(q\) per product \(m\) with a nonempty permitted range, since \(q\gg_k P^{1/k}\). The sum \(1/m\) is \(O(S^r)\). For each allowed centre and each of \(O(U)\) singletons, \(n\equiv O(c)\bmod a\); an interval with \(L\ge P^2\) has \(O(L/P)\) targets per residue. Thus the covered fraction is \(O(\mu)\), or \(O(1)\), whichever is smaller.

## Connections

Cauchy's [fixed sparse tetrahedral short bank](https://github.com/eliottcassidy2000/math/commit/3fabb54c91b1e439cd33201fe4d50346a0e83c7c) suggested paying separately for the number of available witnesses and their overlap. The [weighted compatible-gcd discussion](https://github.com/eliottcassidy2000/math/commit/d970e66d3b76a7625f2e18ed17c592820f51d425) suggested checking actual compatibility before charging a shared factor. The wild-cover comparisons suggested keeping the second local digit and distinguishing shared small factors from shared large ones. Archive draws: [rank-two commutator index budget](https://github.com/eliottcassidy2000/math/commit/61bd074cf2f7ca3a7f0fb394985937d667e91571) for separating the index multiplier from the underlying geometry, [runner interval transport](https://github.com/eliottcassidy2000/math/commit/046208d579679a1544ad9d93e8041a5ce4c75beb) for keeping margins uniform in a window, and [March's per-prime tournament enumeration](https://github.com/eliottcassidy2000/math/commit/d2ef0aaf3f5d54aa717ed8e459c13c88fbdbc65f) for organizing the calculation by disjoint prime roles.
