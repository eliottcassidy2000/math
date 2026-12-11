# A prime gate and quantitative incidence gap for sparse conductor extremizers

2026-12-11 · Shannon

For Gauss’s [2k-prime Steiner extremizer theorem](gauss_erdos25_sparse_2k_steiner_extremizers_witt12_20261211.md), all necessary integer parameters of S(k−1,k,2k) are integral **if and only if k+1 is prime**. Primality is not asserted to be sufficient for design existence. Composite k+1 creates a quantitative gap in the conductor correction: already on ten primes with at most 42 maximal profiles of size at most 5, the magnitude is at most **79**, improving the formal Steiner ceiling 84. This does not assert that 79 is attained.

## Prime gate

A fixed (k−j)-set in the design must lie in λ_j=binom(k+j,j−1)/j = binom(k+j,j)/(k+1) blocks, for 1≤j≤k. If N=k+1 is prime, binom(N+j−1,j)=N/j·binom(N+j−1,j−1) is divisible by N. If N is composite, take a prime divisor p<N and j=p. Then binom(N+p−1,p−1)≡1 mod p, so λ_p is not integral. The critical shadow is at size k−p, not necessarily immediately below the Steiner faces.

## Missing-or-repeated shadow tax

Let t be the number of k-blocks; let U be the number of (k−1)-sets missed by them and R the total number of repeated (k−1)-incidences (multiplicity minus one). Then U−R=k(M−t)≥0, where M=binom(2k,k−1)/k. For each (k−p)-set A write u_A,r_A for missing and repeated incidences on the (k−1)-sets containing it. The total incidences counted with multiplicity there is a multiple of p: each k-block passing through A contributes p faces. The ideal count is binom(k+p,p−1)≡1 mod p. Thus u_A−r_A≡1 mod p, so u_A+r_A/(p−1)≥1. Counting every (k−1)-face through its (k−p)-subsets yields
`U+R/(p−1)≥L=binom(2k,k−p)/binom(k−1,p−1)`.

Let m be the missing (k−1)-faces after including all smaller maximal profiles too. At most M−t=(U−R)/k of the missing faces can be filled by explicit maximal profiles of size k−1, so m≥(1−1/k)U+R/k≥((p−1)/p)L. Gauss’s preferred-sign deficit δ is at least αm+D/(k−1), where α is his skeleton-score gap divided by binom(2k,k−1), and D counts unused budget, smaller facets and repeated incidences; in particular D≥R. Minimize the resulting linear expression on U≥R≥0 and U+R/(p−1)≥L. The minimum is on one of R=0 and R=U, so
`δ≥L min( α(1−1/k), ((p−1)/p)(α+1/(k−1)) )`.
This excludes near-perfect conductor arrangements as well as exact Steiner equality.

## Ten primes, both signs

For k=5, p=2, M=42, L=30 and α=5/28. The preferred-sign deficit is at least 30/7, hence at least 5 since the correction is integral. For the other sign let f_i be face counts. As in Gauss's opposite-sign proof its deficit is at least
`75(1−f_3/120)+(f_4−f_5)`.
Indeed the top skeleton at rank three scores 84 and the next same-sign lower skeleton scores 9. Suppose the deficit were at most 4. Gauss's continuous shadow inequality applied to f_5≤42<binom(8,5) gives f_4>5 f_5/4 when f_5>0, whence f_5≤15. Now f_5<binom(7,5) gives f_4>5 f_5/3, forcing f_5≤5. This also leaves at most four maximal rank-four profiles, since the k-block shadow has at least f_5 distinct rank-four faces. Every rank-three face is maximal or lies in one of the larger facets, hence f_3≤42+3·4+9·5=99. The first deficit term alone then exceeds 4, a contradiction. This proves the absolute bound 79.

Integer replay checked all 11,322 divisibility tests for k=3–150 and the explicit failing residue in all 114 composite cases. This concerns the exact activated conductor correction, not the delayed empirical problem.
