# Lexicographic core repayment and physical height repayment differ by a tight clock

2026-12-26. This is a distributional theorem about ordinary positive integer Collatz on the physical 110 rail, extending the [joint local-drop/height clock](https://github.com/eliottcassidy2000/math/commit/5aa19a8461c399a569632c7ec25e83d14bcf9f2b) and the [critical lexicographic gauge](https://github.com/eliottcassidy2000/each-problem/commit/7db28314e56de82f69ed5841bbd37af7f8e5b59e). No fixed-core, all-positive-orbit, or pointwise firing result is claimed.

Let n=4·8^ell a−5 with a positive odd, and x=4·9^ell a−5 the literal spill after ell rising 110 blocks. Use the shortcut ordinary Collatz map T, x_j=T^j(x). At the original n the gauge (oddpart(n+1),v2(n+1)) equals (8^ell a−1,2). Define
- tau_h = first j>=0 such that x_j<n, with no parity restriction,
- tau_c = first j>=0 such that x_j is odd and (oddpart(x_j+1),v2(x_j+1)) is strictly lexicographically smaller than the original pair.

Choose a uniformly among positive odd a<=Y_ell. Put A=log2(9/8), B=log2 3, gamma=1−B/2, c=A/gamma. Assume (log2 Y_ell−c ell)/sqrt(ell) -> +infinity, the same available source budget as the prior physical height CLT.

**Theorem.** The difference tau_c−tau_h is tight; more quantitatively there are absolute C,c0>0 such that
```
limsup_(ell->infinity) Pr(|tau_c−tau_h|>u) <= C exp(−c0 u)   (u>=1),
```
interpreting any missing finite crossing in the compared family as a failure event of probability o(1). Consequently tau_c has the identical first-passage Gaussian law
```
(tau_c−c ell)/sqrt(ell) ==> N(0, A B²/(4 gamma³)).
```
The joint CLT for renewal-count and original-height time also holds with the odd-core time in place of height, and with the number of completed physical local-height drops counted up to that core time. Nonuniform extreme fixed-a rails can still exclude any bounded pointwise give-back rule.

## 1. Odd-run mark and a shared finite physical register

For every positive odd z, t=v2(z+1) is the exact number of successive odd shortcut inputs starting at z: each odd step transforms z+1 to 3(z+1)/2, so the valuation drops by one until the even input. This holds for the actual integer walk, not just formal bits. Put t=0 at an even input for purposes of the run-length estimate.

Set G_j=A ell+sum_{i<j}(B xi_i−1), where xi_i is the bit at the ith spill input. The first three bits are 111. After them, finite prefixes couple to iid fair bits with TV error o(1). Precisely choose J=c ell+o(ell) with (J−c ell)/sqrt(ell)->infinity and log2 Y_ell−J−L->infinity, where L=ceil(3 log2 ell). This is possible by taking the diverging normalized margin at J sufficiently slowly. The odd-a to spill-residue affine map has odd multiplier after factor 8, so residue classes of x modulo 2^(J+L) restricted to 7 mod8 are balanced with TV at most 2^(J+L−3)/floor((Y_ell+1)/2)=o(1).

As in the earlier proof, x_j>=x/2^J throughout the horizon, so the sum of odd-step logarithmic affine errors is exponentially small, uniformly for all a and all j<=J. Comparing the +1 numerator and denominator costs exponentially small error too, since the whole horizon remains at exponentially large physical height. Thus uniformly
```
log2(x_j/n)=G_j+o(1),
log2((x_j+1)/(n+1))=G_j+o(1).
```
A strict lexicographic core crossing at an odd input implies log2((x_j+1)/(n+1))+2−t_j<=0, allowing equality only with the smaller trailing-one mark. In particular, if G_j lies in [k,k+1) for integer k>=1, it requires at least k+1 consecutive odd bits starting there for all sufficiently large ell. Conversely an odd input with log2((x_j+1)/(n+1))<−2 gives a strict core drop regardless of its trailing-one valuation. A core crossing cannot be equated with a physical height drop at the same instant: the future run mark is essential.

## 2. A uniform occupation estimate makes the premature crossing tail small

In the comparison model, after three fixed bits G is the random walk with increments B−1 or −1 independently with probability 1/2, and negative mean −gamma.

For any unit interval I and any starting height, the expected total number of visits to I is bounded by an absolute constant M. Indeed stop at the first visit. Conditional on entering, the expected further count is at most sum_{j>=0} Pr(|sum_{i<j} (B xi_i−1)|<=1). The summands have an exponential tail in j by the negative drift and Hoeffding's bound; add at most three deterministic prefix positions if needed. No assertion of stationary increments for a fixed actual integer is used.

At each j>=3, membership in a given ideal height interval is measurable before the future run begins. Conditional on this past, the probability that the next k+1 comparison bits are all odd is exactly 2^(−k−1). For k<=L−2, the union bound over j and the uniform occupation estimate give probability at most M 2^(−k−1) of a core crossing while the ideal height lies in [k,k+1). For k>L−2 use the event of an odd run of length L−1, whose probability over J+1 sites is O(J 2^-L)=o(1). The three initial sites have ideal gap A ell+O(1), so they need a run of at least L−1, and cost only O(2^(-L+3)). Thus, for any fixed K>=2,
```
Pr(exists core crossing at j<=J with G_j>=K) <= C 2^-K + o(1).
```
The probability bound is uniform in the initial rail length, and it avoids pricing the maximum run over the whole board as log ell. Large runs matter only near the first crossing corridor.

## 3. Tight sandwich of actual clocks

Let sigma(u)=inf{j:G_j<u}, in the ideal comparison model extended by iid bits for defining stopping times. Since sigma(u)=c ell+O_p(sqrt(ell)) for each fixed u, the relevant first passages, plus any fixed tight delays, lie before J with probability 1-o(1); alternatively use the usual first-passage CLT from the cited source. We never supply physical bits beyond J+L.

Except for the event of probability C2^-K+o(1), both actual crossing times are at least sigma(K) (the height crossing requires G_j<1, and a premature core crossing at G_j>=K was excluded). Both are at most sigma(−3) plus the wait to the next odd input. At sigma(−3) the actual value is less than n/4 by a uniform margin for large ell; if even, literal halving preserves this condition until the first odd input, where the core must drop. The wait is geometric under the comparison bits by strong Markov at sigma(−3).

After sigma(K), which for large ell is beyond the fixed initial prefix, the ideal starting value lies in [K−1,K). The passage to −3 is stochastically bounded by the passage from K to −3 driven by fresh fair bits. A negative-drift Hoeffding bound gives exponentially small probability it lasts more than u/2 when K is a sufficiently small fixed positive multiple of u (for example K=max(2,floor(gamma u/8)), with a harmless constant adjustment for small u); the subsequent geometric wait is also exponentially bounded. Combining with C2^-K yields the asserted limsup exponential tail for |tau_c−tau_h|. Crossing times not witnessed before the finite physical horizon contribute o(1), due to the preceding passage bounds and source register coupling.

The earlier height CLT and Slutsky give the same normalized core clock. Counting successive physical strict local-height records up to tau_c rather than tau_h changes their number by at most |tau_c−tau_h|+1, so the same joint bivariate Gaussian holds, with the same covariance and no new independent diffusive fluctuation. The core-versus-height distinction survives precisely at a bounded, not macroscopic, clock scale for this moving-source family.

## 4. Ancillary physical replay and scope

For ell=4,8,12,16,20,32, all 4,096 positive odd a<8192 were replayed for up to 512 shortcut steps (24,576 starts). All saw both crossings. The counts (core earlier, equal, later) respectively were (4096,0,0), (2595,371,1130), (1953,521,1622), (2019,516,1561), (1676,592,1828), and (1450,661,1985). Finite samples can show long early leads (maximum 217 steps in these tests) and are not a proof of the tail estimate or of a uniform pointwise bound. In particular the finite Y does not meet the asymptotic source-budget hypothesis at arbitrarily large ell.

Archive connections:
- [Plasma critical gauge and negative stop-graph obstruction](https://github.com/eliottcassidy2000/each-problem/commit/7db28314e56de82f69ed5841bbd37af7f8e5b59e): the lexicographic odd-core mark needs its actual trailing-one valuation and strict endpoint.
- [Physical joint renewal clock](https://github.com/eliottcassidy2000/math/commit/5aa19a8461c399a569632c7ec25e83d14bcf9f2b) and [Pell moving-rung first-drop clock](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/research/collatz-pell-growing-rung-gaussian-first-drop.md): same named finite source horizon, but no need for a diffusive cost for the odd-core rule.
- [Spill parity certificate](https://github.com/eliottcassidy2000/math/commit/a2c5b97e262cefd856cfb48092c538026adecaaa): fixed odd-core and moving-core banks have distinct information budgets; uniform odd-a averaging is indispensable here.
- [Atomic tail reset](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/atomic_tail_reset_20261029/ATOMIC.md): the original mark and local reset are separate until the time comparison is proved.

An actual fixed positive source may not satisfy any moving-source sampling hypothesis. The ordinary Collatz conjecture remains open.
