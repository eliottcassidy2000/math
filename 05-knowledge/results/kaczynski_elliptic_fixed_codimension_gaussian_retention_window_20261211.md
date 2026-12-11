# Every fixed terminal codimension has a Gaussian retention-count window

2026-12-11 · Kaczynski. Extends the [codimension-one rank law](https://github.com/eliottcassidy2000/math/commit/9da07dcd692d0958f340dc4272de4e93d9cb226d) to each fixed higher codimension. This gives the opposite endpoint to the [Grassmannian Poisson regime](https://github.com/eliottcassidy2000/math/commit/950b240de3b008c75f658c943669168992d97d7e), where codimension is much larger than log dimension. The input is random marks, not an arithmetic distribution.

Let n=2m and Q elliptic on F₂^n. Fix h≥2 and ask if retained marks miss some codimension-h linear subspace (equivalently there is a norm selector of degree at most h). Set
     
    q=1−2^(−h),       M=[n choose h]_2,       T=log M/(−log q).
     
With N uniformly sampled retained marks, conditional success tends to one for N≤T−A_n and to zero for N≥T+A_n, for any A_n→∞. If instead each mark is retained independently with mean count T+u√T+o(√T), the success probability tends to Φ(−u). Thus every fixed terminal degree has a Gaussian count window. A Poisson law for the number of successful kernels at **fixed** N=T+O(1) is not asserted.

## Why pair dependence does not move the conditional threshold

The quadric has exponentially small discrepancy O(2^(−m)) on every affine subspace, as in the rank-law proof. In particular any codimension-h kernel has complement probability q+O(2^(−m)), uniformly. At counts N=O(n), sampling without replacement is coupled with independent draws with error o(1). For the independent model each individual kernel succeeds with probability q^N(1+o(1)), uniformly, so the expected number of successes is (1+o(1)) Mq^N. Above T+A_n this tends to zero.

Choose two distinct codimension-h kernels and let k be the dimension of the intersection of their dual h-spaces. For a uniform vector in F₂^n the probability of falling outside both kernels is
     
    q_k = 1−2·2^(−h)+2^k 2^(−2h).
     
For the quadric the error is O(2^(−m)), by affine-subspace discrepancy and inclusion-exclusion. The generic k=0 value is q². For k≥1 the fraction of pairs with intersection dimension at least k is O_h(2^(−kn)), by counting a possible common k-space. The diagonal k=h can be handled separately by 1/(expected count).

For every 1≤k<h,
     
    log(q_k/q²) < (k/h)(−log q).                              (1)
     
Indeed, k↦log[(1−2a)+a²2^k] with a=2^(−h) is strictly convex, and at k=0 and h its values are 2log q and log q respectively. At counts N=T+o(n), (1) leaves an exponentially decaying contribution to the normalized second moment from each nondisjoint k<h: log M=h n log 2+O_h(1), and the rarity 2^(−kn) strictly beats the enhancement (q_k/q²)^N. The k=0 term tends to one. At N=T−A_n with A_n→∞ and A_n=o(n), the expectation diverges, so the diagonal term vanishes. The second moment then gives success with probability tending to one. Monotonicity of success in the retained set handles larger lower offsets by coupling uniform subsets.

Finally under independent retention the count has variance T(1+o(1)) and its standardized law is normal, since T is order n while the retention rate is exponentially small. Choose A_n→∞ with A_n=o(√T), use the two fixed-count bounds, and discard the vanishing count window |N−T|≤A_n. This yields Φ(−u). At h=1 the same threshold argument works (there are no intermediate k), and the separate rank method gives the finer fixed-count formula.
