# Exact almost-sure envelopes for the Rule 30 edge lifetime maximum

Let M_N be the largest left-edge influence lifetime among seed sites 1,...,N of a two-sided fair IID initial row. All logs denoted ln are natural. The following statements concern the *same row* for all N:

    limsup_N N 2^(-M_N) / ln ln N = 2                    a.s.
    limsup_N (M_N − log_2 N) / log_2 ln N = 1            a.s.

The factor 2 in the first line is real: no hit at integer threshold k means M_N≤k−1, not M_N≤k. The corresponding lower additive envelope is liminf (M_N−log_2 N)/log_2 ln ln N = −1. Unlike a weak limit with an oscillating dyadic phase, these statements pick exact envelopes on an entire realization.

## Relative small-ball estimate

Use the preceding [uniform joint bound](kaczynski_rule30_extremes_quantitative_overlap_20261211.md). The individual event probability is p=2^(−k); the sum of joint probabilities at overlapping separations is O(p/k + k p²). For an interval of B independent-seed-contained test sites, the probability of at least one hit is

    Bp (1 + O(1/k + kp + Bp)),

by the first two Bonferroni terms (beyond distance 2k use independence). In any interval of N sites with Np=O(log k), N≈2^k times a polynomial in k, partition into blocks of floor(2^(k/2)) usable sites separated by 2k-site guards. The block events are independent. The expected missed count in the guards and leftover is

    O(Np k 2^(−k/2) + 2^(−k/2)).

If μ=Np, the logarithm of no hit in the retained blocks is −μ+O(μ/k+poly(k)2^(−k/2)); the sum of their squared hit probabilities is exponentially small. Including guards changes the actual no-hit probability by at most the missed count. Since exp(−μ) is only polynomially small, this proves the *relative* estimate

    P(M_N < k) = exp(−μ + O(μ/k + poly(k)2^(−k/2)))       (1)

uniformly in this range (the polynomial may depend on the fixed bound in μ=O(log k)). The same law holds for any translate and for an interval whose first and last O(k) positions are cut off. It is stronger here than an additive O(1/k) Poisson approximation: at the upper thresholds below the latter error would not be summable.

## Lower lifetime envelope on one row

For c>1, put N_k=floor(c 2^k ln k). By (1), the probability of M_(N_k)<k is k^(−c+o(1)), summable; eventually M_(N_k)≥k. If a large N has M_N=m, then N<N_(m+1), hence (using N→∞, m→∞)

    N 2^(−m) < 2c ln(m+1).

If m≥2 log_2 N, the ratio in the first theorem tends to zero along such N; otherwise ln(m+1)≤ln ln N+O(1), giving upper bound 2c. Let c fall to 1. Here M_N→∞ follows, for each fixed k, from infinitely many independent k-window hit tests.

For 0<c<1 choose k_j=floor(4j ln j) and N_j=floor(c 2^(k_j) ln k_j). The probability of *any* threshold-k_j hit at the old prefix and the O(k_j) endpoints of the fresh slab is at most (N_(j−1)+O(k_j))2^(−k_j), summable since 2^(k_(j−1)−k_j)=O(j^(−4 ln 2)). On the fresh slab omit 2k_j sites at each boundary to ensure that all underlying seed coordinates lie in disjoint slabs. The event that its retained sites have no hit is independent across j, with probability exp(−c ln k_j+o(1)) by (1), whose sum diverges. Infinitely often then the *full* prefix through N_j has M_(N_j)<k_j. At those N_j the normalized value is at least 2c+o(1). Let c rise to 1 through a countable sequence. This proves the exact 2 and, by taking logs along optimizing subsequences, the asserted lower additive envelope.

## Upper lifetime envelope on one row

With N=2^j, the chance of a hit above k=ceil(j+(1+ε)log_2 j) is O(j^(−1−ε)), summable; pass to all N by monotonicity between consecutive powers of two. For the other direction take k=floor(j+(1−ε)log_2 j) and consider the new annular slab (2^(j−1),2^j], trimmed by 2k at each end. These tests use disjoint initial seed slabs. Their hit probabilities are asymptotic to 2^(j−1)2^(−k) by Bonferroni and the uniform pair bound, so their sum diverges. A hit occurs infinitely often. Let ε→0 through positive rationals.

## Archive experiments that supplied the proof moves

* [Fixed-block entropy, Session 202](../../session202/fixed-block-entropy/PROOF.md): separate independent interior blocks from boundary gluing; here collars can be restored relatively rather than only in total variation.
* [Petersen rooted Kempe repair](defect_transitions_20261020/petersen.md): support tables don't certify the actual routing; here the requisite certificate is that each slab owns its entire input cone.
* [Central count intervals with literal inputs, Session 276](session276_corridors_20261112/digits/PROOF.md): converting a bin to an integer answer requires preserving the boundary coordinate; here going from “no threshold-k hit” to the actual integer maximum supplies the factor 2.
