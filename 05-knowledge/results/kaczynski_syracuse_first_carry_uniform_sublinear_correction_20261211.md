# The first Syracuse carry correction is uniform throughout the sublinear range

2026-12-11. Sharpens [Euler's fixed-d correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797001974319079) using the [actual address height bound](kaczynski_syracuse_delay_energy_linear_budget_average_height_20261211.md). In particular, the first negative correction remains sharp even when the delay count grows. No universal integer Collatz descent is deduced.

Use M=binom(k+d−1,d), α=d/k, and the same rational addresses A(a)=sum_j 2^(d−j)(3/2)^(a_j). Uniformly for 2≤d≤k/6,
```
number of unordered coarse pairs (mod 3^(k−1)) = M[α+O(α²)],
number of unordered full pairs (mod 3^k) = O(M α²),
M E_prim = 1−d/k+O((d/k)²).
```
The implied constants are absolute. Moreover the number of words in coarse fibers of size ≥3 is O(Mα²); all but O(Mα²) collision pairs are the following explicit two-word carry:
```
(..., a, k−1)  ↔  (..., a−1, a−1),
```
with a unique terminal delay, a≥1, and the preceding listed exponent (if any) less than a. The exact integer scaled addresses of these two words differ by one coarse modulus, not by a full one.

## Height is the last delay plus a quadratic error

Normalize heights H=B/3^(k−1), where B=2^(k−1)A is an exact integer. Let r=2/3, v_j=r^(k−1−a_j), and W=max v_j. The linear location contribution is sum_j v_j. The omitted nonlinear part of H has expected value O(α²) by the average-height expansion: it is exactly the part of (1−r) sum_L r^(L−1) E(2^N_L−1) using binomial orders j≥2. The factorial upper bounds there give a convergent geometric tail of size O(α²) for α≤1/6. Also
```
sum_j v_j−W ≤ sum_(i<j) min(v_i,v_j).
```
The expected right side is O(α²), by the same weighted tail sum with binom(N_L,2). Thus H=W+R with R≥0 and E R=O(α²).

If the word uses the last slot then W=1 and floor H≤1+R. Otherwise W≤2/3, so floor H=0 unless R≥1/3, and in that case floor H≤3R. As the exact address is injective, the number of smaller coarse collision partners is ≤floor H. Summing over words gives the upper bound M(P_term+O(α²)), with P_term=Pr(N_1≥1)=d/(k+d−1)=α+O(α²). This is sharper than just bounding the expected height by its linear term, because nonterminal singleton marks have height below one and cannot pay for a collision.

## One visible partner for almost every terminal word

The probability of two or more terminal delays is O(α²) by its second binomial moment. Conditional on exactly one, the remaining word is a uniform (d−1)-delay composition on k−1 slots. The probability that its maximum is repeated is at most (d−1)/(k+d−3): remove one copy of the maximum to inject such words into all shorter words. The single remaining delay case that lands at zero costs O(1/k) conditionally, and the case of multiple delays all at zero is already in the repeated-maximum event. Thus all but O(Mα²) terminal words give the displayed carry. The identity 3t^(a−1)=2t^a proves that the numerical address difference is exactly t^(k−1), so the corresponding scaled integer difference is 3^(k−1). The upper member has a terminal delay and the lower has none; hence these canonical pairs are distinct and form a matching (the scaled address difference is fixed and exact integer addresses are injective). They account for M(P_term−O(α²)) distinct coarse pairs, none of which is full. Together with the upper bound, this proves both pair counts and the primitive correction using the normalized Ramanujan sum.

Finally in a coarse fiber of size h≥3 the number of noncanonical unordered pairs is at least binom(h,2)−floor(h/2), since canonical pairs form a matching. This bounds the total count of words in such large fibers by O(Mα²). The leading correction truly comes from isolated doubles, not from larger fibers with compensating weights.
