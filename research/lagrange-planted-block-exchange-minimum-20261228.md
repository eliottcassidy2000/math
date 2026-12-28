# Planted four-site exchanges: single-block minimum and an extreme law

Take a uniform planted self-converse tournament on 4r sites with the same fixed-point-free anti-involution inside each of r named four-site blocks. In each block fix the exchange that interchanges its two anti-pairs without flipping their anti-bits. For a nonempty subset S, let D(S) be the total number of pair orientations changed by simultaneously performing its exchanges. In this model every minimizer is a singleton with probability 1−exp(−Ω(r)). This is for total damage, not the largest damaged row.

## Exact law for a fixed subset

There are M(S)=k(r−k)+binom(k,2) active slabs when |S|=k. The [sign-square chart](https://github.com/eliottcassidy2000/math/commit/8ed3c2b2e05b48ad1b9d7c0b85955b7ae33b2149) splits a slab into two independent uniformly filled ±1 tables on F₂². Any of the three nonzero translations of one table partitions its four entries into two pairs. The two mismatch indicators are independent fair bits, and each true indicator contributes exactly four physical changed arcs. Hence, even though different assignments on one slab are dependent, for one fixed S,

    D(S) − sum_{i in S} H_i  ~  4 Bin(4 M(S), 1/2),

where H_i is the internal loss of block i and lies in [0,6]. This also holds conditional on every internal block.

A fixed singleton has expectation 8(r−1)+O(1) and exceeds 10r with probability exp(−Ω(r)). For k≥2, M≥2r−3 and M≥k(r−1)/2, so for large r, 10r is at most a fixed fraction (e.g. 3/4) of the mean cross loss. The lower binomial tail is exp(−Ω(M)). Summing over at most r^k subsets at level k gives exp(−Ω(r)) across all k≥2. Therefore the minimizing exchange is a singleton with the asserted probability, despite exact deterministic large-block cancellation examples.

## Gumbel window

Put μ=8(r−1), s=4sqrt(r−1), b_r=sqrt(2 log r)−(log log r+log(4π))/(2sqrt(2 log r)). Then

    b_r[(μ−min_{S≠∅} D(S))/s−b_r]

converges to standard Gumbel. For fixed marked ℓ blocks, freeze the internal boards and the slabs between marked blocks. Their singleton losses excluding marked slabs are independent 4 Bin(4(r−ℓ),1/2), and the conditioned offsets are bounded by 16(ℓ−1)+6. The bounded shifts and bounded change in trial count change the moderate binomial lower tail by a factor 1+o(1) uniformly. This follows from consecutive mass ratios at deviation O(sqrt(r log r)), or from Stirling and the relative normal-tail approximation. At a threshold where the singleton tail times r tends to λ, factorial moments tend to λ^ℓ. The number below threshold therefore converges to Poisson(λ). Apply this at μ−s(b_r+x/b_r), and use the exponentially small multi-block exception.

One boundary of the result: for an exchanged block each of its four rows has the same damage, since its marked sites form an orbit under the common anti-involution and the product of selected exchanges, and both maps preserve the disagreement graph. Fixed blocks have two possible row loads. Thus the total singleton loss determines the changed block's row loss, but the proof does not exclude a lower maximum-row loss from a multi-block exchange.
