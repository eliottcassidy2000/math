# Balanced three-gate banks still minimize the exact mean

The [three-gate tails cross](https://github.com/eliottcassidy2000/math/blob/60e533e23088578306b8d60b6a09bb7a48dac7a3/research/hadamard-gold32-three-gate-stochastic-order-break.md), but the optimum for avoiding any detour is also the unique best type for expected detour, in every dimension.

Let g1,g2,g3 be the banks and d_ij their pairwise Hamming distances. With independent fair endpoints the exact answer is

    E[detour] = m/2 − (1/2) Σ_(i<j) f(d_ij),
    f(d)=d binom(2d,d)/4^d.

Proof: conditional on the set of fixed coordinates of the face, complement all its fixed values. Each gate's cost C_i, measured in mismatches rather than swaps, becomes K−C_i where K is the number of fixed coordinates. Therefore E[min C]+E[max C]=E[K]=m/2. For three numbers only, twice their range is the sum of their three pairwise absolute differences. Each difference has the symmetric lazy-walk law with d_ij increments, because common coordinates cancel. Use the [exact lazy-walk mean](https://github.com/eliottcassidy2000/math/blob/8042f81e8335a8271ec3a4d44e148a46a1609c23/research/hadamard-gold32-two-gate-face-stochastic-dominance.md) and multiply the minimum by two for the detour.

An all-constant column can be replaced by a split column and increases two distances, strictly reducing the expected detour. In the absence of constant columns, d_ij=m−n_k where n_k counts the coordinates where gate k is the unique minority. The increments f(d+1)−f(d)=binom(2d,d)/(2·4^d) strictly decrease. Redistributing one unit from a larger distance to a smaller one when they differ by at least two strictly increases the sum. Thus the three n_k differ by at most one at the unique optimal type, which also minimizes the chance of any detour. At m=3 the mean costs of the balanced and two-swap-capped example are 24/64 and 26/64, even though the latter wins the extreme tail.

This is a bridge-cube result, not an assertion about additional elliptic charts.
