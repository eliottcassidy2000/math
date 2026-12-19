# Every first-layer height optimizer fails the second comparison layer in linearly many places

The [forced central alternation theorem](https://github.com/eliottcassidy2000/math/blob/e5167e737a6490326da36d99ffbabf426273648b/research/gilbreath-first-comparison-every-optimum-alternates-in-central-band.md) gives a uniform obstruction to using first-layer optimal rows unchanged. For every sufficiently large even order, **every first-layer optimizer disagrees at a positive fraction of second-layer comparisons**. The disagreement is a tie in one triangle and a strict comparison in the other. This conclusion uses the full signs including ties.

In the [midpoint model](https://github.com/eliottcassidy2000/math/blob/b672b0efa90afe8693f788226d511cf34ea26142/research/gilbreath-pascal-packet-first-comparison-height-doubles.md), write the corresponding gaps as
$$
G_i^\pm = a_i+2+2v_i\ \pm\ (-1)^i a_i,\qquad a_i=\binom{m+1}{i}.
$$
For any fixed orientation, the componentwise smallest feasible $v$ is the vector of longest incoming path charges. A minimum of their sum necessarily takes those smallest values, including $v_i=0$ at every source.

Let $i$ be an internal sink in the strictly alternating central band, with both neighbors inside it, hence both sources. Both rows have $G_i^\pm>G_{i-1}^\pm,G_{i+1}^\pm$. The second comparison across this sink compares the absolute differences $G_i^\pm-G_{i-1}^\pm$ and $G_i^\pm-G_{i+1}^\pm$. Their signed difference is exactly $G_{i-1}^\pm-G_{i+1}^\pm$: the sink cancels before we read the comparison.

The source indices $i-1,i+1$ have the same parity. On one sheet their gaps are both 2; on the other the gaps are $2+2a_{i-1}$ and $2+2a_{i+1}$. These binomial coefficients are different: in an odd-degree binomial row, any equality between distinct indices comes from reflection, and the sum of these two indices is even. Thus every such sink produces a distinct disagreeing comparison. The number of such sinks is half the central-band width up to an absolute endpoint error, proving the linear lower bound.

This isolates a requirement for a higher-layer optimization: with the same central orientation retained, the newly compared neighboring sources cannot both stay at their first-layer minima. They form their own stride-two path. At minimum at least one of the two source heights must rise by an integer, and disjoint source pairs give independent such charges. The statement does not say a globally second-layer optimizer will keep that orientation.
