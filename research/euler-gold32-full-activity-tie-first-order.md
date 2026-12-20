# The two tied full-activity gate banks have an exact first-order splitter

The [full-activity classification](https://github.com/eliottcassidy2000/abstract-structures/blob/3abd61445e8f90da0edc6f465340a878ad4b02a4/abstract-concepts/gold32-three-gate-mean-activity-transition.md) balances the rounded pair distances. At q=1, some dimensions have two optimal distance profiles. Lowering q by any sufficiently small amount at fixed dimension chooses the *less balanced ordinary profile*. This complements the [fixed-q eventual balance theorem](https://github.com/eliottcassidy2000/math/blob/c96191ea1d35c96170441fb15ecda53fe438e61a/research/hadamard-gold32-lazy-walk-parity-transition-near-full-activity.md): the two limits do not commute at the level of optimal profiles.

| Dimension | Unique optimal profile just below q=1 | Other optimum at q=1 |
|---|---|---|
| 3k, k≥1 | (2k−1,2k−1,2k+2) | (2k−1,2k,2k+1) |
| 3k+1, k≥1 | (2k−1,2k+1,2k+2) | (2k,2k+1,2k+1) |
| 3k+2, k≥0 | (2k+1,2k+1,2k+2) | none |

Here each triple is sorted pair distances, not singleton counts. Substituting r_i=ceil(d_i/2) into the full-activity classification gives the table directly: the rounded sum is m+1, all rounded entries differ by at most one, and exactly two d_i are odd. For fixed m the feasible set is finite, so no profile suboptimal at q=1 can intervene sufficiently close to q=1.

## Split the tie without recomputing the third pair

For both tied dimensions, the changing distance pairs are (d,d+3) versus (d+1,d+2) for d=2k−1. The third distance cancels identically. With lazy walk return probabilities P_j and reward f_q(j)=E|S_j|, the spread-minus-balanced reward is exactly
```
f_q(d)+f_q(d+3)−f_q(d+1)−f_q(d+2) = q(P_(2k+1)−P_(2k−1)).
```
Put ε=1−q and c_k=binom(2k,k)/4^k. At odd times the first nonzero contribution comes from exactly one zero step. Hence P_(2k+1)=(2k+1)c_k ε+O_k(ε²) and P_(2k−1)=(2k−1)c_(k−1) ε+O_k(ε²). Since 2k c_k=(2k−1)c_(k−1), the reward difference is c_k ε+O_k(ε²). The spread bank therefore saves c_k ε/2+O_k(ε²) expected swaps in both dimensions, with the same k. This is an exact same-pair discriminator: keeping only the rounded histogram erases it; the first-order zero-step mark recovers it. This finite gate result does not concern rational elliptic rank.
