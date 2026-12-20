# Exact worst-case versus no-detour frontier for three bridge gates

In the abstract independent-endpoint model of [Hadamard's three-gate obstruction](https://github.com/eliottcassidy2000/math/blob/60e533e23088578306b8d60b6a09bb7a48dac7a3/research/hadamard-gold32-three-gate-stochastic-order-break.md), each coordinate is free with probability 1/2 and fixed to each bit with probability 1/4. For three distinct gates on m coordinates let D be their minimum Hamming distance to the endpoint face; the actual detour is 2D.

Let d be the number of constant columns across the three gates, and n₁,n₂,n₃ their singleton-column counts (the index identifies the minority gate). Put a=min(n₁,n₂,n₃). The exact worst case is
```
max D = floor((m+d+a)/2).
```
Consequently the smallest possible worst-case distance is floor(m/2), and the fully balanced no-detour optimum instead has worst-case distance floor((m+floor(m/3))/2).

More generally, impose a cap (D\le R) for every face. For integer R at least floor(m/2), the bank maximizing the probability of zero detour has **no constant columns**, with sorted singleton counts
```
a* = min(floor(m/3), 2R+1−m),
b* = floor((m−a*)/2),   c* = ceil((m−a*)/2).
```
Its exact failure probability is
```
1 − 3(3/4)^m + (1/2)^m [(3/2)^a*+(3/2)^b*+(3/2)^c*−1].
```
The three counts specify the optimum uniquely up to permuting gates and coordinates and complementing coordinates. At m=3 with a two-swap cap this gives (0,1,2), the 51/64 zero-detour bank. The formula covers the entire worst-case-cap tradeoff, rather than claiming any triple minimizes all stochastic tails. It does not assert that higher-dimensional Gold32 registers exist.

## Radius calculation

The maximum over all faces already occurs at a vertex: fixing previously free coordinates cannot lower a distance to the nearest gate. Choose every constant coordinate against the shared bit, costing d. On the nonconstant coordinates, let xᵢ count assignments to the minority value in type i and put yᵢ=nᵢ−2xᵢ. Gate i is at distance (d+\sum_j x_j+y_i). If (y_{(1)}\le y_{(2)}\le y_{(3)}) are the three ordered values, the minimum distance is
```
(m+d − [y_(2)+y_(3)−y_(1)])/2.
```
The bracket is at least y_(3), and that is at least −a because the smallest type takes y in [−a,a]. To attain the rounded upper bound, choose each yᵢ equal to −a if its parity permits, and −a−1 otherwise. In the latter case nᵢ≥a+1 so this value is allowed. With zero or two parity mismatches the bracket equals −a. With one it equals −a+1, exactly the rounding needed. This proves the radius formula.

## Optimize the zero-detour probability under a cap

The radius formula turns the cap into d+a≤2R+1−m. Split any constant column. The new minimum type count can rise by at most one, so the cap survives, and distinctness of the gates survives. Conditional on the other columns having a nonempty compatible set of gates, the old constant column kills that entire set with probability 1/4. The split column kills it with probability at most 1/4, and exactly zero if both bits are represented. The improvement is strict overall, since the other columns may all be free. Thus every optimum has d=0.

For nonconstant columns, [the three-gate inclusion-exclusion formula](https://github.com/eliottcassidy2000/math/blob/60e533e23088578306b8d60b6a09bb7a48dac7a3/research/hadamard-gold32-three-gate-stochastic-order-break.md) says to minimize Σ(3/2)^nᵢ. Given the smallest value, strict discrete convexity balances the other two. Increasing the smallest toward floor(m/3) replaces the sorted triple by a strictly less spread one, so the optimum takes the largest permitted a. This yields precisely the three counts above.

The radius calculation uses the same [distance-to-a-face law](https://github.com/eliottcassidy2000/math/blob/5319e8950e7b0be6469996bea07daed1ea9efdd5/research/heraclitus-gold32-bridge-erasure-hamming-face-law.md) but retains the column-type counts, rather than only pairwise gate distance.

### The same bank minimizes mean under the cap

[Hadamard's expectation formula](https://github.com/eliottcassidy2000/math/blob/2a4f03908082662d453622ba8846bee2ba7b6852/research/hadamard-gold32-three-gate-exact-mean-optimum.md) is (m/2-\tfrac12\sum_{i<j}f(d_{ij})) for the expected *extra swaps*, with (f(t)=t\binom{2t}{t}/4^t) and (d_{ij}) the gate distances. Splitting a constant strictly increases two distances and meets the same cap, so again no optimum uses constants. Then (d_{ij}=m-n_k), and strict discrete concavity of f gives exactly the same constrained balancing rule. Insert the three distances (m-a^*,m-b^*,m-c^*) to obtain the exact minimum mean at every radius cap. This does not imply other tail probabilities are jointly minimized.
