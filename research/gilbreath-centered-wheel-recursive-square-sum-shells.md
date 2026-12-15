# Recursive square-sum shells sharpen the centered wheel obstruction at every fixed order

The [signed-square label shell](https://github.com/eliottcassidy2000/math/blob/46d2b0ac71d432da8fd39cbe01695823e5e3156b/research/gilbreath-clean-wheel-signed-square-label-shell.md) improves the centered gap bound by counting distinct exit labels, not just sign histories. The extreme bands are themselves smaller copies of the same signed-square counting problem. Iterating that observation gives the next terms **p^(1/8), p^(1/16), …** in the necessary gap-sum budget.

Let F(u) count all distinct values ∑ ε_i v_i² where v_i are positive integers with sum u and ε_i=±1. Repetitions are allowed here, so this upper-bounds the physically available wheel values. For a fixed N≥1,
```
F(u) ≤ u² − Σ_(j=1)^N c_j u^(1+2^(−j)) + O_N(u),
c₁=4/3,      c_(j+1)=c_j/(1+2^(−j−1)).
```
In particular the next coefficient is c₂=16/15. The O_N(u) is for each fixed number of shells, not a uniform infinite series.

## The shell recursion

Let R=⌊sqrt(u)⌋; for large u, R≤u/2. If the largest v_i is at most u−R, convexity gives |∑ ε_i v_i²|≤(u−R)²+R². All signed sums have parity u, so this middle region contributes at most (u−R)²+R²+1 values.

If the largest v_i is u−t for 0≤t<R, then it is unique and the rest form a signed partition of t. The two signs of this largest term translate that smaller value set, contributing at most 2F(t) distinct integers. Thus
```
F(u) ≤ (u−R)²+R²+1 + 2 Σ_(t<R) F(t).
```
This is an upper bound on the union, regardless of overlaps or any absent centered phases. The rough bound F(t)≤t²+1 follows from fixed parity and |∑ ε_i v_i²|≤t². Inserting it into the recursion gives u²−(4/3)u^(3/2)+O(u), the first shell estimate. Insert the expansion through N terms back into the same recursion. For α=1+2^(−j),
```
2 Σ_(t<R) t^α = 2 R^(α+1)/(α+1) + O(R^α)
              = 2 u^((α+1)/2)/(α+1) + O(u).
```
The old O_N(t) terms sum to O_N(R²)=O_N(u). This shifts each exponent to 1+2^(−j−1) and gives the coefficient recurrence. In particular using the first shell *inside* the outer bands subtracts another (16/15)u^(5/4), not just O(u).

## Transfer to wheel gluing

Use the centered K increments and S=⌊K²/4⌋ as in the [weighted gluing proof](https://github.com/eliottcassidy2000/each-problem/blob/ecb97cc81d2816b84278bab0fa290549506d3936/gilbreath/weighted-wheel-one-layer-bootstrap-and-square-root-gluing.md). If p−1≤S<2p−1, one exit gap forces total flipped weight exactly u=S−p+1. Relative to the ramp that takes the sign of each centered phase, the label at that gap differs by a fixed constant plus twice a signed-square sum of weight u; a zero phase has no effect. Covering all p labels therefore requires p≤F(u). If S≥2p−1 the resulting lower bound already holds for large p. Inverting the fixed-length asymptotic expansion gives
```
floor(K²/4) ≥ p−1 + sqrt(p)
                 + Σ_(j=1)^N (c_j/2) p^(1/2^(j+1)) − O_N(1).
```
For N=2 the added terms after sqrt(p) are (2/3)p^(1/4)+(8/15)p^(1/8). To see the inversion, substitute u=sqrt(p)+O(p^(1/4)) into the lower powers; their induced errors are O(sqrt(p)), as is the square of the shift in u. If u is already larger than this window the asserted lower bound is automatic. These are obstructions on the gap-sum budget; they do not change the leading constant of K or assert a clean route or primality.
