# Multiple charged Gilbreath gates: common-path criterion and sharp count

This develops the [atlas one-gate card](https://github.com/eliottcassidy2000/abstract-structures/blob/40917985d3d57660825c720b0cbf190d5d2a2ba5/abstract-concepts/gilbreath-single-gate-binomial-words-and-markov-rate.md) and the [binomial impulse classification](https://github.com/eliottcassidy2000/math/blob/ad41b15c2feb3e0c67ba2bc0dfffab3c0e4958b4/research/euclid-gilbreath-one-gate-path-polynomial-small-ball.md). It closes the compatibility question for multiple impulses over the *same* path. As before, a gate-only path need not support the required integer heights.

Write W(k,u)(i)=binom(i−u,k) mod 2 on i=0,...,T−1. There is a path with exactly r charged gates on a word b if and only if b is the XOR of W(k_j,u_j), 1≤j≤r, with
```
0 ≤ k_1 < ... < k_r < T,
0 ≤ u_j ≤ T−k_j,
u_(j+1) ≤ u_j ≤ u_(j+1)+k_(j+1)−k_j.
```
These inequalities are on actual shifts, not just their classes modulo dyadic periods.

Indeed, just before the path expands at time k, its interval has length k and left endpoint u. The one-impulse solution on that path is exactly W(k,u), whether the next site is adjoined to the left or right. Therefore the shifts are starts of nested intervals immediately before the respective charged expansions. Conversely if these specified intervals nest, fill in missing sizes one site at a time and complete the chain to the full interval; this automatically chooses each expansion direction. Invertibility and linearity of the gate readings on the chosen path give the result.

For two charges the prefix counts for at most two (including zero and one) at depths 3 through 10 are 8,16,30,53,89,141,211,304. At depth 5 the unconstrained sumset instead contains all 32 words. For example 10110 and its reversal 01101 cannot be read on any path with at most two charges. To verify these, the minimum charge count across a pair of predecessor cones is the lesser predecessor cost plus the binary Pascal gate, initialized by cost zero at each bottom vertex.

## Sharp order of growth

For any fixed r≥0, the number of distinct words permitting a path with exactly r charged gates is Θ_r(T^(2r)). The upper bound follows by counting the possible parameters. For the lower bound let T₀ be the largest power of two at most T and let P_j=T₀/8^(r−j), taking T large enough so all P_j are divisible by 16. Choose independently
```
5P_j/8 ≤ k_j < 3P_j/4,
T₀/8−P_j/8 ≤ u_j < T₀/8−P_j/16.
```
These shifts are nonnegative and decreasing and their changes are smaller than the successive increases in k. The intervals fit inside length T₀, so they obey the common-path test. There are ∏_j(P_j/8)(P_j/16) such choices.

To check injectivity, use the Pascal basis e_d(i)=binom(i,d) of discrete polynomials on the interval. A single shifted word has degree k. For two distinct shifts u,v chosen for the same k, their difference has degree k−2^ν₂(u−v): Vandermonde expansion around either shift has first nonzero coefficient at order 2^ν₂(u−v) (Lucas, equivalently the first nonconstant term of (1+X)^(u−v) mod 2). That degree is at least k−P_j/2≥P_j/8, whereas every earlier chosen k is below P_j/8. So the top degree identifies k_r, and the next high coefficients identify u_r independently of all earlier choices. Subtract it and repeat. Restrictions to these T sites preserve the basis because all degrees are <T. This proves injectivity and the lower bound.

For fair gates the probability of the **path obstruction passing** at allowance r is therefore Θ_r(T^(2r) 2^−T). This proves the polynomial power sharp for the relaxed gate obstruction, not for true integer height survival. It also gives a finite deterministic filter for a certified prime-derived binary lane with cap M (use r≤M−2), without assuming primes give fair gates.
