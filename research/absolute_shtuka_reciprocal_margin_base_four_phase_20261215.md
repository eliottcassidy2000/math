# Reciprocal shrink: the asymptotic guard price reads base-four digits

In the [released numerical guard model](https://github.com/eliottcassidy2000/math/blob/7b0d51e1b06e9cb8048c9d04199259c364b26f09/research/project11_preliminary_prime_scope_and_shrink_margin_20261215.md), a step E≥4 is integral and legal if Ex≥2. It sends x to (1+x)(1−1/E)−1. [The sorting and tail bounds](https://github.com/eliottcassidy2000/absolute-shtuka/blob/709005b91739b851971d17974fb3f32abb4d2ab5/notes/hardy_project11_ordered_reciprocal_shrink_exact_20261215.md) define x_k(x), the minimum after k steps, and λ(x)=lim_k 2^k x_k(x) for x small. Sorting does not make greedy correct in general. There is nevertheless an exact small-margin asymptotic.

**Theorem.** Fix 0<θ<1 with 4^iθ never integral, and put x=2/(N+θ) for integral N→∞. Then
```
λ(x) = x − C(θ)x² + o(x²)
C(θ) = 1 + (1/2) Σ_{i≥0} 2^(−i) {4^i θ}
     = 1 + (1/2)(Σ_{j≥1} a_j 2^(−j) − θ),   θ = 0.a₁a₂… in base 4.
```
At every fixed finite horizon, the greedy schedule is uniquely optimal for all sufficiently large N (the threshold may depend on the horizon and θ). The theorem does not assert an optimal infinite greedy tail at each fixed starting margin.

**Proof.** Write r=2/x and E=r+δ, where δ≥0. The exact reciprocal update is
```
r' = 2rE/(2E−r−2)
   = 4r + 4 − 2E + O(1/r)
```
uniformly for bounded δ. The margin update is x'=x/2+(δ/4−1/2)x²+O(x³).

Fix horizon k. Any optimal path has x_i=x/2^i+O_k(x²) throughout. To see this, each step satisfies x_{i+1}≥x_i(1−x_i)/2≥(1−x)x_i/2. Greedy always has x_{i+1}≤x_i/2 for x≤1/2, so the optimal endpoint is ≤x/2^k. Apply the lower inequality before and after i to bound x_i on both sides. The exact formula 1/E_i=(x_i−x_{i+1})/(1+x_i) now gives bounded E_i−2/x_i, uniformly over optimal paths; it is also bounded for greedy. The reciprocal update therefore gives fractional phase {4^iθ}+O_k(1/N) at every step, independent to leading order of the particular bounded choice of δ_i. The non-terminating hypothesis keeps each of the first k phases away from the discontinuities. Thus
```
δ_i = 1 − {4^i θ} + j_i + O_k(1/N),   j_i ≥ 0 integral,
```
where j_i=0 is precisely greedy at that step. Sum the margin updates after multiplying the i-th by 2^(i+1). Uniformly on these paths,
```
2^k x_k = x − (x²/2) Σ_{i<k} 2^(−i)(1+{4^i θ}−j_i) + O_k(x³).
```
Every nonzero j_i worsens the second-order term by at least 2^(−k)x². Greedy is feasible with all j_i zero, proving the finite-horizon claim.

For the infinite horizon, the earlier real-greedy tail bound gives
```
0 ≤ 2^k x_k − λ(x) ≤ 2^(k+1) x_k² ≤ 2^(1−k)x².
```
First send N→∞ at each fixed k, then send k→∞. This proves the phase series without assuming a uniform finite-horizon threshold. Expanding each tail in base four gives a_j coefficient Σ_{i=0}^{j−1}2^(−i)4^(−(j−i))=2^(−j)−4^(−j), proving the digit expression.

For θ=1/3, 2/3 and 1/5 the exact coefficients are 4/3, 5/3 and 7/5, respectively. This coefficient is not a smooth penalty: at a terminating base-four address with last nonzero place j, the two one-sided limits differ by 2^(−j), with the right limit lower. The digit expression proves this: below the boundary the last digit drops by one and the tail becomes all threes. The theorem excludes the address itself, where the exact guard can land on a boundary. It also does not claim any extra approximate-layout witness exists in the Lean proof.

**Archive route.** Hardy's sorting proof and the [A203069 reversible frontier](https://github.com/eliottcassidy2000/translations/blob/main/additive-seam/a203069-odd-sum-frontier-and-empty-direction-closure.md) suggested isolating the state that survives the guard. The [marked elimination staircase](https://github.com/eliottcassidy2000/absolute-shtuka/blob/484217e34b23e25a3a24b841a64e1022e8cd6c29/sources/project11-weighted-filtration-sierpinski-staircase-and-degrees.md) distinguishes a visible carry scale from a separate downstream bound. Here the digit discontinuity belongs to the reciprocal guard, not to a transported length comparison. [Rule 90 versus marked spine cuts at 153](https://github.com/eliottcassidy2000/numerology/blob/main/153/rule90-frame-pairs-and-three-scc-tilings.md) suggested reading literal phase rather than equating counts, and the [problem card](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) keeps marked transport and height as separate requirements.
