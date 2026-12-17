# Central marks give an unconditional density-one eta decoder to depth log₂ X − (5/2) log₂ log X

The [endpoint decoder](https://github.com/eliottcassidy2000/math/blob/23b8cbe635ed8cabdc7347ceb5e92bb0fe7efb52/research/gilbreath-eta-square-transform-integer-decoder.md) and the [binomial variation refinement](https://github.com/eliottcassidy2000/math/blob/d3d9b340392cf9c7fdc7d5b268daee6952ccfed5/research/heraclitus_gilbreath_eta_binomial_curvature_and_even_decoder.md) mark endpoints. The [previous density-one estimate](https://github.com/eliottcassidy2000/math/blob/819cdf8d6e1ec53454135a5e4b206bcb15f26fd2/research/heraclitus_gilbreath_eta_decoder_density_one_depth.md) uses total spans and gives a 7/2 loss in the log-log term. A central mark and a binomial-scale local-span test lower that loss to **5/2**, unconditionally for almost all starts.

For B≥1, all but O(1/B) of the starting primes in [X,2X] have their full absolute-difference cone recovered from its eta-square cone through depth
```
T = floor(log₂ X − (5/2) log₂ log X − 2 log₂ B − C)
```
with an absolute constant C. Ignore the last T starts whose cones leave the interval (or charge them as an additional O(T log X/X) fraction). At each cell the marks needed are its one or two central primes, not its complete gap word. The claim concerns local odd-prime cones and does not recover the distinguished wall starting at 2.

**Single cone cell.** For depth d≥2 write its primes as p_0,…,p_d, its positive gaps as g_i=p_(i+1)−p_i, and σ_i=p_(i+1)+p_i. The natural midpoint index among the d gaps is m=(d−1)/2. For d odd take S=σ_m (two central primes); for d even take S=2p_(d/2) (one central prime). As in the [gap-weighted decoder](https://github.com/eliottcassidy2000/math/blob/6fa96248ead3feef9f92cee372addacb9d86b482/research/littlewood-gilbreath-eta-gap-weighted-decoder.md), the starting gap-row error between 24 DQ and SDp is exactly g_i(σ_i−S). Propagating through d−1 absolute differences bounds the final error by the sum of its absolute values with weights binom(d−1,i). At d=1 the same two-prime mark makes the error zero.

For each j≥0 retain the gaps with |i−m|≤2^j√d, clipped to this cone, and let R_j be their total. Within this central interval, |σ_i−S|≤2R_j, so the sum of absolute errors over it is at most 2R_j². The binomial point bound is C₀ 2^(d−1)/√d times exp(−c(i−m)²/d); it follows by bounding the central coefficient by C₀2^(d−1)/√d and multiplying successive coefficient ratios away from the center. If every R_j≤K 2^(2j)√d log X, split into dyadic annuli. The sum of 2^(4j) exp(−c4^(j−1)) is bounded with the innermost interval handled separately, giving
```
|24 D^dQ − S D^dp| ≤ C₁ 2^d √d · K² log² X.
```
This is why the window √d, rather than the whole span d, enters the log-log exponent. Under a uniform individual gap cap G, an alternative unconditional local bound is 2G² Σ_i binom(d−1,i)|i−m| ≤ 2^(d−1)G²√(d−1), directly from the binomial variance.

**Most starts, all cells.** For any given cell relative to a starting prime, the sliding intervals that define R_j use ≤ 2^(j+1)√d+2 gaps each. Every physical gap belongs to at most that many such intervals. Sum over starts fully contained in [X,2X]; all physical gaps telescope to ≤X and the number of starts is asymptotic to X/log X. Markov therefore bounds the fraction violating R_j≤K 2^(2j)√d log X by O(1/(K2^j)), uniformly in d and the offset of the cell. Sum over j.

At level d=T−i in the full cone there are i+1 cells. Give each this test with K=B 2^(i/4). Summing their exceptional fractions over i gives O(1/B), because Σ(i+1)2^(−i/4) converges. For the surviving cones every error bound is ≤C₁2^T√T B²log² X, which is smaller than 2X≤S by the choice of C. Since every D^dp is even at positive depth on odd-prime inputs, rounding 24 D^dQ/S to the nearest **even** integer decodes it exactly. The proof uses neither a maximal prime-gap conjecture nor independence of adjacent gaps.
