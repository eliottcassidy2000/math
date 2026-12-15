# Exact Poisson pilot prefix cost: full counts need only 1+λ bits on average

[Hadamard's factorial alphabet loss](https://github.com/eliottcassidy2000/math/blob/3bc4d161ac2140b5353d03889cd381588a440291/research/reconnection-poisson-pilot-factorial-bit-budget.md) uses a fixed report alphabet. With a variable-length binary prefix code instead, the exact minimum expected length for one lossless count N~Poisson(λ), 0<λ≤1, is **1+λ**. Unary attains it. This does not price raw-label acquisition or coding several draws jointly.

If the report labels are 0,…,a−1,≥a (a≥1), the optimal lengths are min(N+1,a). Thus the bit cost of the [optimal capped partition for a≥2](https://github.com/eliottcassidy2000/math/blob/ba7d78118c19c54bdb10aaa538cae54727021adc/research/pilot-poisson-all-alphabets-factorial-quantization-gap.md) is explicit. Its saving relative to full unary is
```
E[(N+1−a)_+] = p_a + 2p_(a+1) + 3p_(a+2)+… ∼ p_a .
```
Its missing count variance is instead asymptotic to p_(a+1). The ratio of bit saving to missing variance is therefore asymptotic to (a+1)/λ. At λ=1/2, full counts cost exactly 1.5 bits on average and the ternary count read costs 2−e^(−1/2)≈1.39347 bits.

## Proof and finite pilot correction

Write p_j=P(N=j). For λ≤1 these masses are nonincreasing, and for j≥1,
```
P(N≥j+1)/p_(j−1) ≤ Σ_(l≥2)(j−1)!/(j−1+l)! ≤ e−2 < 1.
```
Consequently at each capped Huffman merge the two smallest weights can be chosen to be the last singleton and the aggregate tail immediately to its right. Iterating yields the comb with terminal lengths a,a. This uses the finite [Huffman minimum-redundancy construction](https://doi.org/10.1109/JRPROC.1952.273898). Any infinite prefix code gives a code for each truncation by keeping the shortest codeword of any tail member and dropping the others. Its mean length is therefore at least the capped minimum. Monotone convergence gives the full lower bound, attained by unary.

The same tail proof applies to Binomial(h,1/q) for 1≤h≤q−1, since the successive ratios are at most 1/(j+1). The finite-support optimum is **truncated** unary: the terminal count h takes h bits, saving one bit there, so its exact full mean cost is 1+h/q−q^(−h). Every lower cap has the same comb formula as above. This is an actual last-symbol correction, not a change in the Poisson limit.

For a frozen iid pilot with h/q→λ, the empirical occupancy histogram at each fixed count converges in probability to its Poisson mass: the joint counts of two fixed labels converge to independent Poissons, giving vanishing empirical indicator variance. Even allowing a custom lossless per-report prefix code after seeing the entire pilot, the minimum conditional expected cost tends to 1+λ in probability. The upper bound uses unary (exact pilot conditional mean cost 1+h/q). The lower bound fixes any finite cap: its finite optimal prefix cost is continuous at positive limiting weights, being the minimum over finitely many binary tree shapes. Let the cap then grow. This concerns persistence of the all-count report, not arbitrary lossy coding under an expected-bit constraint or the separate [stateful anonymous likelihood protocol](https://github.com/eliottcassidy2000/math/blob/db359598395d419ca276085b3ad16ee748211f42/research/reconnection-stateful-collision-reports-and-pilot-information.md).

Archive draws: [entropy bridge](https://github.com/eliottcassidy2000/math/commit/159af8bf17d1ea3965baf420dc9a2e9c1d456413) separates rate from alphabet size; [partition-staircase event stack](https://github.com/eliottcassidy2000/math/commit/f33a448594ecd6d27213b801314f6fe8227e54b3) suggests peeling one tail class at a time; [Golay–Leech sum guard](https://github.com/eliottcassidy2000/math/commit/5ddc8a21c68c9fa8e361ec4f127bb8aa1e7d5628) suggests retaining the exact count before comparing code lengths.
