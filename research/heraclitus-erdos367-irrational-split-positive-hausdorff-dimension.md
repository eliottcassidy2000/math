# Positive-dimensional sets of irrational Pell splits keep the #367 log gains

The [sparse base-five Pell construction](https://github.com/eliottcassidy2000/math/blob/c0cea9c9c956a4e47a5c9d04d9196cb5aa418e2a/research/heraclitus-erdos367-base-five-liouville-prime-power-splits.md) gave an uncountable Liouville class, but that particular infinite-exponent class has Hausdorff dimension zero. In fact **a finite base-five approximation exponent already suffices**, so a positive Hausdorff dimension of irrational ratios obtains the same quoted second-log exponents. We quantify it without equating dimension with Lebesgue measure.

For w>1, let E_w be the positive reals ξ with infinitely many truncations U/V (V=5^v, 5∤U) satisfying |ξ−U/V|<V^−w. In every open positive interval,
```
dim_H E_w = 1/w.
```
Choose any fixed admissible least-prime exponent L_* for powers of five, and fix an integer K≥2. If w>(K+2)L_*, the earlier pure-five proof already applies to every ξ∈E_w, not just to w→∞. It gives two log exponents α=3/[2(1+ρ)] and β=ρα with ρ=ξ/2, and second-log denominators with exponents
```
γ(2−2/[3 L_*(1+2/K)]), γ=α,β .
```
Indeed T=V^K and A≪V^[(K+2)L_*], so |ξ−U/V|s=o(1). The real split remains exact at first-log order and the earlier finite-prime collision costs are unchanged.

Since the [published prime-power theorem](https://link.springer.com/article/10.1007/s11854-019-0060-4) gives an admissible L_*<2.1115, one fixed K can absorb 1+2/K in the strict gap. Therefore in every positive interval the set of irrational ratios with the quoted 2.1115 exponents has dimension **at least 1/[(K+2)L_*]**, a positive number. This is a lower bound on the real split set, not a claim that it has that exact dimension or positive measure. For a fully explicit looser value, keep L_*=2.1115 and choose K=48, so the effective exponent is below 2.2; the dimension lower bound for those slightly weaker log-log exponents exceeds 0.0094.

## Exact dimension calculation for the digit condition

For the upper bound, in any compact interval there are O(5^v) candidate numerators at level v. Intervals of length O(5^(−wv)) cover the prescribed truncation events. For dimension parameter d>1/w the summed d-powers form a summable geometric series, giving dim_H E_w≤1/w.

For the reverse bound work inside a fixed base-five prefix in the given interval. Choose increasing checkpoint positions v_j with v_(j+1)/v_j→∞. Force digit v_j to be 1, then force zeros through position ⌈w v_j⌉+1. Put any of the five digits at all remaining positions. Every resulting truncation is reduced and its error is strictly below 5^(−w v_j); the infinite forced gaps and checkpoint 1s make every resulting number irrational. If F(N) is the number of free positions among the first N, its lower density is exactly 1/w: near the end of a forced block the ratio approaches 1/w, and between blocks the free fraction rises. Independent uniform digits on the free positions give each admissible level-N interval mass 5^(-F(N)). An ordinary interval of length comparable to 5^(-N) meets at most a constant number of these intervals; for each d<1/w its mass is therefore O(|I|^d). The mass distribution bound proves dim_H≥1/w. Scaling by 1/2 to obtain ρ leaves dimension unchanged. Letting w decrease to (K+2)L_* proves the claimed positive dimension for the Pell application.

No upper bound in #367 follows. The proof says how large a class the marked arithmetic construction rigorously reaches; the Diophantine approximation condition remains restrictive.
