# Shared background and the timing of rare frontier losses

Follow the [moving-background random-rule law](https://github.com/eliottcassidy2000/math/blob/57db21a0d677d934504722bb48c0dfe51f831138/research/hardy-random-cellular-frontier-moving-background-law.md). Use a uniform q-symbol truth table of radius at least one, with the fixed public singleton departure from the uniform background. Condition on a prescribed k of the outer edges eventually losing full speed, k=1 or 2. Let H be the number of distinct background symbols seen, B its eventual period, and T_i the first loss tick of each of the k edges. Then
```
(H/√q, B/H, (T_i/q^(3/4))_(i=1)^k)
  ⇒ (V, U, (√(VU) · |Z_i|)_(i=1)^k),
```
where the underlying V,U,Z_i are independent, Z_i are standard normal, V²/2∼Gamma(1+k/4,1), and U∼Beta(1+k/2,1). The half-normal time marks are independent after scaling by the realized background period. The raw time marks remain positively correlated when both edges fail.

## Count the loss at its actual tick

Conditional on a background transient A and period B, survival through the transient has probability (1−1/q)^A. After that, the joint probability of a failure rather than a return, at cyclic step s+1, is exactly
```
q^(-1) Π_(j=1)^s (1−(1+floor(j/B))/q).
```
If B/√q stays in a compact positive interval, the product at s=x√(qB) tends to exp(−x²/2); use the Gaussian bound from the previous note for domination. Thus conditional on a cyclic failure, its time divided by √(qB) tends to half-normal. This holds uniformly on such compact ranges of B/√q. The A-tick shift and transient failure probabilities are negligible: A=O_P(√q) originally and under each of the conditioned laws; the per-edge transient failure is bounded by A/q, smaller in the corresponding weighted expectation than cyclic failure. More explicitly, terms involving at least one transient failure among k nominated edges are bounded by constants times E[(A/q)^j (√(B/q))^(k−j)] for 1≤j≤k, which is O(q^(-(k+j)/4)).

Originally H/√q converges to Rayleigh and B/H to independent Uniform(0,1). Given the background, the k losses are independent, each of asymptotic probability sqrt(π/2)√(B/q). Consequently conditioning weights the joint density by (VU)^(k/2), and this tilt factors. Rayleigh times the V^(k/2) tilt gives the stated Gamma law after squaring, and the U tilt gives the stated Beta law. The birthday moment bound and D_q(B)≤C√(B/q) let one send the compact endpoints to zero and infinity. Conditional time marks have independent limits by the conditional product law on the disjoint edge rows. In particular, the time of a rare loss is q^(3/4)-scale, not the √q scale of background repetition, and the law is not a claim about fixed-center time series.
