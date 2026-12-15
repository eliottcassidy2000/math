# The empirical pilot loss has a joint Poisson–Gaussian alphabet ladder

In the [finite-pilot extreme window](https://github.com/eliottcassidy2000/math/blob/488854179b01470ee24fa8a51ccc4f92b5c773de/research/reconnection-finite-pilot-extreme-alphabet-poisson-loss.md), n iid labels enter q boxes, λ_q=n/q→λ>0, and b=b_q→∞ is tuned so μ_b=q e^(−λ_q)λ_q^b/b!→θ∈(0,∞). Write N_j for the occupancy-level population and μ_j for its Poissonized mean. Let L_h be the optimal empirical mean squared error with b−h symbols, for any fixed h≥0. Then the several alphabet sizes have one joint limit:
```
q L_0 ⇒ Poisson(θ);
(q L_h − M_h)/√μ_(b−h) ⇒ standard normal,   h=1,2,…
```
for any finite list of distinct h. All limiting variables in that display are independent. Here M_h is the deterministic collapsed-tail squared error of the Poissonized counts:
```
u=b−h−1,
M_h=sum_(j≥u) (j−u)² μ_j − [sum_(j≥u)(j−u) μ_j]^2/[sum_(j≥u) μ_j].
```
The centering is not always just μ_(b−h). In fact, with t=b−h,
```
M_h=μ_t[1+3λ_q/b+O_h(b^(-2))].
```
For h=1 naive centering by μ_t is fine on the Gaussian scale. For h=2 it shifts the limiting normal mean by **3√θ**. For h≥3 that naive centering error exceeds one standard deviation by a factor tending to infinity. This is the regime where the real centroid correction cannot be dropped as a “small relative error.”

## Fixed-size pilot proof

The Poissonized occupancies are iid Poisson(λ_q), so the neighboring N_(b−h) are multinomial cells with means μ_(b−h)∼θ(b/λ)^h. Their joint CLT at h≥1 and Poisson limit at h=0, independently, follow by expanding the multinomial characteristic function; squared remainder is o(1) since any fixed number of these rates grows only polynomially in b and b=O(log q/log log q). De-Poissonize exactly as in the [Poisson–normal second digit](https://github.com/eliottcassidy2000/abstract-structures/blob/34f90c4574e271d6016654ad11ae147679399d60/marked-matching-walk/pilot-loss-poisson-normal-second-digit.md): couple the totals within q^(3/5) draws and bound the chance any tracked cell changes by O_h(q^(−2/5)b^(h+2)). The same comparison estimates and union bound in the extreme-window source give all lower counts positive, uniformly at least half their Poissonized means up to b−1, and no counts above b, with probability tending to one.

For alphabet b−h and u=b−h−1, the proposed quantizer keeps 0,…,u−1 distinct and pools ≥u. Its total loss is O_P(b^h); bound it by using centroid u and μ_(j+1)/μ_j=λ_q/(j+1). Any interval competitor that merges an adjacent pair below the tail boundary, j,j+1 with j<u, has total loss Ω_P(b^(h+1)), by the uniform occupancy lower bounds and because μ_u is of order b^(h+1). A nearest-centroid optimizer may be taken to be an interval partition; if no earlier adjacent pair is merged, all b−h cells are already accounted for (the singletons and the tail). Thus the tail quantizer is optimal with high probability simultaneously for every fixed finite list of h.

Write L(N) for its total loss on actual counts, and let α be the centroid of the deterministic μ-tail, measured from u. Then the exact expansion is
```
L(N)−M_h = sum_(j≥u) (j−u−α)²(N_j−μ_j)
          − [sum_(j≥u)(j−u−α)(N_j−μ_j)]² / sum_(j≥u) N_j .
```
Here α=O(1/b). The anchor level u has variance scale sqrt(μ_u), but its coefficient α² is small; at the principal level t the coefficient tends to 1; all higher levels have fluctuations smaller than sqrt(μ_t) by at least b^(-1/2). This uses the finite joint CLT for levels up to b; the Poissonized weighted sums beyond b are O_h(1/b), and no such observed levels occur with high probability. The squared remainder is O_P(μ_t/μ_u)=O_P(1/b). Hence (q L_h−M_h)/√μ_t differs from (N_t−μ_t)/√μ_t by o_P(1). The deterministic expansion is the [factorial quantization correction](https://github.com/eliottcassidy2000/math/blob/ba7d78118c19c54bdb10aaa538cae54727021adc/research/pilot-poisson-all-alphabets-factorial-quantization-gap.md) applied to this tail. For h=0 the source Poisson result supplies the first coordinate, so the simultaneous conclusion follows.

One finer read at h=0: put Z_q=N_b and W_q=N_(b−1), μ=μ_(b−1). The same limit gives a mixed Gaussian **after subtracting the random quadratic correction**:
```
sqrt(b) [ b(Z_q−qL_0) − (b/μ) Z_q² ]
   ⇒ −(λ/θ)^(3/2) Z² G,
```
where Z∼Poisson(θ), G is standard normal independent of Z. Substitute the exact high-probability expression bZ_q²/(W_q+Z_q) and expand once around μ. Thus the rare level selects whether there is any correction, while the preceding abundant level supplies its next fluctuation. No convergence of unbounded moments is asserted.

Archive links: [the exact cut-port sum](https://github.com/eliottcassidy2000/math/commit/ef0625f46632354da86979135c2d76a7502e107c) weights the actual merged endpoints rather than their count; [the positive-width Gram gap](https://github.com/eliottcassidy2000/math/commit/289812f81255f748f70b60c6ad2a510e648dccc3) identifies a normal score only in its own observation frame; [the distinct multi-size calendar of partner cycles](https://github.com/eliottcassidy2000/math/commit/98bfcc62e7da6d5b9cb5c6a78257c024325dad2e) separates adjacent Poisson thresholds in another finite process.
