# An explicit quadratic price oscillation on dyadic regenerative cycles

[Euler’s same-scale bias formula](https://github.com/eliottcassidy2000/abstract-structures/blob/2ad32300c3586fc6c4c21d25793e47cc3d6ebc06/abstract-concepts/gilbreath-regenerative-oscillating-price-bias.md) shows that if x E O_x stays bounded, the quadratic reward coefficient at price 1/x retains that precise overflow charge. A stationary mixing example gives a closed-form *dyadic* oscillation at this order, not just at the fair tape’s fourth-order price cells.

For every m=2^j, j≥1, take the ordinary cycle of length B_m=2m^4 consisting of complete periods (+)^m(−)^m, with independent global sign. Give this cycle probability p_m=d/(m B_m), with d>0 small. Assign the remaining probability p₀ to a singleton iid fair sign. The stationary renewal tape is mixing by finite mean length and a singleton state. Its base consists of the singleton signs; all long cycles are zero-return residuals. The variance rate of the Brownian base is v=p₀/E B, and its switching payoffs satisfy uniform integrability by bounded centered increments as in [the regenerative crossing calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/1b7d3e5b64ef8f482ff16efd660403ed97c6b30e/abstract-concepts/gilbreath-mixing-obstruction-still-passes-crossing-tail.md). The ordinary residual maximum is m and is square integrable. As in the [weak Brownian counterexample](https://github.com/eliottcassidy2000/math/blob/196b3bd4468ff00ef200543b123dc9e85adf7744/research/gilbreath-mixing-brownian-crossing-tail-failure-and-residual-test.md), the residual vanishes in the weak diffusive law, but that does not remove its payoff in expectation.

## Compute the ordinary-cycle overflow exactly

For a real wall x the overflow on this complete cycle, started from zero, is
```
O_x(m) = 0,                              m≤x;
         m−x,                            x<m<2x;
         B_m(1−2x/m)+x,                 m≥2x.
```
If m≤x there is no clipping. In the middle regime only the first rise clips; the subsequent excursion fits between x−m and x. In the last regime each run except the first begins at the opposite wall and loses m−2x, while the first loses m−x. This explains the x startup correction. The two formulas agree at m=2x.

Let m₀ be the smallest power of two strictly exceeding 2x and set t=2x/m₀∈[1/2,1). After summing startup contributions and the middle regime, each bounded by x² times the probability that m>x, one gets
```
x E O_x = d x Σ_(m>2x, m a power of two) [1/m−2x/m²] + O_d(x^(−3))
        = d[t − (2/3)t²] + O_d(x^(−3)).
```
Indeed the geometric sums from m₀ are 2/m₀ and 4/(3m₀²). The formula agrees on either side of a dyadic boundary since t=1/2 and t→1 both give 1/3. The maximum is 3/8 at t=3/4. Consequently for the true four-score matcher
```
x[F(x)−x+1/2] = v/4 + (d/(2 E B))[t−(2/3)t²] + o(1).
```
Its limiting lower and upper coefficients are v/4+d/(6 E B) and v/4+3d/(16 E B), respectively, a strict separation. This oscillation is in log₂ x; it is not the additive half-integer quartic ripple of the iid fair model.

For contrast, replacing the dyadic list by all integer m≥2 and using p_m=d/(m² B_m) gives a convergent positive overflow coefficient. Ordinary summation yields x E O_x→d/4, by summing x Σ_(m≥2x) (m⁻²−2x m⁻³). Thus the same Brownian base mechanism supports either an extra constant or an oscillating leading coefficient, depending on the amplitude scales.

The [exact active-pulse criterion](https://github.com/eliottcassidy2000/math/blob/05e2eb0593baa24890db9c9233001f8d0c480cbc/research/gilbreath-active-square-wave-mass-exact-crossing-tail-criterion.md) explains why a stationary fraction of order 1/x at the active scale survives; the [Pascal-prime dyadic boundary](https://github.com/eliottcassidy2000/math/blob/b90648492bdadb3802987f1ec709a1aaf0d872a9/research/gilbreath-apex-density-ratios-read-fermat-and-prime-mask.md) uses a different exact dyadic phase; and the [Fibonacci/aliquot first-42 atlas](https://github.com/eliottcassidy2000/numerology/blob/93459e994f53118c239bdb30b0af70b6f9e309f7/first-42/README.md) distinguishes a true address hierarchy from coincident constants. These examples make no distributional assumption about actual consecutive primes.
