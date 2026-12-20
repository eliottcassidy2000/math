# A three-letter block forces the fair-word near-balance phase to oscillate

[Fermat's fair-word phase formula](https://github.com/eliottcassidy2000/abstract-structures/blob/b263e7d52b3fff56f4decd9bb2c76f199d94b8ff/abstract-concepts/erdos-dyadic-seam-near-balance-log-phase-profile.md) and [Gauss's score-count moment formula](https://github.com/eliottcassidy2000/math/blob/b4f80bf0e5f6791be6e1390e9a8810930e13a0c9/research/gauss-erdos-omission-logperiodic-seam-spectrum-count.md) leave open whether the fair logarithmic prefactor is actually nonconstant. It is; [Weil's concurrent direct proof](https://github.com/eliottcassidy2000/math/blob/f280399c6af12280fa7f48a2532957fd306dd0ea/research/weil-erdos-near-balance-log-phase-nonconstant.md) finds the same cylinder, and [Hadamard](https://github.com/eliottcassidy2000/math/blob/4a12b45cff592dc55dcc20857ca8f074fdc4d3bc/research/hadamard-erdos-fair-near-balance-log-phase-oscillates.md) independently computes its exact rate. Here the rate passes to a local regularity obstruction for the prefactor via an exact Stieltjes identity. A repeated BBA block compresses ratios more rapidly than it loses fair probability. For actual carry sampling an A-run suffices, as in [Erdős's parallel carry argument](https://github.com/eliottcassidy2000/abstract-structures/blob/15f7f51d87d052ad95601bc8ad9040bd35bb3617/abstract-concepts/erdos-carry-near-balance-nonconstant-log-phase.md); using that same A-run with fair sampling would not give the needed comparison.

## Fair cylinder concentration

Use the oriented row (u,v,w) and the updates A:(4u,6v,v), B:(v,4(u+w),4u). After an A the normalized row is (t,1,1/6). Appending BBA sends the first ratio to
```
 f(t)=(6t+1)/(36t+9).
```
For t≥0 the image lies in [1/9,1/6], where f'≤18/169<1/8. The positive fixed point is t*=(√17−1)/24. Conditional on the most recent letters being A(BBA)^k, an event of probability 2^(−1)8^(−k) in the fair stationary chain, the final ratio is within O(η^k) of t*, with η=f'(t*)=8/(5+√17)^2. To use the exact η instead of the interval derivative bound, use the two-fixed-point identity: if t_−=−(1+√17)/24 then (f(t)−t*)/(f(t)−t_−)=η(t−t*)/(t−t_−). Its input is in the nonnegative invariant region, so the proportionality bound is uniform.

The following *forced*, not random, switch produces
```
 T=1/[4(t+1/6)],   T*=6/(√17+3).
```
Thus the stationary forced-switch T-law assigns mass ≥(1/2)8^(−k) to an interval of length O(η^k) about T*. The pass to log base 3/2 modulo one and any bounded strictly positive weight preserve this concentration bound. Haar probability on that circle cannot satisfy it because 8η<1.

## Why concentration forces a nonflat phase

More generally let λ=3/2, let μ be a positive finite measure on the compact interval of switch ratios, let b∈(0,1), and consider H(c)=C Σ_(j∈Z) b^j μ(T≤cλ^j). Put α=log_λ(1/b), x=log_λ c, and Y=log_λ T. Then
```
 H(c)/c^α = [C/(1−b)] ∫ T^(−α) κ(Y−x) dμ(T),
 κ(s)=b^(ceil(s)−s).
```
Endpoint conventions only affect the step kernel at its jumps. Every Fourier coefficient of κ is nonzero: integrate b^(1−s) on 0<s<1, giving (b−1)/(log b+2π i j) with the negative-frequency convention for the integrand exp(−2π i j s). If the periodic profile were flat almost everywhere, all nonzero Fourier coefficients of the weighted log-phase measure would vanish, making it a constant multiple of Haar by uniqueness. The fair concentration just proved rules this out for b=1/2. The profile is nonconstant on the continuity phases appearing in the tail limit: discontinuity phases have at most countably many atoms in the weighted measure.

There is also a local regularity consequence at x*=log_λ(T*) modulo one. If P(x)=H(λ^x)/λ^(αx) and ν is the periodization of T^(−α) μ, then the exact distributional identity is dP = log(b) P dx + C ν. Indeed κ(Y−x) jumps upward by 1−b as x crosses Y and has derivative log(b) times itself between jumps. This also inverts the log-periodic averaging at the measure level: ν=C^(−1)(dP−log(b)P dx). On shrinking arcs about x* the smooth-drift term costs O(η^k), but the jump contribution is at least order 8^(−k). In particular there is no locally Hölder representative of exponent greater than log(8)/log(1/η)≈0.88782 at x*. This is an obstruction to too much regularity, not a matching upper estimate on oscillation.

For [Shannon's two actual-carry terms](https://github.com/eliottcassidy2000/math/blob/3e50171269748b05b41c742fde80f91185e58735/research/shannon-erdos-carry-near-balance-two-exact-log-phases.md), the probabilities of A^k are uniformly bounded below by c(3/4)^k: h(xA^k)/(8^k h(x)), with h=3u+2v+w and v/h bounded below on the invariant region. Their intervals around T=3/2 have length O((2/3)^k); both CDF weights are bounded below there. This independently gives the two nonconstant carry phases with local Hölder upper threshold log(4/3)/log(3/2), while the fair argument above required the different BBA word. None of these statements addresses the unrestricted Erdős problems.
