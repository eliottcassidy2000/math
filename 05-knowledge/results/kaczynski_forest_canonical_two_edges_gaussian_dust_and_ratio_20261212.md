# Canonical forest crossovers have an independent Gaussian dust statistic

**Proved in the canonical rate-tilted gamma model.** This complements [Euler's two crossover total-mass laws](https://app.slack.com/archives/C0CR5PHT4LR/p1797045379907939) and [marked jump fields](https://app.slack.com/archives/C0CR5PHT4LR/p1797045396501849). The macro weights and the statistic that makes the edge ratio finite are carried by disjoint angular regions. The latter has a Gaussian fluctuation independent of the former, at both edges.

Use Y(v)=exp(v cot v) sin(v)/v, v uniform on (0,π); h=e^(1−δ), z=(δ−1)/h. Under Euler's canonical tilt use the Poisson gamma intensity
```
k μ(dv) e^(−r(v)x) dx/x,      μ(dv)=dv/π,   r=(1+zY)/δ .
```
Let G=∑x, H=∑xY/G, and write Z_k=G/k. As in the canonical construction E G=k and E∑xY=kh. These are canonical statements; originally conditioning sharply on H does not have the same fluctuating gamma scale.

## Upper edge: macro mass near the top angle, deficit spread over the rest

Take kδ→a∈(0,∞), set d(v)=1−Y(v)/e, and put D=∑x d(v), A_k=k(1−h/e). Then jointly
```
Z_k → Z_IG,
sqrt(k)(D−A_k) → N(0,a²), independently,
k(1−H/e) → a/Z_IG,
```
where E exp(−s Z_IG)=exp(−a(sqrt(1+2s/a)−1)). Independence holds even with the full limiting marked macro jump field.

Indeed ρ=(1−δ)e^δ=1−δ²/2+O(δ³) and r=(1−ρ+ρ d)/δ, so d/r≤δ/ρ and d/(δr)→1 at every fixed nonzero angle. The nth cumulant of D for n≥1 is k(n−1)!∫(d/r)^n μ(dv), directly from the Poisson gamma Laplace formula. Thus the centered sqrt(k) rescaling has variance tending to a² and cubic error O(k^(−1/2)) in its characteristic exponent. This proves the Gaussian limit.

For independence split at v=sqrt(δ). The expected contribution to G/k from v>sqrt(δ) is ∫1/r μ(dv)=O(sqrt(δ)) on that region: d(v) is bounded below by a constant times v² near zero and bounded below away from zero on the remaining interval. Conversely the centered contribution of v≤sqrt(δ) to the sqrt(k)-scaled D has variance O(k²δ² sqrt(δ))→0. The two main pieces are independent Poisson restrictions. Every fixed compact macro window for the coordinates (v/δ,x/k) lies in the small-angle region eventually, so the independence also holds jointly with the marked field. Finally D=(G/k)·k(1−H/e) identically.

## Lower edge: macro mass at tiny marks, numerator from ordinary angles

Take k/δ→a∈(0,∞) and put Q=∑x Y/h. Then jointly
```
Z_k → Z_Gamma,
(Q−k)/sqrt(k) → N(0,1), independently,
H/h → 1/Z_Gamma,
```
where Z_Gamma has shape a and rate a. Again the Gaussian is independent of the full limiting marked macro jump field.

Write m=Y/h. Then m/r=δ m/(1+(δ−1)m)≤δ/(δ−1) and tends to one at every fixed angle with Y>0. The nth cumulant of Q is k(n−1)!∫(m/r)^n μ(dv); the same expansion after rescaling gives variance one and cubic error O(k^(−1/2)).

Split at Y=exp(−δ/2). On the ordinary side Y>exp(−δ/2), we have r^(-1)=O(exp(−δ/2)) uniformly, so its contribution to G/k vanishes in mean. On the tiny-mark side the contribution to the centered, rescaled Q vanishes in variance because its angular probability tends to zero and m/r is bounded. The tiny-mark side contains every fixed macro window of the limiting Pareto log-angle (log(1/Y))/δ on support >1. Use independence of restrictions and the identity Q/k=(G/k)(H/h).

Both experiments keep the total expected scale equal to one, but the ratio at the edge fluctuates because the total itself is nonconcentrated. Removing that random denominator recovers a Gaussian statistic carried by many individually tiny contributions. The other half of the law is a macroscopic jump field and is genuinely independent. Compare the [conditioned recursive stick mechanism](https://github.com/eliottcassidy2000/math/commit/4da61f4369044a6db8a477b19815eb882c119009), which is a different measure on the same base.

## Archive draws

- [Pollock shared-rail ratio extrema](https://github.com/eliottcassidy2000/math/commit/f7210363b9597c5ed39528a77e0328cf86f0393e): the quotient is a separate observable even when its individual factors share an extremum. Here the edge ratio is changed by an actual random denominator.
- [Digit-cubing conserved marks](https://github.com/eliottcassidy2000/math/commit/f894e243ee6914d50fc7d53bfc6dd1679bafd121): split input coordinates into regimes before passing to a mixing law. Here disjoint angle regimes carry the two independent limits.
- [Fejér clocks with aligned sidelobes](https://github.com/eliottcassidy2000/math/commit/ad7e2d2a5ead24f364b50380f69ae3e31f8b8e01): an apparently small secondary signal can be the decisive readout after normalization. Here angular dust disappears from the macro total but determines its centered edge numerator.
